#include "cell.h"
#include "particle_sampler.h"
#include "collision_model.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <iterator>
#include <limits>
#include <mutex>
#include <utility>
#include <stdexcept>
#include <utils/logger.hpp>
#include <utils/utils.hpp>

namespace mc3d {

Cell::Cell(std::shared_ptr<utils::RandomStream> random) {
  if (random) random_ = std::move(random);
  body_mark = false;
  volume_ = 0.0;
}

Cell::Cell(uint32_t seed, uint64_t stream_id) : Cell() {
  random_.emplace<utils::RandomStream>(seed, stream_id);
}

Cell::~Cell() {
  particles.clear();
  particle_buffer.clear();
  neighbors.clear();
}

void Cell::SetSize(double lx, double ly, double lz) {
  if ((lx <= 0) || (ly <= 0) || (lz <= 0)) return;
  this->lx = lx;
  this->ly = ly;
  this->lz = lz;
  L = lx > ly ? lx : ly;
  L = L > lz ? L : lz;
  volume_ = std::abs(lx * ly * lz);
  if (geometry_initialized_) CalculateVolume();
}

void Cell::SetSize(Point dl) {
  if ((dl.x <= 0) || (dl.y <= 0) || (dl.z <= 0)) return;
  lx = dl.x;
  ly = dl.y;
  lz = dl.z;
  L = lx > ly ? lx : ly;
  L = L > lz ? L : lz;
  volume_ = std::abs(lx * ly * lz);
  if (geometry_initialized_) CalculateVolume();
}

void Cell::SetApex(Point a) {
  apex = a;
  if (geometry_initialized_) CalculateVolume();
}

bool Cell::Initialize(size_t N, const std::unique_ptr<Geometry>& bbody) {
  // Keep the reservoir normalization, not the fluctuating current population.
  // Empty standalone cells retain the explicit/default normalization.
  if (N > 0) SetReferenceParticleCount(static_cast<double>(N));
  if (bbody)
    body_boundary.SetGeometry(*bbody);
  else
    body_boundary.ClearGeometry();
  geometry_initialized_ = true;
  CalculateVolume();
  if (volume_ > 0)
    this->GenerateRandom(N);
  else
    particles.clear();

  dt = 100000;
  RefreshMoments();
  double c = sqrt(2 * T);
  double dtt = lx / (fabs(velocity.x) + c) < ly / (fabs(velocity.y) + c)
                   ? lx / (fabs(velocity.x) + c)
                   : ly / (fabs(velocity.y) + c);
  dtt = dtt < lz / (fabs(velocity.z) + c) ? dtt : lz / (fabs(velocity.z) + c);
  this->dt = dtt;
  auto& rng = Random().Engine();
  std::shuffle(particles.begin(), particles.end(), rng);

  if (bbody) {
    body_boundary.SetGeometry(*bbody);
    body_mark = body_boundary.AddPolygon(*bbody, GetCenter(), L);
  } else {
    body_mark = false;
  }

  return true;
}

unsigned int Cell::GetParticleCount() const { return particles.size(); }

std::size_t Cell::CountInnerParticles(const Geometry& body) const {
  return std::count_if(particles.begin(), particles.end(),
                       [&body](const Particle& particle) {
                         return body.IsInnerPoint(particle.position);
                       });
}

double Cell::GenerateRandom(size_t N) {
  const auto result = ParticleSampler::Initial(particles, apex, GetSize(), N, T, velocity, Random());
  if (N > 0) RefreshMoments();
  return result;
}
double Cell::GenerateRandom(unsigned int N, double temperature, Point drift) {
  return ParticleSampler::Reservoir(particles, apex, GetSize(), N, temperature, drift, Random());
}
std::vector<Particle> Cell::SampleFreeInflow(unsigned int N, double temperature, Point drift, Point normal) {
  std::vector<Particle> arrivals;
  ParticleSampler::Free(arrivals, apex, GetSize(), N, temperature, drift, normal, Random());
  for (const auto& p : arrivals) incoming_quantity.Add(p.velocity);
  return arrivals;
}
void Cell::AppendGeneratedParticles(std::vector<Particle>&& incoming) {
  particles.insert(particles.end(), std::make_move_iterator(incoming.begin()),
                   std::make_move_iterator(incoming.end()));
}
void Cell::GenerateHyperFreeRandom(unsigned int N, Point drift, double temperature,
                                  Point normal, double step, std::vector<Particle>& arrivals) {
  Geometry::ExchangeCapture capture(defer_surface_exchange ? &surface_exchanges
                                                           : nullptr);
  ParticleSampler::HyperFree(apex, GetSize(), N, drift, temperature, normal,
                             step, body_boundary, arrivals, Random(),
                             &incoming_quantity);
}

void Cell::Collisions() {
  ValidateGasPopulation();
  if (particles.size() < 2 || dt <= 0) return;
  RefreshMoments();
  CollisionsWithPreparedMoments();
}

void Cell::CollisionsWithPreparedMoments(double max_speed_squared) {
  ValidateGasPopulation();
  if (particles.size() < 2 || dt <= 0) return;
  CalculateKn();
  CollisionModel::ApplyWithSpeedBound(particles, velocity, L, Kn_l, dt, Random(),
                                     collision_parameters, max_speed_squared);
}

void Cell::MoveParticles() {
  for (auto& particle : particles) {
    particle.position += particle.velocity * dt;
  }
}

void Cell::MoveAndSortParticles() {
  // Match the bidirectional partition order. Only [left, right) is unmoved.
  auto left = particles.begin();
  auto right = particles.end();
  auto advance_inside = [this](Particle& p) {
    p.Move(dt);
    return ContainsPosition(p.position);
  };
  while (left != right) {
    if (advance_inside(*left)) {
      ++left;
      continue;
    }
    do {
      --right;
      if (left == right) return BufferExits(left);
    } while (!advance_inside(*right));
    std::iter_swap(left, right);
    ++left;
  }
  BufferExits(left);
}

void Cell::Sort() {
  BufferExits(std::partition(particles.begin(), particles.end(),
      [this](const Particle& p) { return ContainsPosition(p.position); }));
}

void Cell::BufferExits(std::vector<Particle>::iterator first_outside) {
  // Most cells lose only a few particles. Copy longer contiguous runs in bulk.
  if (particles.end() - first_outside >= 16) {
    particle_buffer.insert(particle_buffer.end(), first_outside, particles.end());
  } else {
    for (auto it = first_outside; it != particles.end(); ++it)
      particle_buffer.push_back(std::move(*it));
  }

  particles.erase(first_outside, particles.end());
}

void Cell::SetCharacteristicLength(double L) { this->L = L; }

void Cell::AddParticle(std::vector<Particle>& incoming) {
  auto write_it = incoming.begin();

  for (auto it = incoming.begin(); it != incoming.end(); ++it) {
    const bool inside_x =
        (it->position.x >= apex.x) && (it->position.x < apex.x + lx);
    const bool inside_y =
        (it->position.y >= apex.y) && (it->position.y < apex.y + ly);
    const bool inside_z =
        (it->position.z >= apex.z) && (it->position.z < apex.z + lz);

    if (inside_x && inside_y && inside_z) {
      particles.push_back(std::move(*it));
    } else {
      if (write_it != it) {
        *write_it = std::move(*it);
      }
      ++write_it;
    }
  }

  incoming.erase(write_it, incoming.end());
}

void Cell::AppendRoutedParticles(std::span<Particle> source,
                                 std::span<const std::size_t> indices) {
  if (indices.empty()) return;
  std::lock_guard<std::mutex> lock(particles_mutex_);
  if (indices.size() > particles.max_size() - particles.size())
    throw std::length_error("Particle batch exceeds cell capacity");
  const auto required = particles.size() + indices.size();
  if (required > particles.capacity()) {
    // Keep amortized growth: exact reserves would reallocate on every small influx.
    const auto capacity = particles.capacity();
    const auto grown = capacity + std::min(capacity, particles.max_size() - capacity);
    particles.reserve(std::max(required, grown));
  }
  for (auto index : indices) particles.push_back(std::move(source[index]));
}

bool Cell::TryAcceptParticle(Particle& particle) {
  if (!ContainsPosition(particle.position)) return false;

  std::lock_guard<std::mutex> lock(particles_mutex_);
  particles.push_back(std::move(particle));
  return true;
}

std::vector<Particle>& Cell::GetBuffer() { return particle_buffer; }

/*var Cell::get_var()
{
        var a(velocity.x, velocity.y, velocity.z, T, n);
        return a;
}*/

Point Cell::GetApex() const { return apex; }

Point Cell::GetCenter() const { return apex + this->GetSize() / 2; }

Point Cell::GetMassCenter() const { return mass_center; }

double Cell::GetDt() {
  this->CalculateDt();
  return dt;
}

double Cell::PeekDt() const { return dt; }

void Cell::SetDt(double dt) { this->dt = dt; }

void Cell::SetParameters(double S, double alpha, double T) {
  this->T = T;
  velocity =
      Point(S * sqrt(2 * T) * cos(alpha), S * sqrt(2 * T) * sin(alpha), 0);
}

void Cell::SetVelocity(Point velocity) { this->velocity = velocity; }

void Cell::SetTemperature(double t) { this->T = t; }

double Cell::GetKn() { return Kn; }

void Cell::SetReferenceParticleCount(double count) {
  if (!(count > 0) || !std::isfinite(count))
    throw std::invalid_argument("Reference particle count must be finite and positive");
  reference_particle_count_ = count;
}

double Cell::CalculateKn() {
  ValidateGasPopulation();
  if (particles.empty()) return Kn_l = std::numeric_limits<double>::infinity();
  // n/n0 = N / (N0 * Vgas/Vcell); N0 includes the model-particle weight.
  Kn_l = Kn * reference_particle_count_ * GetVolume() /
         (lx * ly * lz * particles.size());
  return Kn_l;
}

CellMoments Cell::ComputeMoments() const {
  CellMoments result;
  result.count = particles.size();
  double squared_speed = 0;
  for (const auto& particle : particles) {
    result.velocity += particle.velocity;
    squared_speed += particle.velocity * particle.velocity;
  }
  if (result.count != 0) {
    const double inv_count = 1.0 / static_cast<double>(result.count);
    result.velocity *= inv_count;
    squared_speed *= inv_count;
    result.energy = squared_speed / 2;
    result.temperature = (squared_speed - result.velocity * result.velocity) / 3;
  }
  return result;
}

void Cell::RefreshMoments() {
  const auto moments = ComputeMoments();
  velocity = moments.velocity;
  T = moments.temperature;
}

double Cell::CollisionFrequencyBound() const {
  ValidateGasPopulation();
  const auto n = particles.size();
  if (n < 2 || collision_parameters.kind == CollisionKind::None) return 0;
  const auto mean = ComputeMoments().velocity;
  return FrequencyFromPeculiarSpeedSum(SumSquaredPeculiarSpeeds(mean), CollisionNormalization());
}

long double Cell::SumSquaredPeculiarSpeeds(Point mean, double* maximum) const {
  double max_squared = 0;
  long double sum = 0;
  for (const auto& particle : particles) {
    const auto d = particle.velocity - mean;
    if (maximum) max_squared = std::max(max_squared, d * d);
    sum += static_cast<long double>(d.x) * d.x +
           static_cast<long double>(d.y) * d.y +
           static_cast<long double>(d.z) * d.z;
  }
  if (maximum) *maximum = max_squared;
  return sum;
}

double Cell::CollisionNormalization() const {
  const double denominator = std::sqrt(2.) * L * Kn * reference_particle_count_ * (volume_ / GetSize().Volume());
  if (!(denominator > 0) || !std::isfinite(denominator))
    throw std::runtime_error("Invalid collision normalization for time step");
  return denominator;
}

double Cell::FrequencyFromPeculiarSpeedSum(long double sum, double denominator) const {
  const auto n = particles.size();
  const double g = std::sqrt(2 * sum / (n - 1));
  const double rate = (n - 1) * collision_parameters.Rate(g) / denominator;
  if (!std::isfinite(rate) || rate < 0)
    throw std::runtime_error("Invalid collision frequency for time step");
  return rate;
}

double Cell::CalculateDt() { return PrepareTimeStep(true); }

double Cell::PrepareTimeStep(bool report_equilibrium) {
  ValidateGasPopulation();
  resolution = {};
  resolution.count = particles.size();
  if (volume_ == 0) return dt = std::numeric_limits<double>::infinity();
  RefreshMoments();
  dt = std::numeric_limits<double>::infinity();
  const bool collision_pairs = particles.size() >= 2 && collision_parameters.kind != CollisionKind::None;
  const long double peculiar = SumSquaredPeculiarSpeeds(velocity,
      collision_pairs ? &prepared_max_speed_squared_ : nullptr);
  const double local_temperature =
      particles.empty() ? 0 : double(peculiar / (3 * particles.size()));
  double c = std::sqrt(2 * local_temperature);
  double dtt = min(lx / (fabs(velocity.x) + c), ly / (fabs(velocity.y) + c));
  dtt = min(dtt, lz / (fabs(velocity.z) + c));
  if (dtt < dt) dt = dtt;
  resolution.transport = dt;
  const double axis_limits[] = {lx / (std::fabs(velocity.x) + c),
                                ly / (std::fabs(velocity.y) + c),
                                lz / (std::fabs(velocity.z) + c)};
  for (int axis = 0; axis < 3; ++axis)
    if (axis_limits[axis] == dt) {
      resolution.transport_axis = axis;
      break;
    }
  if (!collision_pairs) return dt;
  const double normalization = CollisionNormalization();
  resolution.frequency = FrequencyFromPeculiarSpeedSum(peculiar, normalization);
  if (local_temperature > 0) {
    const double power = collision_parameters.kind == CollisionKind::HS
                             ? 1
                             : 2 - 2 * collision_parameters.omega;
    const double unit_rate = collision_parameters.Rate(1);
    // For power in [0,1] the temperature factor grows at most as sqrt(4*T)
    // and the gamma ratio is between 0.9 and 1.2. With at most 2^64 particles,
    // these bounds keep every product and the division positive and finite.
    // Outside this range evaluate and validate the original formula.
    const auto ordinary = [](double x) { return x >= 0x1p-128 && x <= 0x1p128; };
    if (!report_equilibrium && power >= 0 && power <= 1 &&
        ordinary(local_temperature) && ordinary(unit_rate) && ordinary(normalization))
      return dt;
    // Gas parameters can change between cells and between steps.
    struct GammaCache {
      double power = std::numeric_limits<double>::quiet_NaN();
      double value = 0;
    };
    static thread_local GammaCache gamma;
    if (power != gamma.power)
      gamma = {power, std::tgamma((power + 3) / 2)};
    static const double gamma_three_halves = std::tgamma(1.5);
    const double moment = std::pow(4 * local_temperature, power / 2) *
                          gamma.value / gamma_three_halves;
    const double rate = particles.size() * unit_rate * moment / normalization;
    if (!(rate > 0) || !std::isfinite(rate))
      throw std::runtime_error("Invalid equilibrium frequency");
    if (!report_equilibrium) return dt;
    resolution.equilibrium_frequency = rate;
    resolution.mean_free_path =
        std::sqrt(8 * local_temperature / std::acos(-1.)) / rate;
  }
  return dt;
}

void Cell::SetKn(double Kn) { this->Kn = Kn; }

void Cell::AddNeighbor(Cell& neighbor) { neighbors.emplace_back(neighbor); }
void Cell::SortNeighbors() {
  for (Cell& neighbor : neighbors) {
    neighbor.AddParticle(particle_buffer);
  }
}

void Cell::Calculate() {
  Collisions();
  AdvanceParticles();
}

void Cell::CalculateWithPreparedMoments(bool sort_after_motion) {
  CollisionsWithPreparedMoments(std::exchange(prepared_max_speed_squared_, -1));
  // Surface reflections consume random samples in the original particle order.
  auto* geometry = body_boundary.GetGeometryPtr();
  if (sort_after_motion && (!geometry || geometry->PolygonCount() == 0)) {
    MoveAndSortParticles();
    return;
  }
  AdvanceParticles();
  if (sort_after_motion) Sort();
}

void Cell::AdvanceParticles() {
  Geometry::ExchangeCapture capture(defer_surface_exchange ? &surface_exchanges
                                                           : nullptr);
  if (body_boundary.GetGeometryPtr() &&
      body_boundary.GetGeometryPtr()->PolygonCount() > 0)
    body_boundary.BoundaryCondition(particles, dt, Random());
  else
    MoveParticles();
}


Point Cell::GetSize() const { return Point(abs(lx), abs(ly), abs(lz)); }

double Cell::GetCharacteristicLength() { return L; }

std::deque<std::unique_ptr<Cell>> Cell::Fragment(
    const std::unique_ptr<Geometry>& body) {
  std::deque<std::unique_ptr<Cell>> new_cells;
  for (size_t i = 0; i < 8; i++) {
    new_cells.emplace_back(std::make_unique<Cell>());
  }

  Point a(0, 0, 0);
  Point dl(lx / 2, ly / 2, lz / 2);

  for (size_t i = 0; i < 8; i++) {
    new_cells[i]->SetSize(dl);
  }

  a = apex;
  new_cells[0]->SetApex(a);

  Point shift(lx / 2, 0, 0);

  a = apex + shift;
  new_cells[1]->SetApex(a);

  shift.Set(0, ly / 2, 0);
  a = apex + shift;
  new_cells[2]->SetApex(a);

  shift.Set(0, 0, lz / 2);
  a = apex + shift;
  new_cells[3]->SetApex(a);

  shift.Set(lx / 2, ly / 2, 0);
  a = apex + shift;
  new_cells[4]->SetApex(a);

  shift.Set(lx / 2, 0, lz / 2);
  a = apex + shift;
  new_cells[5]->SetApex(a);

  shift.Set(0, ly / 2, lz / 2);
  a = apex + shift;
  new_cells[6]->SetApex(a);

  shift.Set(lx / 2, ly / 2, lz / 2);
  a = apex + shift;
  new_cells[7]->SetApex(a);

  for (size_t i = 0; i < 8; i++) {
    new_cells[i]->Initialize(particles.size() / 8, body);
  }

  return new_cells;
}

void Cell::SetInnerBoundary(InnerBoundary bound) { body_boundary = bound; }

double Cell::CalculateVolume() {
  auto* geometry = body_boundary.GetGeometryPtr();
  if (!geometry) {
    volume_ = GetSize().Volume();
    mass_center = GetCenter();
    return volume_;
  }
  const auto result = geometry->GasVolume(apex, GetSize());
  volume_ = result.gas;
  mass_center = result.gas_center.value_or(GetCenter());
  return volume_;
}
double Cell::GetVolume() const { return volume_; }
void Cell::ValidateGasPopulation() const {
  if (volume_ == 0 && (!particles.empty() || !particle_buffer.empty()))
    throw std::runtime_error(
        "Particles in fully solid cell at (" + std::to_string(apex.x) + "," +
        std::to_string(apex.y) + "," + std::to_string(apex.z) +
        "): N=" + std::to_string(particles.size() + particle_buffer.size()));
}

bool Cell::GetBodyMark() { return body_mark; }

Point Cell::GetParticleMassCenter() {
  Point particle_mass_center(0, 0, 0);
  for (const auto& particle : particles) {
    particle_mass_center += particle.position;
  }
  if (!particles.empty()) {
    particle_mass_center /= static_cast<double>(particles.size());
  }
  return particle_mass_center;
}

void Cell::CleanInnerParticles(const Geometry& body) {
  ValidateGasPopulation();
  if (particles.size() < 100) {
    Point ad = Point(0, 0, 0);
  }
  particle_buffer.insert(particle_buffer.end(),
                         std::make_move_iterator(particles.begin()),
                         std::make_move_iterator(particles.end()));
  const size_t buffered_count = particle_buffer.size();
  size_t removed_count = 0;
  std::array<Point, 3> sample_positions;
  std::array<Point, 3> sample_velocities;
  size_t sample_count = 0;

  particles.clear();

  for (auto& particle : particle_buffer) {
    if (!body.IsInnerPoint(particle.position)) {
      particles.push_back(std::move(particle));
    } else {
      if (sample_count < sample_positions.size()) {
        sample_positions[sample_count] = particle.position;
        sample_velocities[sample_count] = particle.velocity;
        ++sample_count;
      }
      ++removed_count;
    }
  }
  if (removed_count > 0) {
    LOG_WARNING() << "Removed " << removed_count
                  << " particles that entered the body geometry. Cell center: "
                  << GetCenter() << " size: " << GetSize()
                  << " buffer size: " << buffered_count;
    for (size_t idx = 0; idx < sample_count; ++idx) {
      LOG_DEBUG() << "Removed particle #" << idx
                  << " position=" << sample_positions[idx]
                  << " velocity=" << sample_velocities[idx];
    }
  }
  particle_buffer.clear();
}

void Cell::SetBodyMark(bool mark) { this->body_mark = mark; }

bool Cell::DebugTestParticle() {
  int i = 0;

  auto* geometry = this->body_boundary.GetGeometryPtr();
  if (!geometry) {
    return false;
  }

  for (const auto& particle : particles) {
    if (geometry->IsInnerPoint(particle.GetPosition())) {
      LOG_DEBUG() << particle.GetPosition() << "\t" << particle.GetVelocity();
      geometry->IsInnerPoint(particle.GetPosition());
      i++;
    }
  }
  return i > 0;
}
}  // namespace mc3d
