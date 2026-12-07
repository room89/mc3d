#include "simulation_runner.h"
#include "buffered_csv.h"
#include <charconv>
#include <cmath>
#include <iomanip>
#include <sstream>
#include <stdexcept>
#include "utils/logger.hpp"
#include "utils/stopwatch.hpp"
namespace mc3d {
namespace {

constexpr std::size_t kSnapshotBufferSize = 256 * 1024;
constexpr int kOutputPrecision = 8;
constexpr double kSnapshotTolerance = 1e-9;

template <typename Int>
void AppendIntegral(std::string& out, Int value) {
  char buffer[32];
  auto result = std::to_chars(std::begin(buffer), std::end(buffer), value);
  if (result.ec == std::errc()) {
    out.append(buffer, static_cast<std::size_t>(result.ptr - buffer));
  } else {
    out.append(std::to_string(value));
  }
}

void AppendDouble(std::string& out, double value) {
  char buffer[64];
  auto result = std::to_chars(std::begin(buffer), std::end(buffer), value,
                              std::chars_format::general, kOutputPrecision);
  if (result.ec == std::errc()) {
    out.append(buffer, static_cast<std::size_t>(result.ptr - buffer));
  } else {
    std::ostringstream fallback;
    fallback.setf(std::ios::scientific);
    fallback.precision(kOutputPrecision > 0 ? kOutputPrecision - 1 : 0);
    fallback << value;
    out.append(fallback.str());
  }
}

}  // namespace

CellVolumeSummary SnapshotWriter::WriteCellGeometry() {
  CellVolumeSummary summary;
  std::ofstream output("cell_geometry.csv");
  BufferedCsv out(output);
  out << "index;x;y;z;dx;dy;dz;region;Vcell;Vgas;Vsolid;gas_fraction\n";
  size_t index = 0;
  long double full = 0, gas = 0, solid = 0;
  for (const auto& cell : cluster_.cells) {
    auto a = cell.GetApex(), s = cell.GetSize();
    auto v = cluster_.body_ ? cluster_.body_->GasVolume(a, s)
                            : CellVolume{s.Volume(), s.Volume(), 0,
                                         CellRegion::Gas, a + s / 2};
    if (std::abs(v.gas - cell.GetVolume()) > 1e-12 * v.full)
      throw std::runtime_error("Stale cell gas volume");
    ++summary.counts[static_cast<size_t>(v.region)];
    full += v.full;
    gas += v.gas;
    solid += v.solid;
    const char* names[] = {"gas", "cut", "solid"};
    out << index++ << ';' << a.x << ';' << a.y << ';' << a.z << ';' << s.x
        << ';' << s.y << ';' << s.z << ';'
        << names[static_cast<size_t>(v.region)] << ';' << v.full << ';' << v.gas
        << ';' << v.solid << ';' << v.gas / v.full << '\n';
  }
  out.Flush();
  output.close();
  SimulationRunner::RequireWrite(bool(output));
  summary.full = full;
  summary.gas = gas;
  summary.solid = solid;
  return summary;
}

void SnapshotWriter::SetBinaryOutput(bool enabled) { binary_output_ = enabled; }

bool SnapshotWriter::WriteFile(const std::string& file_name) {
  std::ofstream file(file_name, std::ios::out | std::ios::binary);
  if (!file) {
    LOG_ERROR() << "Failed to open output file: " << file_name;
    return false;
  }

  const bool success = binary_output_ ? WriteBinarySnapshot(file) : WriteTextSnapshot(file);
  file.close();
  if (!success || !file) return false;
  if (cluster_.body_ && cluster_.body_->SurfaceHeatingEnabled())
    return cluster_.body_->WriteSurfaceSnapshot(file_name + ".surface.csv", cluster_.t);
  return true;
}

bool SnapshotWriter::WriteFile() {
  if (cluster_.body_ && cluster_.body_->SurfaceHeatingEnabled() &&
      !cluster_.body_->WriteSurfaceSnapshot("data.dat.surface.csv", cluster_.t)) return false;
  std::ofstream file1("data.dat");
  for (auto& cell : cluster_.cells) {
    cell.ValidateGasPopulation();
    auto ap = cell.GetCenter();

    file1 << ap << "\t"
          << (cell.GetVolume() > 0 && cluster_.density > 0
                  ? double(cell.GetParticleCount()) /
                        (cell.GetVolume() * cluster_.density)
                  : 0.0)
          << "\t" << cell.ComputeMoments().temperature << '\n';
  }
  file1.close();
  return file1.good();
}

bool SnapshotWriter::WriteTextSnapshot(std::ofstream& file) {
  std::string buffer;
  // Allow the last complete row to cross the write threshold.
  constexpr std::size_t rowAllowance = 256;
  const auto rows = std::min(cluster_.cells.size(), kSnapshotBufferSize / rowAllowance);
  buffer.reserve((rows + 1) * rowAllowance);
  buffer.append("x;y;z;N;ro;T;vx;vy;vz;E\n");

  for (auto& cell : cluster_.cells) {
    cell.ValidateGasPopulation();
    const auto center = cell.GetCenter();
    const auto moments = cell.ComputeMoments();
    const auto velocity = moments.velocity;
    const unsigned int particle_count = cell.GetParticleCount();
    const double density_value =
        cell.GetVolume() > 0 && cluster_.density != 0.0
            ? static_cast<double>(particle_count) / (cell.GetVolume() * cluster_.density)
            : 0.0;

    AppendDouble(buffer, center.x);
    buffer.push_back(';');
    AppendDouble(buffer, center.y);
    buffer.push_back(';');
    AppendDouble(buffer, center.z);
    buffer.push_back(';');
    AppendIntegral(buffer, particle_count);
    buffer.push_back(';');
    AppendDouble(buffer, density_value);
    buffer.push_back(';');
    AppendDouble(buffer, moments.temperature);
    buffer.push_back(';');
    AppendDouble(buffer, velocity.x);
    buffer.push_back(';');
    AppendDouble(buffer, velocity.y);
    buffer.push_back(';');
    AppendDouble(buffer, velocity.z);
    buffer.push_back(';');
    AppendDouble(buffer, moments.energy);
    buffer.push_back('\n');
    if (buffer.size() >= kSnapshotBufferSize) {
      file.write(buffer.data(), static_cast<std::streamsize>(buffer.size()));
      if (!file) return false;
      buffer.clear();
    }
  }

  file.write(buffer.data(), static_cast<std::streamsize>(buffer.size()));
  file.flush();
  return file.good();
}

bool SnapshotWriter::WriteBinarySnapshot(std::ofstream& file) {
  static constexpr char kMagic[4] = {'M', 'C', '3', 'D'};
  file.write(kMagic, sizeof(kMagic));

  const std::uint32_t version = 1;
  file.write(reinterpret_cast<const char*>(&version), sizeof(version));

  const std::uint64_t record_count = static_cast<std::uint64_t>(cluster_.cells.size());
  file.write(reinterpret_cast<const char*>(&record_count),
             sizeof(record_count));

  const double density_reference = cluster_.density;
  file.write(reinterpret_cast<const char*>(&density_reference),
             sizeof(density_reference));

  if (!file) {
    return false;
  }

  // Append each field's existing wire representation, without struct padding.
  constexpr std::size_t record_bytes = 9 * sizeof(double) + sizeof(std::uint32_t);
  std::string buffer;
  buffer.reserve(std::min<std::size_t>(record_count, kSnapshotBufferSize / record_bytes + 1) * record_bytes);
  auto append = [&](const auto& value) {
    buffer.append(reinterpret_cast<const char*>(&value), sizeof(value));
  };

  for (auto& cell : cluster_.cells) {
    cell.ValidateGasPopulation();
    const auto center = cell.GetCenter();
    const auto moments = cell.ComputeMoments();
    const auto velocity = moments.velocity;
    const std::uint32_t particle_count =
        static_cast<std::uint32_t>(cell.GetParticleCount());
    const double density_value =
        cell.GetVolume() > 0 && cluster_.density != 0.0
            ? static_cast<double>(particle_count) / (cell.GetVolume() * cluster_.density)
            : 0.0;
    const double temperature = moments.temperature;
    const double energy = moments.energy;

    append(center.x);
    append(center.y);
    append(center.z);
    append(particle_count);
    append(density_value);
    append(temperature);
    append(velocity.x);
    append(velocity.y);
    append(velocity.z);
    append(energy);

    if (buffer.size() >= kSnapshotBufferSize) {
      file.write(buffer.data(), static_cast<std::streamsize>(buffer.size()));
      if (!file) return false;
      buffer.clear();
    }
  }

  file.write(buffer.data(), static_cast<std::streamsize>(buffer.size()));
  file.flush();
  return file.good();
}

bool SnapshotWriter::WriteSpeedFile(const char* file_name) {
  std::ofstream file1(file_name);
  Point ap;
  for (auto& cell : cluster_.cells) {
    cell.ValidateGasPopulation();
    ap = cell.GetCenter();
    file1 << ap << cell.ComputeMoments().velocity << '\n';
  }
  file1.close();
  return file1.good();
}

bool SnapshotWriter::WriteSpeedFile() {
  std::ofstream file1("speed.dat");
  Point ap;
  for (auto& cell : cluster_.cells) {
    cell.ValidateGasPopulation();
    ap = cell.GetCenter();

    file1 << ap << "\t" << cell.ComputeMoments().velocity << '\n';
  }

  file1.close();
  return file1.good();
}

bool SnapshotWriter::WriteTimes() {
  if (cluster_.proc_id == 0) {
    std::ofstream times_file("time.dat");

    deque<double>::iterator time_iter = cluster_.times.begin();

    int i = 0;

    while (time_iter != cluster_.times.end()) {
      times_file << i << "\t" << cluster_.times[i] << "\t" << cluster_.sort_times[i] << "\t"
                 << cluster_.send_times[i] << "\t" << cluster_.bound_times[i] << "\t"
                 << cluster_.calc_times[i] << endl;

      i++;
      time_iter++;
    }

    times_file.close();
    return times_file.good();
  }
  return true;
}

bool SnapshotWriter::WriteCellFile(const std::string& init_file) {
  std::ofstream file(init_file);
  if (!file.is_open()) {
    LOG_ERROR() << "Can't open file: " << init_file;
    return false;
  }

  file << "cluster" << '\n';

  for (auto& cell : cluster_.cells) {
    cell.ValidateGasPopulation();
    const auto moments = cell.ComputeMoments();
    Point V = moments.velocity;
    double S = std::sqrt((V.x * V.x + V.y * V.y) / 2 * moments.temperature);
    double alpha = (V.x == 0 && V.y == 0) ? 0 : M_PI / 2 - std::atan(V.x / V.y);
    if (V.x > 100000 * V.y) {
      V.x > 0 ? alpha = 0 : alpha = 3.141592654;
    }

    file << "\tcell" << '\n';

    file << "\t\tapex\t" << cell.GetApex() << '\n';

    file << "\t\tsize\t" << cell.GetSize() << '\n';

    file << "\t\tS\t" << S << '\n';

    file << "\t\talpha\t" << alpha << '\n';

    file << "\t\tparticles\t" << cell.GetParticleCount() << '\n';

    file << "\t\ttemperature\t" << moments.temperature << '\n';

    file << "\t\tL\t" << cell.GetCharacteristicLength() << '\n';

    file << "\tendcell" << '\n';

  }

  file.close();
  return file.good();
}

void SimulationRunner::SetSnapshotInterval(double interval) {
  if (interval > 0.0) {
    snapshot_interval_ = interval;
    next_snapshot_time_ = interval;
  } else {
    snapshot_interval_ = 0.0;
    next_snapshot_time_ = 0.0;
  }
}

bool SimulationRunner::UpdateSnapshotSchedule() {
  if (snapshot_interval_ <= 0.0) {
    return true;
  }

  if (next_snapshot_time_ <= 0.0) {
    next_snapshot_time_ = snapshot_interval_;
  }

  if (cluster_.t + kSnapshotTolerance >= next_snapshot_time_) {
    while (cluster_.t + kSnapshotTolerance >= next_snapshot_time_) {
      next_snapshot_time_ += snapshot_interval_;
    }
    return true;
  }

  return false;
}

void SimulationRunner::Compute(ProgressCallbacks callbacks) {
  if (resolution_diagnostics_ && !steps_) {
    std::ofstream out("resolution_steps.csv");
    out << "step;time;end_time;dt;transport_limit;collision_limit;max_dt_nu;"
           "solid;unavailable;N0;N1;N2_4;N5_9;N10_19;N20_49;N50_plus;dx_lt05;"
           "dx_05_1;dx_1_2;dx_2_5;dx_ge5;dy_lt05;dy_05_1;dy_1_2;dy_2_5;dy_ge5;"
           "dz_lt05;dz_05_1;dz_1_2;dz_2_5;dz_ge5;dt_le005;dt_005_01;dt_01_02;"
           "dt_gt02;limiter;limiting_cell;axis;boundary\n";
    out.close();
    RequireWrite(bool(out));
  }
  // A new Compute call can follow external changes to the cluster.
  const bool continuous_inventory = callbacks == ProgressCallbacks::ObserveOnly ||
                                    (!progress && !runtime_progress);
  size_t step = 0;
  RuntimeControl control(runtime_control_path_, cluster_.thread_pool_.GetCapacity());
  std::chrono::steady_clock::duration work{};
  while (cluster_.t < cluster_.t_end && !stop_requested) {
    auto workers=control.WaitBeforeStep(work, [] { return stop_requested != 0; });
    if(stop_requested) break;
    cluster_.thread_pool_.SetActiveThreadCount(workers);
    if(runtime_progress) runtime_progress(cluster_.t, steps_, control.Mode(), workers);
    const auto started = std::chrono::steady_clock::now();
    {
      ++step;
      LOG_INFO() << "Time step:" << step;
      utils::Stopwatch stopwatch("ClusterStep");
      AdvanceStep(step > 1 && continuous_inventory);
    }
    work = std::chrono::steady_clock::now() - started;
    if(progress) progress(cluster_.t, steps_);
  }
  if (resolution_diagnostics_ && steps_) FlushLastResolution();
  if (statistics_) statistics_->Write();
}

void SimulationRunner::SetForceReference(double area, double speed, double alpha) {
  const double q = 0.5 * speed * speed;
  const double scale = q * area;
  if (!(area > 0) || !std::isfinite(area) || !(speed > 0) ||
      !std::isfinite(speed) || !std::isfinite(alpha) ||
      !(scale > 0) || !std::isfinite(scale))
    throw std::invalid_argument("Force coefficients require positive finite area and speed, and finite flow angle");
  if (body_loads_.is_open())
    throw std::logic_error("Cannot change force reference after recording loads");
  reference_area_ = area;
  dynamic_pressure_ = q;
  flow_angle_ = alpha;
  force_scale_ = scale;
}

void SimulationRunner::WriteBodyLoads(const StepResult& result) {
  if (!cluster_.body_ || cluster_.body_->PolygonCount() == 0) return;
  if (!body_loads_.is_open()) {
    body_loads_.open("body_loads.csv");
    body_loads_ << std::setprecision(17);
    body_loads_ << "time;dt;Fx;Fy;Fz;mean_Fx;mean_Fy;mean_Fz";
    if (force_scale_)
      body_loads_ << ";reference_area;dynamic_pressure;flow_angle;Cx;Cy;Cz;Cd;Cl;mean_Cx;mean_Cy;mean_Cz;mean_Cd;mean_Cl";
    body_loads_ << '\n';
  }
  body_loads_ << result.time << ';' << result.dt;
  for (const auto& f : {result.body_force, result.mean_body_force})
    body_loads_ << ';' << f.x << ';' << f.y << ';' << f.z;
  if (force_scale_) {
    body_loads_ << ';' << reference_area_ << ';' << dynamic_pressure_ << ';' << flow_angle_;
    for (const auto& f : {result.body_force, result.mean_body_force}) {
      const Point c = f / *force_scale_;
      const double cd = c.x * std::cos(flow_angle_) + c.y * std::sin(flow_angle_);
      const double cl = -c.x * std::sin(flow_angle_) + c.y * std::cos(flow_angle_);
      body_loads_ << ';' << c.x << ';' << c.y << ';' << c.z << ';' << cd << ';' << cl;
    }
  }
  body_loads_ << '\n';
  body_loads_.flush();
  RequireWrite(bool(body_loads_));
}

void SimulationRunner::FlushLastResolution() {
  if (!pending_resolution_ || pending_resolution_->number != steps_) return;
  // SyncDt updates cell resolution before the step. The values remain available
  // after the step if the runner stops before another SyncDt.
  WriteResolutionCells(*pending_resolution_);
  pending_resolution_.reset();
}

void SimulationRunner::WriteResolutionCells(ResolutionStep step) {
  std::ofstream output("resolution_cells_" + std::to_string(step.number) + ".csv");
  BufferedCsv detail(output);
  detail << "step;time;end_time;index;region;status;N;gas_fraction;nu_bound;"
            "nu_eq;lambda_eq;dx_lambda;dy_lambda;dz_lambda;dt_nu;transport_limit\n";
  std::ostringstream prefix;
  prefix.exceptions(std::ios::failbit | std::ios::badbit);
  prefix.imbue(output.getloc());
  prefix << std::setprecision(output.precision()) << step.number << ';'
         << step.start << ';' << step.start + step.dt << ';';
  const auto row_prefix = prefix.view();
  std::size_t index = 0;
  for (const auto& cell : cluster_.cells) {
    const auto& r = cell.resolution;
    const auto size = cell.GetSize();
    const auto volume = cell.GetVolume();
    detail << row_prefix << index++ << ';'
           << (volume == 0             ? "solid"
               : volume == size.Volume() ? "gas"
                                         : "cut")
           << ';'
           << (volume == 0          ? "solid"
               : r.mean_free_path   ? "valid"
               : r.count < 2        ? "low_population"
               : cell.collision_parameters.kind == CollisionKind::None
                   ? "collisions_disabled"
                   : "cold")
           << ';' << r.count << ';' << volume / size.Volume() << ';'
           << r.frequency << ';';
    if (r.equilibrium_frequency) detail << *r.equilibrium_frequency;
    detail << ';';
    if (r.mean_free_path) detail << *r.mean_free_path;
    for (double extent : {size.x, size.y, size.z}) {
      detail << ';';
      if (r.mean_free_path) detail << extent / *r.mean_free_path;
    }
    detail << ';' << step.dt * r.frequency << ';';
    if (std::isfinite(r.transport)) detail << r.transport;
    detail << '\n';
  }
  detail.Flush();
  output.close();
  RequireWrite(bool(output));
}

void SimulationRunner::WriteResolution() {
  const auto step = steps_ + 1;
  const bool detailed =
      steps_ == 0 || cluster_.t + cluster_.dt >= cluster_.t_end ||
      (snapshot_interval_ <= 0 ||
       cluster_.t + cluster_.dt + kSnapshotTolerance >= next_snapshot_time_);
  std::ofstream summary("resolution_steps.csv",
                        steps_ ? std::ios::app : std::ios::out);
  summary.precision(17);
  if (!steps_)
    summary << "step;time;end_time;dt;transport_limit;collision_limit;max_dt_"
               "nu;solid;unavailable;N0;N1;N2_4;N5_9;N10_19;N20_49;N50_plus;dx_"
               "lt05;dx_05_1;dx_1_2;dx_2_5;dx_ge5;dy_lt05;dy_05_1;dy_1_2;dy_2_"
               "5;dy_ge5;dz_lt05;dz_05_1;dz_1_2;dz_2_5;dz_ge5;dt_le005;dt_005_"
               "01;dt_01_02;dt_gt02;limiter;limiting_cell;axis;boundary\n";
  std::array<std::size_t, 7> population{};
  std::array<std::size_t, 15> spatial{};
  std::array<std::size_t, 4> temporal{};
  std::size_t index = 0, solid = 0, unavailable = 0;
  double max_ratio = 0;
  long collision_cell = -1, transport_cell = -1;
  int transport_axis = -1;
  for (const auto& cell : cluster_.cells) {
    const auto& r = cell.resolution;
    const auto size = cell.GetSize();
    const auto n = r.count;
    if (r.frequency > 0 &&
        cluster_.collision_courant / r.frequency == cluster_.collision_dt &&
        collision_cell < 0)
      collision_cell = index;
    if (r.transport * cluster_.Cu == cluster_.transport_dt &&
        transport_cell < 0) {
      transport_cell = index;
      transport_axis = r.transport_axis;
    }
    if (cell.GetVolume() == 0)
      ++solid;
    else
      ++population[n == 0   ? 0
                   : n == 1 ? 1
                   : n < 5  ? 2
                   : n < 10 ? 3
                   : n < 20 ? 4
                   : n < 50 ? 5
                            : 6];
    if (!r.mean_free_path) ++unavailable;
    const double ratio = cluster_.dt * r.frequency;
    if (cell.GetVolume() > 0)
      ++temporal[ratio <= .05 ? 0 : ratio <= .1 ? 1 : ratio <= .2 ? 2 : 3];
    if (r.mean_free_path) {
      int axis = 0;
      for (double extent : {size.x, size.y, size.z}) {
        const double q = extent / *r.mean_free_path;
        ++spatial[5 * axis + (q < .5  ? 0
                              : q < 1 ? 1
                              : q < 2 ? 2
                              : q < 5 ? 3
                                      : 4)];
        ++axis;
      }
    }
    max_ratio = std::max(max_ratio, ratio);
    ++index;
  }
  summary << step << ';' << cluster_.t << ';' << cluster_.t + cluster_.dt << ';'
          << cluster_.dt << ';';
  if (std::isfinite(cluster_.transport_dt)) summary << cluster_.transport_dt;
  summary << ';';
  if (std::isfinite(cluster_.collision_dt)) summary << cluster_.collision_dt;
  summary << ';' << max_ratio << ';' << solid << ';' << unavailable;
  for (auto count : population) summary << ';' << count;
  for (auto count : spatial) summary << ';' << count;
  for (auto count : temporal) summary << ';' << count;
  const char* limiter = cluster_.dt == cluster_.t_end - cluster_.t ? "end_time"
                        : cluster_.collision_dt <= cluster_.transport_dt
                            ? "collision"
                            : "transport";
  summary << ';' << limiter << ';';
  if (std::string(limiter) == "collision")
    summary << collision_cell << ";;";
  else if (std::string(limiter) == "transport") {
    if (transport_cell >= 0)
      summary << transport_cell << ';' << transport_axis << ';';
    else {
      summary << ";;";
      for (size_t b = 0; b < cluster_.boundary_cond_outer.size(); ++b)
        if (cluster_.boundary_cond_outer[b]->TransportTimeLimit() *
                cluster_.Cu ==
            cluster_.transport_dt) {
          summary << b;
          break;
        }
    }
  } else
    summary << ";;";
  summary << '\n';
  summary.close();
  RequireWrite(bool(summary));
  const ResolutionStep resolution{step, cluster_.t, cluster_.dt};
  if (detailed) {
    WriteResolutionCells(resolution);
    pending_resolution_.reset();
  } else
    pending_resolution_ = resolution;
}

StepResult SimulationRunner::Step() { return AdvanceStep(false); }

StepResult SimulationRunner::AdvanceStep(bool reuse_balance_inventory) {
  cluster_.before_step = [this, reuse_balance_inventory] {
    if (resolution_diagnostics_) WriteResolution();
    if (statistics_) statistics_->BeforeStep(reuse_balance_inventory);
  };
  StepResult result;
  try {
    // The runner-installed callback only observes the pre-collision state.
    result = cluster_.AdvanceTimeStep(true, resolution_diagnostics_);
  } catch (...) {
    cluster_.before_step = {};
    throw;
  }
  cluster_.before_step = {};
  ++steps_;
  if (statistics_) statistics_->AfterStep();
  WriteBodyLoads(result);
  if (result.inner_particles > 0)
    LOG_WARNING() << "Particles inside body at time " << result.time << ": " << result.inner_particles;
  if (UpdateSnapshotSchedule()) {
    if (statistics_) statistics_->Write();
    std::ostringstream name;
    name << "data" << result.time << ".dat";
    RequireWrite(writer_.WriteFile(name.str()));
  }
  return result;
}
void SimulationRunner::RequireWrite(bool success) {
  if (!success) throw std::runtime_error("Failed to write simulation output");
}
} // namespace mc3d
