#include "collision_model.h"

#include <algorithm>
#include <cmath>

#include "collision_scattering.h"
namespace mc3d {
void CollisionModel::Apply(std::vector<Particle>& particles, Point velocity,
                           double L, double Kn_l, double dt,
                           utils::RandomStream& random) {
  (void)ApplyWithStats(particles, velocity, L, Kn_l, dt, random);
}
CollisionStats CollisionModel::ApplyWithStats(std::vector<Particle>& particles,
                                              Point velocity, double L,
                                              double Kn_l, double dt,
                                              utils::RandomStream& random) {
  return ApplyWithStats(particles, velocity, L, Kn_l, dt, random, {});
}
CollisionStats CollisionModel::ApplyWithStats(
    std::vector<Particle>& particles, Point velocity, double L, double Kn_l,
    double dt, utils::RandomStream& random,
    const CollisionParameters& parameters) {
  return ApplyWithSpeedBound(particles, velocity, L, Kn_l, dt, random, parameters, -1);
}

CollisionStats CollisionModel::ApplyWithSpeedBound(
    std::vector<Particle>& particles, Point velocity, double L, double Kn_l,
    double dt, utils::RandomStream& random, const CollisionParameters& parameters,
    double max_speed_squared) {
  parameters.Validate();
  CollisionStats stats;
  if (particles.size() < 2 || dt <= 0 || parameters.kind == CollisionKind::None)
    return stats;

  // Bound every relative speed by twice the largest peculiar speed. A thermal
  // mean is not an upper bound and causes population-dependent missed events.
  auto speed_squared = [velocity](const Point& v) {
    const Point c = v - velocity;
    return c * c;
  };
  if (max_speed_squared < 0) {
    max_speed_squared = 0;
    for (const auto& p : particles)
      max_speed_squared = std::max(max_speed_squared, speed_squared(p.velocity));
  }
  const auto rate = parameters.PrepareRate();
  double majorant_rate = rate(2 * std::sqrt(max_speed_squared));
  if (max_speed_squared == 0 && majorant_rate == 0) return stats;
  // N*(N-1)/2 distinct unordered pairs, with particle weight set by N0.
  double factor = 2 * sqrt(2.) * L * Kn_l / (particles.size() - 1);
  double frequency_t = factor / majorant_rate;

  double t = 0;

  auto& rng = random.Engine();

  std::uniform_int_distribution<std::size_t> first(0, particles.size() - 1);
  std::uniform_int_distribution<std::size_t> second(0, particles.size() - 2);

  while (t <= dt) {
    double r = random.Uniform();

    if (r <= 0) r = 3.e-5;

    double tau = -frequency_t * log(r);
    t += tau;
    if (t > dt) break;

    // Every attempt must sample all particles, even when a time step contains
    // fewer attempts than N/2. Restarting at the vector prefix biases
    // collisions.
    const auto i = first(rng);
    auto j = second(rng);
    if (j >= i) ++j;
    auto particle_1 = particles.begin() + i;
    auto particle_2 = particles.begin() + j;

    Point v1 = particle_1->GetVelocity();
    Point v2 = particle_2->GetVelocity();

    Point velocity_sum = v1 + v2;

    Point g = v2 - v1;
    double gmod = g.Mod();

    double rr = random.Uniform();

    const double pair_rate = rate(gmod);
    if (pair_rate > majorant_rate * (1 + 1e-12))
      throw std::logic_error("Collision rate exceeds majorant");
    if (pair_rate / majorant_rate > rr) {
      double r1 = random.Uniform();
      double r2 = random.Uniform();

      const Point g1 = detail::IsotropicRelativeVelocity(gmod, r1, r2);

      v1 = (velocity_sum - g1) * 0.5;
      v2 = (velocity_sum + g1) * 0.5;

      ++stats.accepted_collisions;
      particle_1->velocity = v1;
      particle_2->velocity = v2;
      const double new_max = std::max({max_speed_squared, speed_squared(v1), speed_squared(v2)});
      if (new_max > max_speed_squared) {
        max_speed_squared = new_max;
        majorant_rate = rate(2 * std::sqrt(max_speed_squared));
        frequency_t = factor / majorant_rate;
      }
    }
  }
  return stats;
}

}  // namespace mc3d
