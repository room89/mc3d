#include "giper_free_boundary.h"

#include <cmath>
#include <limits>
#include <stdexcept>

namespace mc3d {

HyperFreeBoundary::HyperFreeBoundary() {}

HyperFreeBoundary::HyperFreeBoundary(Point pstn, Point nrml, unsigned int np,
                                     double S, double T, double alpha)
    : FreeBoundary(pstn, nrml, np, S, T, alpha) {}

HyperFreeBoundary::~HyperFreeBoundary() {}

BoundaryInflow HyperFreeBoundary::GenerateInflow(double dt) {
  BoundaryInflow result;
  if (cells_.empty() || dt <= 0 || np == 0) return result;
  const double flux = IntegratedInflow(dt);
  for (auto& entry : cells_) {
    const double expected = flux / abs(entry.cell.get().GetSize() * nrml);
    unsigned int count = 0;
    if (stochastic_rounding_) {
      if (!std::isfinite(expected) || expected < 0 ||
          expected > std::numeric_limits<unsigned int>::max() - 1.0)
        throw std::overflow_error("Reservoir inflow exceeds batch capacity");
      count = static_cast<unsigned int>(expected + entry.cell.get().SampleInflowRounding());
    } else {
      count = entry.Accumulate(expected, 1);
    }
    if (count > 0)
      entry.cell.get().GenerateHyperFreeRandom(count, V, T, nrml, dt, result.transit);
  }

  return result;
}
}  // namespace mc3d
