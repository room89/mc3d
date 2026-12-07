#include "free_boundary.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utils/logger.hpp>
#include <utils/utils.hpp>

namespace mc3d {

FreeBoundary::FreeBoundary() {}

FreeBoundary::~FreeBoundary() {}

FreeBoundary::FreeBoundary(Point pstn, Point nrml, unsigned int np, double S,
                           double T, double alpha) {
  // A plane through the origin still has an axis: use its normal, not position.
  if ((nrml.x != 0) + (nrml.y != 0) + (nrml.z != 0) != 1 ||
      !std::isfinite(nrml.Mod()) || nrml.Mod() == 0)
    throw std::invalid_argument("Open boundary requires an axis-aligned normal");
  nrml.Normalize();
  this->nrml = nrml;
  this->pstn = pstn;

  this->np = np;
  this->T = T;
  this->V.Set(S * sqrt(2 * T) * cos(alpha), S * sqrt(2 * T) * sin(alpha), 0);
  this->S = S;

  Vn = -(V * nrml);

  LOG_DEBUG() << "Velocity: (" << V.x << ", " << V.y << ", " << V.z
              << ") Vn: " << Vn << " pstn " << pstn;
}

void FreeBoundary::SetReservoir(double ratio,double temperature,Point velocity) {
  if(!(ratio>0) || !std::isfinite(ratio) || !(temperature>0) || !std::isfinite(temperature) || !std::isfinite(velocity.Mod())) throw std::invalid_argument("Invalid reservoir");
  density_ratio_=ratio;T=temperature;V=velocity;Vn=-(V*nrml);
}
double FreeBoundary::TransportTimeLimit() const {
  double limit = std::numeric_limits<double>::infinity();
  if (np == 0) return limit;
  const double thermal = std::sqrt(2*T);
  for (const auto& entry : cells_) {
    const auto size = entry.cell.get().GetSize();
    limit = std::min({limit, size.x/(std::abs(V.x)+thermal), size.y/(std::abs(V.y)+thermal), size.z/(std::abs(V.z)+thermal)});
  }
  return limit;
}

void FreeBoundary::BindCells(std::deque<Cell>& cluster_cells) {
  cells_.clear();
  for (auto& cell : cluster_cells) {
    if (abs(nrml * (cell.GetCenter() - pstn)) <
        0.6 * abs(nrml * cell.GetSize())) {
      cells_.push_back({cell, 0});
    }
  }
}

double FreeBoundary::IntegratedInflow(double dt) const {
  return dt * np * density_ratio_ * utils::IncomingFlux(Vn, T);
}

unsigned int FreeBoundary::AccumulateInflow(InflowCell& entry, double dt,
                                            unsigned int minimum_batch) {
  if (dt <= 0 || np == 0) return 0;
  return entry.Accumulate(IntegratedInflow(dt) / abs(entry.cell.get().GetSize() * nrml),
                          minimum_batch);
}

unsigned int FreeBoundary::InflowCell::Accumulate(double incoming, unsigned int minimum_batch) {
  // Keep the fractional flux in this cell across variable time steps.
  if (!std::isfinite(incoming) || incoming > std::numeric_limits<unsigned int>::max()-pending_particles)
    throw std::overflow_error("Reservoir inflow exceeds batch capacity");
  pending_particles += std::max(0.0, incoming);
  if (pending_particles < minimum_batch) return 0;
  const auto count = static_cast<unsigned int>(pending_particles);
  pending_particles -= count;
  return count;
}

BoundaryInflow FreeBoundary::GenerateInflow(double dt) {
  BoundaryInflow result;
  if (cells_.empty() || dt <= 0 || np == 0) return result;
  const double flux = IntegratedInflow(dt);
  for (auto& entry : cells_) {
    // Batch temperature normalization requires at least three particles.
    const double incoming = flux / abs(entry.cell.get().GetSize() * nrml);
    const auto count = entry.Accumulate(incoming, 3);
    if (count > 0)
      result.local.push_back({entry.cell, entry.cell.get().SampleFreeInflow(count, T, V, nrml)});
  }
  return result;
}

void FreeBoundary::SetNp(unsigned int np) { this->np = np; }

}  // namespace mc3d
