// File: boundary.h
// Program: MC3D
// Author: Khokhlov "AAsad" Ivan
// Last modified: 16.12.10.
// Description: Program for calculation of rarefaid flows.

#pragma once

#include <deque>
#include <functional>
#include <vector>

#include "boundary.h"
#include "cell.h"

namespace mc3d {
class FreeBoundary : public Boundary {
 protected:
  struct InflowCell {
    std::reference_wrapper<Cell> cell;
    double pending_particles = 0;
    unsigned int Accumulate(double incoming, unsigned int minimum_batch);
  };
  std::vector<InflowCell> cells_;
  double IntegratedInflow(double dt) const;
  unsigned int AccumulateInflow(InflowCell& entry, double dt,
                               unsigned int minimum_batch);
  unsigned int np;
  double density_ratio_ = 1;
  double Vn;
  double T;
  double S;
  Point V;

 public:
  void SetReservoir(double ratio, double temperature, Point velocity);
  double TransportTimeLimit() const override;
  void BindCells(std::deque<Cell>& cluster_cells) override;
  virtual void SetNp(unsigned int np);
  BoundaryInflow GenerateInflow(double dt) override;
  FreeBoundary(Point pstn, Point nrml, unsigned int np, double S, double T,
               double alpha = 0);
  FreeBoundary();
  ~FreeBoundary();
};
}  // namespace mc3d
