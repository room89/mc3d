// File: Geometry.h
// Program: MC3D
// Author: Khokhlov "AAsad" Ivan
// Version: 0.4.0
// Last modified: 11.10.10.
// Description: Program for calculation of rarefied flows.

#pragma once

#include <array>
#include <cstddef>
#include <deque>
#include <fstream>
#include <iomanip>
#include <memory>
#include <mutex>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "boundary.h"
#include "cell_volume.h"
#include "exception.h"
#include "poligon.h"
// #include "inner_boundary.h"

namespace mc3d {
namespace {
// const double Pi = 3.141592654;
}

class Geometry {
 protected:
  std::deque<std::unique_ptr<Polygon>> poligons;
  std::mutex force_mutex_;
  // Subclasses editing polygon vertices/topology must invalidate before edits.
  bool supported_volume_ = false;
  void InvalidateQueries() {
    supported_volume_ = false;
    cell_boundaries_prepared_ = false;
    query_bounds_.reset();
    query_tolerance_.reset();
    query_triangles_.clear();
    for (auto& rays : parity_rays_) rays.clear();
  }

 private:
  bool cell_boundaries_prepared_ = false;
  struct QueryTriangle {
    Point origin;
    Point e1;
    Point e2;
    double determinant_scale;
  };
  static QueryTriangle PrepareTriangle(const Polygon& polygon);
  std::optional<double> RayTriangle(std::size_t index, Point start,
                                    Point direction, double direction_length) const;
  static std::optional<double> IntersectTriangle(const QueryTriangle& triangle,
      Point start, Point direction, double direction_length);
  struct RayFactors {
    Point cross;
    std::optional<double> inverse_det;
  };
  static RayFactors PrepareRay(const QueryTriangle& triangle, Point direction,
                               double direction_length);
  static std::optional<double> IntersectPrepared(const QueryTriangle& triangle,
      Point start, Point direction, const RayFactors& factors);
  std::vector<QueryTriangle> query_triangles_;
  std::array<std::vector<RayFactors>, 3> parity_rays_;
  std::optional<std::pair<Point, Point>> query_bounds_;
  std::optional<double> query_tolerance_;
  double thermal_particle_weight_ = 0;
  Point step_impulse_{0, 0, 0};
  double step_heat_ = 0;

 public:
  struct Exchange {
    Geometry* body;
    Polygon* polygon;
    Point impulse;
    double energy;
  };

 private:
  inline static thread_local std::vector<Exchange>* exchange_sink_ = nullptr;

 public:
  class ExchangeCapture {
    std::vector<Exchange>* previous_;

   public:
    explicit ExchangeCapture(std::vector<Exchange>* sink)
        : previous_(exchange_sink_) {
      exchange_sink_ = sink;
    }
    ~ExchangeCapture() { exchange_sink_ = previous_; }
    ExchangeCapture(const ExchangeCapture&) = delete;
    ExchangeCapture& operator=(const ExchangeCapture&) = delete;
  };
  struct SurfaceHit {
    Polygon* polygon;
    double fraction;
  };
  CellVolume GasVolume(Point apex, Point size) const;
  bool SupportsGasVolume() const {
    return supported_volume_ || PolygonCount() == 0;
  }
  Geometry();
  Geometry(const char* file_name);
  ~Geometry();
  void WriteGeometryFile(const char* file_name, const char* boby_name);
  void Fragment(double Lmax);
  // void CreateCone(Point apex1, Point apex2, double H);
  void CreateWedge(double x = -.25, double width = .5, double length = .5,
                   double alpha = 3.141592654 / 18);
  void CreatePyramid(double x = -.25, double width = .5, double length = .5,
                     double H = .16);
  void CreateCube(double x = -.25, double width = .5, double length = .5,
                  double H = .5);
  void CreateCylinder(double x = -.25, double radius = .25, double length = .5,
                      int segments = 32);
  Point MassCenter();
  void Move(Point a);
  void Scale(double e);
  std::size_t PolygonCount() const;
  const Polygon& GetPolygon(std::size_t index) const;
  bool IsInnerPoint(Point test_point) const;
  std::optional<SurfaceHit> FirstIntersection(Point start, Point displacement);
  std::optional<Point> ExteriorPoint(Point interior) const;
  // Prepare on the setup thread. Geometry must not be edited during queries.
  void PrepareQueries();
  // Orient faces before caching triangle edges for cell initialization.
  void PrepareCellBoundaries();
  std::pair<Point, Point> Bounds() const;
  double SurfaceTolerance() const;
  void AccumulateForce(Polygon& polygon, Point impulse, double energy = 0);
  // Call setup/update only when particle workers are idle.
  Point TakeStepImpulse();
  double TakeStepHeat();
  void ResetStepSurfaceExchange();
  void ConfigureSurfaceHeating(double temperature, double heat_capacity,
                               double particle_weight);
  bool SurfaceHeatingEnabled() const { return thermal_particle_weight_ > 0; }
  void UpdateSurfaceTemperatures();
  bool WriteSurfaceSnapshot(const std::string& path, double time) const;
  pair<Point, Point> Size();
  double DistanceToPoint(Point p);
  int FixPolygons();

  void ReverseNormals();

  friend class InnerBoundary;
};
}  // namespace mc3d
