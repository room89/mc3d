// File: cell.h
// Program: MC3D
// Author: Khokhlov "AAsad" Ivan
// Version: 0.5.1
// Last modified: 18.05.10.
// Description: Program for calculation of rarefaid flows.

#pragma once
#include <cstdlib>
#include <deque>
#include <fstream>
#include <functional>
#include <iostream>
#include <memory>
#include <mutex>
#include <span>
#include <variant>
#include <vector>

#include "collision_parameters.h"
#include "statistical_moments.h"
// #include "free_boundary.h"
#include "geometry.h"
#include "inner_boundary.h"
#include "particle.h"
#include "point.h"
// #include <mpi.h>
// #include "free_boundary.h
// #include "Header.h"

using namespace std;
using namespace mc3d;

namespace mc3d {
struct CellMoments {
  std::size_t count = 0;
  Point velocity{0, 0, 0};
  double temperature = 0;
  double energy = 0;
};

struct CellResolution {
  std::size_t count = 0;
  double frequency = 0, transport = INFINITY;
  int transport_axis = -1;
  std::optional<double> equilibrium_frequency, mean_free_path;
};

class StatisticalDiagnostics;
class Cell {
  friend class StatisticalDiagnostics;

 private:
  friend class CellCluster;
  friend class CellVolumeTestAccess;
  friend class CellClusterTestAccess;
  // Only after CalculateDt(), with unchanged particles and stored moments.
  // Setting the common dt is allowed; no cache is retained across steps.
  void CalculateWithPreparedMoments(bool sort_after_motion = false);
  void MoveAndSortParticles();
  void BufferExits(std::vector<Particle>::iterator first_outside);
  void CollisionsWithPreparedMoments(double max_speed_squared = -1);
  double prepared_max_speed_squared_ = -1;
  void AdvanceParticles();
  void RefreshMoments();
  long double SumSquaredPeculiarSpeeds(Point mean, double* maximum = nullptr) const;
  double PrepareTimeStep(bool report_equilibrium);
  double CollisionNormalization() const;
  double FrequencyFromPeculiarSpeedSum(long double sum, double normalization) const;
  bool ContainsPosition(const Point& position) const {
    return position.x >= apex.x && position.x < apex.x + lx &&
           position.y >= apex.y && position.y < apex.y + ly &&
           position.z >= apex.z && position.z < apex.z + lz;
  }
  // Indices were validated by the cluster; cell bounds stay fixed during routing.
  void AppendRoutedParticles(std::span<Particle> source,
                             std::span<const std::size_t> indices);
  // Shared streams are an explicit opt-in; cluster-owned streams live in-place.
  std::variant<std::monostate, utils::RandomStream,
               std::shared_ptr<utils::RandomStream>> random_;
  utils::RandomStream& Random() {
    if (std::holds_alternative<std::monostate>(random_))
      random_.emplace<utils::RandomStream>(utils::RandomStream{});
    if (auto* owned = std::get_if<utils::RandomStream>(&random_)) return *owned;
    return *std::get<std::shared_ptr<utils::RandomStream>>(random_);
  }
  std::vector<Particle> particles;
  std::vector<Particle>
      particle_buffer;  // Particle that departing from the cell
  Point apex;
  double lx, ly, lz;  // size of cell
  double T;           // temperature in cell
  Point velocity;
  Point mass_center;
  double volume_;
  bool geometry_initialized_ = false;
  double Kn_l;  // локальый кнутсен
  double Kn;
  double L;   // характерный размер
  double dt;  //
  bool body_mark;  // is body inside cell
  double reference_particle_count_ = 1.0;  // reservoir count per full cell
  InnerBoundary body_boundary;
  std::vector<std::reference_wrapper<Cell>> neighbors;
  std::mutex particles_mutex_;

 public:
  bool defer_surface_exchange = false;
  std::vector<Geometry::Exchange> surface_exchanges;
  ConservedQuantity incoming_quantity;
  CellMoments ComputeMoments() const;
  double SampleInflowRounding() { return Random().Uniform(); }
  explicit Cell(std::shared_ptr<utils::RandomStream> random = nullptr);
  Cell(uint32_t seed, uint64_t stream_id);
  Cell(const Cell&) = delete;
  Cell& operator=(const Cell&) = delete;
  Cell(Cell&&) = delete;
  Cell& operator=(Cell&&) = delete;
  virtual ~Cell();

  virtual void MoveParticles();  // перемещение частиц
  virtual void Collisions();     // соударения между частицами
  void SortNeighbors();
  unsigned int GetParticleCount() const;  // возвращает количество частиц
  std::size_t CountInnerParticles(const Geometry& body) const;
  void SetSize(double lx, double ly, double lz);  // установка размера ячейки
  void SetSize(Point dl);
  void SetApex(Point a);  // установка "опорной" точки
  void SetCharacteristicLength(double length);
  void SetTemperature(double t);
  void SetWallTemperature(double t) { body_boundary.SetWallTemperature(t); }
  void SetParameters(double S, double alpha, double T);
  void SetVelocity(Point velocity);
  void SetKn(double Kn);
  CollisionParameters collision_parameters;
  void SetReferenceParticleCount(double count);
  void SetInnerBoundary(InnerBoundary bound);
  void SetBodyMark(bool mark);
  virtual bool Initialize(
      size_t N,
      const std::unique_ptr<Geometry>&
          body);  // инициализация ячейки (N-количество частиц)
  virtual double GenerateRandom(size_t N);
  virtual double GenerateRandom(unsigned int N, double T, Point V);
  std::vector<Particle> SampleFreeInflow(unsigned int N, double T, Point V, Point normal);
  // Generated local batches already belong to this cell; preserve sampler placement.
  void AppendGeneratedParticles(std::vector<Particle>&& incoming);
  virtual void GenerateHyperFreeRandom(unsigned int N, Point V, double T,
                                      Point normal, double dt,
                                      std::vector<Particle>& arrivals);
  void Sort();
  std::vector<Particle>& GetBuffer();
  void AddParticle(std::vector<Particle>& particles);
  bool TryAcceptParticle(Particle& particle);
  void FixParticle(unsigned int N, double T, Point V);
  double CalculateKn();
  Point GetApex() const;
  Point GetCenter() const;
  Point GetMassCenter() const;
  Point GetSize() const;
  double GetKn();
  double GetDt();
  double PeekDt() const;
  double GetVolume() const;
  void ValidateGasPopulation() const;
  Point GetParticleMassCenter();
  double GetCharacteristicLength();
  bool GetBodyMark();
  double CalculateVolume();
  void SetDt(double dt);
  double CalculateDt();
  double CollisionFrequencyBound() const;
  CellResolution resolution;
  void AddNeighbor(Cell& neighbor);
  friend ostream& operator<<(ostream& o, const Cell& c);
  friend class CellCollisionTestAccess;
  bool WriteFile(ofstream* file);
  bool WriteFile();
  void Calculate();
  std::deque<std::unique_ptr<Cell>> Fragment(
      const std::unique_ptr<Geometry>& body);
  void CleanInnerParticles(const Geometry& body);

  bool DebugTestParticle();

};
}  // namespace mc3d
