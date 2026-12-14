#include "simulation_runner.h"
#include "cell_cluster.h"

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <limits>
#include <memory>
#include <numbers>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>
#include <thread>
#include <type_traits>

#include "boundary.h"
#include "geometry.h"
#include "particle.h"
#include "point.h"
#include "solver_setup.h"
#include "utils/utils.hpp"

namespace mc3d {

class CellClusterTestAccess {
 public:
  static const std::vector<Particle>& Particles(const Cell& cell) { return cell.particles; }

  static std::vector<Particle>& MutableParticles(Cell& cell) { return cell.particles; }
  static void MoveAndSort(Cell& cell) { cell.MoveAndSortParticles(); }
  static std::vector<Particle>& Buffer(CellCluster& cluster) { return cluster.partile_buffer; }
  // Materialize only in the legacy gather-oracle tests; production keeps spans.
  static void Gather(CellCluster& cluster) {
    auto sources = cluster.GatherParticles();
    std::vector<Particle> logical;
    for (const auto& source : sources)
      logical.insert(logical.end(), source.particles->begin(), source.particles->end());
    for (const auto& source : sources) source.particles->clear();
    cluster.partile_buffer = std::move(logical);
  }
  static void DirectTransport(CellCluster& cluster) {
    auto sources = cluster.GatherParticles();
    cluster.DistributeSources(sources, cluster.partile_buffer);
  }
  static void RouteGathered(CellCluster& cluster) {
    CellCluster::OutgoingSources sources;
    std::size_t total = 0;
    auto append = [&](std::vector<Particle>& b) {
      if (!b.empty()) { total += b.size(); sources.push_back({&b,total}); }
    };
    append(cluster.partile_buffer);
    for (auto& cell : cluster.cells) append(cell.GetBuffer());
    cluster.DistributeSources(sources, cluster.partile_buffer);
  }
  static void ReferenceRoute(CellCluster& cluster) {
    std::vector<Particle> remaining;
    for (auto& particle : cluster.partile_buffer) {
      std::size_t destination = 0;
      if (!cluster.FindCellIndex(particle.position, destination) ||
          !cluster.cell_lookup_[destination] ||
          !cluster.cell_lookup_[destination]->TryAcceptParticle(particle))
        remaining.push_back(particle);
    }
    cluster.partile_buffer = std::move(remaining);
  }

  static std::size_t CountBody(CellCluster& c) { return c.CountBodyParticles(); }
  static std::size_t Candidates(const CellCluster& c) { return c.body_check_cells_.size(); }
  static bool Cached(const CellCluster& c) { return c.body_check_bounds_.has_value(); }
  static void ClearCells(CellCluster& c) { c.cells.clear(); c.cell_lookup_.clear(); }
  // Fault injection for the worker-draining test only: synthetic opposing walls
  // exercise the reflection limit, not supported-volume initialization.
  static void FaultBoundary(CellCluster& c, std::unique_ptr<Geometry> body) {
    c.body_ = std::move(body);
    c.body_->PrepareQueries();
    for (auto& cell : c.cells)
      cell.SetInnerBoundary(
          InnerBoundary(*c.body_, cell.GetCenter(), cell.GetSize().Mod()));
  }
  static Geometry* Body(CellCluster& c) { return c.body_.get(); }
  static void BodyCells(CellCluster& c, std::unique_ptr<Geometry> body, int n) {
    c.body_ = std::move(body);
    if (c.body_) c.body_->PrepareQueries();
    for (int i = 0; i < n; ++i) {
      c.cells.emplace_back(123, i);
      auto& cell = c.cells.back();
      cell.SetApex({-.5 + (i % 100) * .01, -.1, -.1});
      cell.SetSize(.01, .2, .2);
      cell.particles.emplace_back(Point(0, 0, 0), Point(1, 2, 3));
      cell.particles.emplace_back(Point(-.5, 0, 0), Point(3, 2, 1));
      cell.particles.emplace_back(Point(5, 5, 5), Point(0, 0, 0));
      c.cell_lookup_.push_back(&cell);
    }
  }
  static std::size_t BodyOracle(const CellCluster& c) {
    if (!c.body_ || !c.body_->PolygonCount()) return 0;
    const auto [lo, hi] = c.body_->Bounds();
    std::size_t count = 0;
    for (const auto& cell : c.cells) {
      auto p = cell.GetApex(), d = cell.GetSize();
      if (p.x <= hi.x && p.x+d.x >= lo.x && p.y <= hi.y && p.y+d.y >= lo.y &&
          p.z <= hi.z && p.z+d.z >= lo.z)
        for (const auto& particle : cell.particles)
          count += c.body_->IsInnerPoint(particle.position);
    }
    return count;
  }
  static double GetDt(const CellCluster& cluster) { return cluster.dt; }
  static void ConfigureTime(CellCluster& cluster, double cu, double t, double end) {
    cluster.Cu = cu; cluster.t = t; cluster.t_end = end;
  }
  static void SyncDt(CellCluster& cluster) { cluster.SyncDt(); }
  static void StopPool(CellCluster& cluster) { cluster.thread_pool_.Stop(); }
  static utils::Pcg32 Engine(const Cell& cell) {
    if (const auto* owned = std::get_if<utils::RandomStream>(&cell.random_))
      return utils::RandomStream(*owned).Engine();
    return std::get<std::shared_ptr<utils::RandomStream>>(cell.random_)->Engine();
  }
  static utils::RandomStream& Random(Cell& cell) { return cell.Random(); }
  static bool Lazy(const Cell& cell) {
    return std::holds_alternative<std::monostate>(cell.random_);
  }
  static Point StoredVelocity(const Cell& cell) { return cell.velocity; }
  static double StoredTemperature(const Cell& cell) { return cell.T; }


  static const std::vector<Cell*>& GetLookup(const CellCluster& cluster) {
    return cluster.cell_lookup_;
  }

  static bool FindCellIndex(const CellCluster& cluster, const Point& position,
                            std::size_t& index) {
    return cluster.FindCellIndex(position, index);
  }

  static std::size_t BufferSize(const CellCluster& cluster) {
    return cluster.partile_buffer.size();
  }

  static double GetSnapshotInterval(const SimulationRunner& runner) {
    return runner.SnapshotInterval();
  }

  static double GetNextSnapshotTime(const SimulationRunner& runner) {
    return runner.NextSnapshotTime();
  }

  static double GetTime(const CellCluster& cluster) { return cluster.t; }

  static bool RunTimeStep(CellCluster& cluster) { return cluster.TimeStep().finished; }

  static void DistributeParticles(CellCluster& cluster,
                                  std::vector<Particle>& buffer) {
    cluster.DistributeParticles(buffer);
  }
};

}  // namespace mc3d

namespace {

constexpr double kKn = 0.05;
constexpr double kCu = 0.2;
constexpr double kS = 10.0;
constexpr double kAlpha = 0.0;
constexpr double kTemperature = 1.0;

class ScopedWorkingDirectory {
 public:
  explicit ScopedWorkingDirectory(const std::string& name)
      : original_(std::filesystem::current_path()),
        target_(CreateUniqueDirectory(name)) {
    std::filesystem::current_path(target_);
  }

  ScopedWorkingDirectory(const ScopedWorkingDirectory&) = delete;
  ScopedWorkingDirectory& operator=(const ScopedWorkingDirectory&) = delete;

  ~ScopedWorkingDirectory() {
    std::error_code ec;
    std::filesystem::current_path(original_, ec);
    std::filesystem::remove_all(target_, ec);
  }

  const std::filesystem::path& Path() const { return target_; }

 private:
  static std::filesystem::path CreateUniqueDirectory(const std::string& name) {
    static std::atomic<unsigned> counter{0};
    const auto temp_root = std::filesystem::temp_directory_path();
    while (true) {
      const auto stamp =
          std::chrono::steady_clock::now().time_since_epoch().count();
      const auto candidate =
          temp_root / (name + "_" + std::to_string(stamp) + "_" +
                       std::to_string(counter.fetch_add(1)));
      if (std::filesystem::create_directory(candidate)) {
        return candidate;
      }
    }
  }

  std::filesystem::path original_;
  std::filesystem::path target_;
};

}  // namespace

TEST(CellClusterInitializeTest, SynchronizesDtAcrossCells) {
  auto geometry = std::make_unique<mc3d::Geometry>();

  mc3d::CellCluster cluster(mc3d::CellCluster::kDefaultThreadPoolSize, 123);
  mc3d::SimulationRunner runner(cluster);
  cluster.SetApex(mc3d::Point(0.0, 0.0, 0.0));
  cluster.SetSize(2.0, 1.0, 1.0);
  cluster.SetEndTime(0.5);
  ASSERT_TRUE(cluster.Initialize(2, 1, 1, 0.0, kKn, kCu, std::move(geometry),
                                 kS, kAlpha, kTemperature));

  const double dt = mc3d::CellClusterTestAccess::GetDt(cluster);
  const auto& lookup = mc3d::CellClusterTestAccess::GetLookup(cluster);

  ASSERT_EQ(lookup.size(), 2U);
  EXPECT_GT(dt, 0.0);
  for (mc3d::Cell* cell_ptr : lookup) {
    ASSERT_NE(cell_ptr, nullptr);
    EXPECT_DOUBLE_EQ(cell_ptr->PeekDt(), dt);
  }
}

TEST(CellClusterInitializeTest, NonUnitDomainPreservesReservoirNormalization) {
  ScopedWorkingDirectory guard("mc3d_reference_density");
  mc3d::SimulationConfig cfg;
  cfg.Lx=2; cfg.Ly=3; cfg.Lz=4;
  cfg.cells_x=4; cfg.cells_y=2; cfg.cells_z=2;
  cfg.particles_per_cell=64;
  mc3d::CellCluster cluster(1, 123);
  mc3d::SimulationRunner runner(cluster);
  cluster.SetApex({0,0,0}); cluster.SetSize(cfg.Lx,cfg.Ly,cfg.Lz);
  ASSERT_TRUE(cluster.Initialize(cfg.cells_x,cfg.cells_y,cfg.cells_z,
      mc3d::ReferenceParticleDensity(cfg),.1,.3,
      std::make_unique<mc3d::Geometry>(),0,0,1));
  for (auto* cell:mc3d::CellClusterTestAccess::GetLookup(cluster)) {
    EXPECT_EQ(cell->GetParticleCount(),64U);
    EXPECT_NEAR(cell->CalculateKn(),.1,1e-14);
  }
  ASSERT_TRUE(runner.Writer().WriteFile("normalized.dat"));
  std::ifstream input("normalized.dat");
  std::string line;
  std::getline(input,line);
  while(std::getline(input,line)) {
    std::replace(line.begin(),line.end(),';',' ');
    std::istringstream row(line);
    double x,y,z,count,density;
    ASSERT_TRUE(bool(row>>x>>y>>z>>count>>density));
    EXPECT_EQ(count,64);
    EXPECT_NEAR(density,1,1e-12);
  }
}

namespace mc3d::test {

class CountingBoundary : public mc3d::Boundary {
 public:
  int call_count = 0;
  double last_dt = 0.0;

  int ProcessOutgoing(std::vector<mc3d::Particle>& /*particles*/,
                        double dt) override {
    ++call_count;
    last_dt = dt;
    return 0;
  }
};

}  // namespace mc3d::test

TEST(CellClusterInitializeTest, PopulatesLookupAndFindsCells) {
  auto geometry = std::make_unique<mc3d::Geometry>();

  mc3d::CellCluster cluster(mc3d::CellCluster::kDefaultThreadPoolSize, 123);
  mc3d::SimulationRunner runner(cluster);
  cluster.SetApex(mc3d::Point(0.0, 0.0, 0.0));
  cluster.SetSize(1.0, 1.0, 1.0);
  ASSERT_TRUE(cluster.Initialize(1, 1, 1, 0.0, kKn, kCu, std::move(geometry),
                                 kS, kAlpha, kTemperature));

  const auto& lookup = mc3d::CellClusterTestAccess::GetLookup(cluster);
  ASSERT_EQ(lookup.size(), 1U);
  EXPECT_NE(lookup.front(), nullptr);

  std::size_t index = std::numeric_limits<std::size_t>::max();
  const bool inside = mc3d::CellClusterTestAccess::FindCellIndex(
      cluster, mc3d::Point(0.25, 0.25, 0.25), index);
  EXPECT_TRUE(inside);
  EXPECT_EQ(index, 0U);

  const bool outside = mc3d::CellClusterTestAccess::FindCellIndex(
      cluster, mc3d::Point(-0.1, 0.0, 0.0), index);
  EXPECT_FALSE(outside);
}

TEST(CellClusterInitializeTest, CleansParticleBufferAndMarksBodyCells) {
  auto geometry = std::make_unique<mc3d::Geometry>();
  geometry->CreateCube(-0.5, 1.0, 1.0, 1.0);

  mc3d::CellCluster cluster(mc3d::CellCluster::kDefaultThreadPoolSize, 123);
  mc3d::SimulationRunner runner(cluster);
  cluster.SetApex(mc3d::Point(-0.5, -0.5, -0.5));
  cluster.SetSize(1.0, 1.0, 1.0);
  cluster.SetEndTime(0.5);
  ASSERT_TRUE(cluster.Initialize(1, 1, 1, 200.0, kKn, kCu, std::move(geometry),
                                 kS, kAlpha, kTemperature));

  const auto& lookup = mc3d::CellClusterTestAccess::GetLookup(cluster);
  ASSERT_EQ(lookup.size(), 1U);
  mc3d::Cell* cell = lookup.front();
  ASSERT_NE(cell, nullptr);

  EXPECT_EQ(mc3d::CellClusterTestAccess::BufferSize(cluster), 0U);
  EXPECT_TRUE(cell->GetBodyMark());
}

TEST(CellClusterGridTest, FindCellIndexUsesHalfOpenDomain) {
  auto geometry = std::make_unique<mc3d::Geometry>();

  mc3d::CellCluster cluster(mc3d::CellCluster::kDefaultThreadPoolSize, 123);
  mc3d::SimulationRunner runner(cluster);
  cluster.SetApex(mc3d::Point(0.0, 0.0, 0.0));
  cluster.SetSize(1.0, 1.0, 1.0);
  cluster.SetEndTime(0.1);
  ASSERT_TRUE(cluster.Initialize(1, 1, 1, 0.0, kKn, kCu, std::move(geometry),
                                 kS, kAlpha, kTemperature));

  std::size_t index = std::numeric_limits<std::size_t>::max();
  EXPECT_TRUE(mc3d::CellClusterTestAccess::FindCellIndex(
      cluster, mc3d::Point(0.0, 0.5, 0.5), index));
  EXPECT_FALSE(mc3d::CellClusterTestAccess::FindCellIndex(
      cluster, mc3d::Point(1.0, 0.5, 0.5), index));
  const double epsilon = 1e-6;
  EXPECT_TRUE(mc3d::CellClusterTestAccess::FindCellIndex(
      cluster, mc3d::Point(epsilon, epsilon, epsilon), index));
  EXPECT_EQ(index, 0U);
}

TEST(CellClusterDistributionTest, DistributeParticlesAcceptsAndRejects) {
  auto geometry = std::make_unique<mc3d::Geometry>();

  mc3d::CellCluster cluster(mc3d::CellCluster::kDefaultThreadPoolSize, 123);
  mc3d::SimulationRunner runner(cluster);
  cluster.SetApex(mc3d::Point(0.0, 0.0, 0.0));
  cluster.SetSize(2.0, 1.0, 1.0);
  cluster.SetEndTime(0.1);
  ASSERT_TRUE(cluster.Initialize(2, 1, 1, 0.0, kKn, kCu, std::move(geometry),
                                 kS, kAlpha, kTemperature));

  std::vector<mc3d::Particle> buffer;
  buffer.emplace_back(mc3d::Point(0.25, 0.25, 0.25),
                      mc3d::Point(0.0, 0.0, 0.0));
  buffer.emplace_back(mc3d::Point(1.5, 0.25, 0.25), mc3d::Point(0.0, 0.0, 0.0));
  buffer.emplace_back(mc3d::Point(2.5, 0.25, 0.25), mc3d::Point(0.0, 0.0, 0.0));

  mc3d::CellClusterTestAccess::DistributeParticles(cluster, buffer);

  const auto& lookup = mc3d::CellClusterTestAccess::GetLookup(cluster);
  ASSERT_EQ(lookup.size(), 2U);
  ASSERT_NE(lookup[0], nullptr);
  ASSERT_NE(lookup[1], nullptr);

  EXPECT_EQ(lookup[0]->GetParticleCount(), 1U);
  EXPECT_EQ(lookup[1]->GetParticleCount(), 1U);
  ASSERT_EQ(buffer.size(), 1U);
  EXPECT_DOUBLE_EQ(buffer.front().position.x, 2.5);
}

TEST(CellClusterSnapshotTest, ZeroIntervalDisablesScheduling) {
  mc3d::CellCluster cluster(mc3d::CellCluster::kDefaultThreadPoolSize, 123);
  mc3d::SimulationRunner runner(cluster);
  runner.SetSnapshotInterval(0.0);

  EXPECT_DOUBLE_EQ(mc3d::CellClusterTestAccess::GetSnapshotInterval(runner),
                   0.0);
  EXPECT_DOUBLE_EQ(mc3d::CellClusterTestAccess::GetNextSnapshotTime(runner),
                   0.0);
}

TEST(CellClusterSnapshotTest, PositiveIntervalInitialisesNextTime) {
  mc3d::CellCluster cluster(mc3d::CellCluster::kDefaultThreadPoolSize, 123);
  mc3d::SimulationRunner runner(cluster);
  runner.SetSnapshotInterval(0.25);

  EXPECT_DOUBLE_EQ(mc3d::CellClusterTestAccess::GetSnapshotInterval(runner),
                   0.25);
  EXPECT_DOUBLE_EQ(mc3d::CellClusterTestAccess::GetNextSnapshotTime(runner),
                   0.25);
}

TEST(CellClusterSnapshotTest, TimeStepHonoursSnapshotSchedule) {
  ScopedWorkingDirectory guard("mc3d_cluster_snapshot_test");

  auto geometry = std::make_unique<mc3d::Geometry>();

  mc3d::CellCluster cluster(mc3d::CellCluster::kDefaultThreadPoolSize, 123);
  mc3d::SimulationRunner runner(cluster);
  cluster.SetApex(mc3d::Point(0.0, 0.0, 0.0));
  cluster.SetSize(1.0, 1.0, 1.0);
  cluster.SetEndTime(0.25);
  runner.SetSnapshotInterval(0.1);
  ASSERT_TRUE(cluster.Initialize(1, 1, 1, 25.0, kKn, kCu, std::move(geometry),
                                 kS, kAlpha, kTemperature));

  bool finished = false;
  int steps = 0;
  while (!finished && steps < 500) {
    finished = runner.Step().finished;
    ++steps;
  }
  EXPECT_TRUE(finished);
  EXPECT_GT(steps, 0);

  constexpr std::string_view kSnapshotPrefix = "data";
  constexpr std::string_view kSnapshotExtension = ".dat";
  std::vector<double> snapshot_times;
  for (const auto& entry : std::filesystem::directory_iterator(guard.Path())) {
    if (entry.is_regular_file()) {
      const auto filename = entry.path().filename().string();
      if (filename.rfind(kSnapshotPrefix, 0) == 0 &&
          filename.ends_with(kSnapshotExtension)) {
        const auto time_part = filename.substr(
            kSnapshotPrefix.size(), filename.size() - kSnapshotPrefix.size() -
                                        kSnapshotExtension.size());
        try {
          if (!time_part.empty()) {
            snapshot_times.push_back(std::stod(time_part));
          }
        } catch (const std::exception&) {
          // ignore parsing errors
        }
      }
    }
  }

  EXPECT_FALSE(snapshot_times.empty());
  std::sort(snapshot_times.begin(), snapshot_times.end());
  EXPECT_GE(snapshot_times.front(), 0.1);
  EXPECT_GE(snapshot_times.back(), 0.2);
  EXPECT_NEAR(mc3d::CellClusterTestAccess::GetNextSnapshotTime(runner), 0.3,
              1e-6);
  EXPECT_NEAR(mc3d::CellClusterTestAccess::GetTime(cluster), 0.25, 1e-9);
}

TEST(CellClusterSnapshotWriters, WriteTextSnapshotProducesExpectedColumns) {
  ScopedWorkingDirectory guard("mc3d_snapshot_text_test");

  auto geometry = std::make_unique<mc3d::Geometry>();

  mc3d::CellCluster cluster(mc3d::CellCluster::kDefaultThreadPoolSize, 123);
  mc3d::SimulationRunner runner(cluster);
  cluster.SetApex(mc3d::Point(0.0, 0.0, 0.0));
  cluster.SetSize(1.0, 1.0, 1.0);
  cluster.SetEndTime(0.1);
  ASSERT_TRUE(cluster.Initialize(1, 1, 1, 0.0, kKn, kCu, std::move(geometry),
                                 kS, kAlpha, kTemperature));
  runner.Writer().SetBinaryOutput(false);

  const auto snapshot_path = guard.Path() / "snapshot.dat";
  ASSERT_TRUE(runner.Writer().WriteFile(snapshot_path.string()));

  std::ifstream input(snapshot_path);
  ASSERT_TRUE(input.is_open());

  std::string header;
  ASSERT_TRUE(std::getline(input, header));
  EXPECT_EQ(header, "x;y;z;N;ro;T;vx;vy;vz;E");

  std::string row;
  ASSERT_TRUE(std::getline(input, row));
  std::vector<std::string> columns;
  std::stringstream ss(row);
  std::string cell;
  while (std::getline(ss, cell, ';')) {
    columns.push_back(cell);
  }
  ASSERT_EQ(columns.size(), 10U);

  const auto as_double = [](const std::string& value) {
    return std::stod(value);
  };

  EXPECT_NEAR(as_double(columns[0]), 0.5, 1e-9);
  EXPECT_NEAR(as_double(columns[1]), 0.5, 1e-9);
  EXPECT_NEAR(as_double(columns[2]), 0.5, 1e-9);
  EXPECT_EQ(columns[3], "0");
  EXPECT_NEAR(as_double(columns[4]), 0.0, 1e-12);
  EXPECT_NEAR(as_double(columns[5]), 0.0, 1e-12);
  EXPECT_NEAR(as_double(columns[6]), 0.0, 1e-12);
  EXPECT_NEAR(as_double(columns[7]), 0.0, 1e-12);
  EXPECT_NEAR(as_double(columns[8]), 0.0, 1e-12);
  EXPECT_NEAR(as_double(columns[9]), 0.0, 1e-12);

  EXPECT_FALSE(std::getline(input, row));
}

TEST(CellClusterSnapshotWriters, WriteBinarySnapshotProducesExpectedLayout) {
  ScopedWorkingDirectory guard("mc3d_snapshot_binary_test");

  auto geometry = std::make_unique<mc3d::Geometry>();

  mc3d::CellCluster cluster(mc3d::CellCluster::kDefaultThreadPoolSize, 123);
  mc3d::SimulationRunner runner(cluster);
  cluster.SetApex(mc3d::Point(0.0, 0.0, 0.0));
  cluster.SetSize(1.0, 1.0, 1.0);
  cluster.SetEndTime(0.1);
  ASSERT_TRUE(cluster.Initialize(1, 1, 1, 0.0, kKn, kCu, std::move(geometry),
                                 kS, kAlpha, kTemperature));
  runner.Writer().SetBinaryOutput(true);

  const auto snapshot_path = guard.Path() / "snapshot.bin";
  ASSERT_TRUE(runner.Writer().WriteFile(snapshot_path.string()));

  std::ifstream input(snapshot_path, std::ios::binary);
  ASSERT_TRUE(input.is_open());

  char magic[4];
  input.read(magic, sizeof(magic));
  ASSERT_EQ(input.gcount(), static_cast<std::streamsize>(sizeof(magic)));
  EXPECT_EQ(std::string(magic, sizeof(magic)), "MC3D");

  std::uint32_t version = 0;
  input.read(reinterpret_cast<char*>(&version), sizeof(version));
  EXPECT_EQ(version, 1U);

  std::uint64_t record_count = 0;
  input.read(reinterpret_cast<char*>(&record_count), sizeof(record_count));
  EXPECT_EQ(record_count, 1U);

  double density_reference = -1.0;
  input.read(reinterpret_cast<char*>(&density_reference),
             sizeof(density_reference));
  EXPECT_DOUBLE_EQ(density_reference, 0.0);

  double x = 0.0;
  double y = 0.0;
  double z = 0.0;
  std::uint32_t particle_count = 0;
  double density_value = -1.0;
  double temperature = -1.0;
  double vx = -1.0;
  double vy = -1.0;
  double vz = -1.0;
  double energy = -1.0;

  input.read(reinterpret_cast<char*>(&x), sizeof(x));
  input.read(reinterpret_cast<char*>(&y), sizeof(y));
  input.read(reinterpret_cast<char*>(&z), sizeof(z));
  input.read(reinterpret_cast<char*>(&particle_count), sizeof(particle_count));
  input.read(reinterpret_cast<char*>(&density_value), sizeof(density_value));
  input.read(reinterpret_cast<char*>(&temperature), sizeof(temperature));
  input.read(reinterpret_cast<char*>(&vx), sizeof(vx));
  input.read(reinterpret_cast<char*>(&vy), sizeof(vy));
  input.read(reinterpret_cast<char*>(&vz), sizeof(vz));
  input.read(reinterpret_cast<char*>(&energy), sizeof(energy));

  EXPECT_NEAR(x, 0.5, 1e-9);
  EXPECT_NEAR(y, 0.5, 1e-9);
  EXPECT_NEAR(z, 0.5, 1e-9);
  EXPECT_EQ(particle_count, 0U);
  EXPECT_NEAR(density_value, 0.0, 1e-12);
  EXPECT_NEAR(temperature, 0.0, 1e-12);
  EXPECT_NEAR(vx, 0.0, 1e-12);
  EXPECT_NEAR(vy, 0.0, 1e-12);
  EXPECT_NEAR(vz, 0.0, 1e-12);
  EXPECT_NEAR(energy, 0.0, 1e-12);

  char extra;
  EXPECT_FALSE(input.read(&extra, 1));
  EXPECT_TRUE(input.eof());
}

TEST(CellClusterIntegrationTest, RunsComputeAndInvokesBoundary) {
  ScopedWorkingDirectory guard("mc3d_cluster_integration_test");

  auto geometry = std::make_unique<mc3d::Geometry>();

  mc3d::CellCluster cluster(mc3d::CellCluster::kDefaultThreadPoolSize, 123);
  mc3d::SimulationRunner runner(cluster);
  cluster.SetApex(mc3d::Point(0.0, 0.0, 0.0));
  cluster.SetSize(1.0, 1.0, 1.0);
  cluster.SetEndTime(0.05);
  runner.SetSnapshotInterval(1.0);
  runner.Writer().SetBinaryOutput(false);

  ASSERT_TRUE(cluster.Initialize(1, 1, 1, 10.0, kKn, kCu, std::move(geometry),
                                 kS, kAlpha, kTemperature));

  auto boundary = std::make_unique<mc3d::test::CountingBoundary>();
  auto* boundary_ptr = boundary.get();
  cluster.SetBoundaryCondition(std::move(boundary));

  runner.Compute();

  EXPECT_NEAR(mc3d::CellClusterTestAccess::GetTime(cluster), 0.05, 1e-6);
  ASSERT_NE(boundary_ptr, nullptr);
  EXPECT_GT(boundary_ptr->call_count, 0);
  EXPECT_GT(boundary_ptr->last_dt, 0.0);
}

TEST(CellClusterDistributionTest,
     AcceptsExactInternalFacesAndLowerDomainCorner) {
  mc3d::CellCluster cluster(2, 123);
  mc3d::SimulationRunner runner(cluster);
  cluster.SetApex({0, 0, 0});
  cluster.SetSize(2, 2, 2);
  cluster.SetEndTime(1);
  ASSERT_TRUE(cluster.Initialize(2, 2, 2, 0, kKn, kCu,
                                 std::make_unique<mc3d::Geometry>(), 0, 0, 1));
  std::vector<mc3d::Particle> particles;
  particles.emplace_back(mc3d::Point(0, 0, 0), mc3d::Point(1, 2, 3));
  particles.emplace_back(mc3d::Point(1, 1, 1), mc3d::Point(1, 2, 3));
  mc3d::CellClusterTestAccess::DistributeParticles(cluster, particles);
  EXPECT_TRUE(particles.empty());
  const auto& cells = mc3d::CellClusterTestAccess::GetLookup(cluster);
  EXPECT_EQ(cells.front()->GetParticleCount(), 1U);
  EXPECT_EQ(cells.back()->GetParticleCount(), 1U);
}

TEST(CellClusterIntegrationTest, PeriodicFlowConservesCountMomentumAndEnergy) {
  for (const auto threads : {1U, 4U}) {
    SCOPED_TRACE(threads);

    mc3d::SimulationConfig cfg;
    cfg.Lx = 2;
    cfg.Ly = 3;
    cfg.Lz = 5;
    cfg.apex_x = 4;
    cfg.apex_y = -7;
    cfg.apex_z = 2;
    mc3d::CellCluster cluster(threads, 20260929u);
  mc3d::SimulationRunner runner(cluster);
    cluster.SetApex({4, -7, 2});
    cluster.SetSize(cfg.Lx, cfg.Ly, cfg.Lz);
    cluster.SetEndTime(2);
    runner.SetSnapshotInterval(3);
    ASSERT_TRUE(cluster.Initialize(
        2, 3, 5, 0, kKn, 0.4, std::make_unique<mc3d::Geometry>(), 0, 0, 1));
    const auto& cells = mc3d::CellClusterTestAccess::GetLookup(cluster);
    for (auto* cell : cells) {
      for (int i = 0; i < 24; ++i) {
        mc3d::Particle particle(
            cell->GetCenter(),
            {double(i % 5) - 1, double(i % 7) - 2, double(i % 3) - 0.5});
        ASSERT_TRUE(cell->TryAcceptParticle(particle));
      }
    }
    for (int face = 0; face < 6; ++face) {
      cluster.SetBoundaryCondition(
          mc3d::MakeBoundary(mc3d::MakeBoundaryDescriptor(
                                 static_cast<mc3d::BoundaryFace>(face), cfg),
                             mc3d::BoundaryType::Periodic, cfg));
    }
    auto totals = [&] {
      std::array<double, 5> result{};
      for (auto* cell : cells) {
        const auto moments = cell->ComputeMoments();
        const double n = moments.count;
        const auto momentum = moments.velocity * n;
        result[0] += n;
        result[1] += momentum.x;
        result[2] += momentum.y;
        result[3] += momentum.z;
        result[4] += moments.energy * n;
      }
      return result;
    };
    const auto initial = totals();
    ASSERT_EQ(initial[0], 720);
    for (auto* cell : cells) cell->SetReferenceParticleCount(24);
    bool finished = false;
    int steps = 0;
    while (!finished && steps < 20000) {
      SCOPED_TRACE(steps);
      const double previous_time =
          mc3d::CellClusterTestAccess::GetTime(cluster);
      finished = mc3d::CellClusterTestAccess::RunTimeStep(cluster);
      const double dt = mc3d::CellClusterTestAccess::GetDt(cluster);
      ASSERT_TRUE(std::isfinite(dt));
      ASSERT_GT(dt, 0);
      EXPECT_LE(dt, 2 - previous_time);
      const auto actual = totals();
      ASSERT_EQ(actual[0], initial[0]);
      for (int i = 1; i < 5; ++i) {
        EXPECT_NEAR(actual[i], initial[i], 1e-10 * initial[4]);
      }
      ++steps;
    }
    EXPECT_TRUE(finished);
    EXPECT_GT(steps, 10);
    EXPECT_DOUBLE_EQ(mc3d::CellClusterTestAccess::GetTime(cluster), 2);
  }
}

TEST(CellClusterIntegrationTest,
     ExactFaceHitsSurviveMovementAndPeriodicWrapping) {
  mc3d::SimulationConfig cfg;
  cfg.Lx = 2;
  cfg.Ly = 3;
  cfg.Lz = 5;
  cfg.apex_x = cfg.apex_y = cfg.apex_z = 0;
  mc3d::CellCluster cluster(1, 123);
  mc3d::SimulationRunner runner(cluster);
  cluster.SetApex({0, 0, 0});
  cluster.SetSize(2, 3, 5);
  cluster.SetEndTime(0.5);
  runner.SetSnapshotInterval(1);
  ASSERT_TRUE(cluster.Initialize(2, 3, 5, 0, kKn, 1,
                                 std::make_unique<mc3d::Geometry>(), 0, 0, 1));
  const auto& cells = mc3d::CellClusterTestAccess::GetLookup(cluster);
  for (auto* cell : {cells.front(), cells.back()}) {
    mc3d::Particle particle(cell->GetCenter(), {1, 1, 1});
    ASSERT_TRUE(cell->TryAcceptParticle(particle));
  }
  for (int face = 0; face < 6; ++face) {
    cluster.SetBoundaryCondition(
        mc3d::MakeBoundary(mc3d::MakeBoundaryDescriptor(
                               static_cast<mc3d::BoundaryFace>(face), cfg),
                           mc3d::BoundaryType::Periodic, cfg));
  }
  EXPECT_TRUE(mc3d::CellClusterTestAccess::RunTimeStep(cluster));
  EXPECT_DOUBLE_EQ(mc3d::CellClusterTestAccess::GetDt(cluster), 0.5);
  EXPECT_DOUBLE_EQ(mc3d::CellClusterTestAccess::GetTime(cluster), 0.5);
  // The last cell's particle reaches the domain corner and wraps to (0,0,0).
  ASSERT_EQ(cells.front()->GetParticleCount(), 1U);
  EXPECT_DOUBLE_EQ(cells.front()->GetParticleMassCenter().Mod(), 0);
  // The first cell's particle reaches the internal corner (1,1,1).
  auto* destination = cells[(1 * 3 + 1) * 5 + 1];
  ASSERT_EQ(destination->GetParticleCount(), 1U);
  EXPECT_DOUBLE_EQ(destination->GetParticleMassCenter().x, 1);
  EXPECT_DOUBLE_EQ(destination->GetParticleMassCenter().y, 1);
  EXPECT_DOUBLE_EQ(destination->GetParticleMassCenter().z, 1);
  std::size_t count = 0;
  mc3d::Point momentum{0, 0, 0};
  double energy = 0;
  for (auto* cell : cells) {
    count += cell->GetParticleCount();
    const auto moments = cell->ComputeMoments();
    momentum += moments.velocity * cell->GetParticleCount();
    energy += moments.energy * cell->GetParticleCount();
  }
  EXPECT_EQ(count, 2U);
  EXPECT_DOUBLE_EQ(momentum.x, 2);
  EXPECT_DOUBLE_EQ(momentum.y, 2);
  EXPECT_DOUBLE_EQ(momentum.z, 2);
  EXPECT_DOUBLE_EQ(energy, 3);
}

TEST(CellClusterIntegrationTest, BodyCollisionKeepsParticlesOutsideEveryStep) {
  auto body = std::make_unique<mc3d::Geometry>();
  body->CreateCube(-0.2, 0.4, 0.4, 0.4);
  const auto* body_ptr = body.get();
  mc3d::CellCluster cluster(2, 123);
  mc3d::SimulationRunner runner(cluster);
  cluster.SetApex({-5, -5, -5});
  cluster.SetSize(10, 10, 10);
  cluster.SetEndTime(1.6);
  runner.SetSnapshotInterval(10);
  ASSERT_TRUE(
      cluster.Initialize(2, 1, 1, 0, kKn, 0.2, std::move(body), 0, 0, 1));
  // Diffuse reflection has unbounded thermal speeds. Close the outer box so
  // the particle-count assertion does not fail on legitimate rare escapes.
  mc3d::SimulationConfig cfg;
  cfg.Lx=10; cfg.Ly=10; cfg.Lz=10;
  for (int face=0;face<6;++face)
    cluster.SetBoundaryCondition(mc3d::MakeBoundary(
        mc3d::MakeBoundaryDescriptor(static_cast<mc3d::BoundaryFace>(face),cfg),
        mc3d::BoundaryType::Periodic,cfg));
  const auto& cells = mc3d::CellClusterTestAccess::GetLookup(cluster);
  mc3d::Particle left({-0.5, 0, 0}, {1, 0, 0});
  mc3d::Particle right({0.5, 0, 0}, {-1, 0, 0});
  ASSERT_TRUE(cells.front()->TryAcceptParticle(left));
  ASSERT_TRUE(cells.back()->TryAcceptParticle(right));
  bool finished = false;
  for (int step = 0; step < 20 && !finished; ++step) {
    SCOPED_TRACE(step);
    finished = mc3d::CellClusterTestAccess::RunTimeStep(cluster);
    std::size_t count = 0;
    std::size_t inside = 0;
    for (const auto* cell : cells) {
      count += cell->GetParticleCount();
      inside += cell->CountInnerParticles(*body_ptr);
    }
    EXPECT_EQ(count, 2U);
    EXPECT_EQ(inside, 0U);
  }
  EXPECT_TRUE(finished);
}


TEST(CellClusterIntegrationTest, PropagatesCollisionLimitAfterWorkersFinish) {
  auto body = std::make_unique<mc3d::Geometry>();
  body->CreateCube(-1, 100, 1, 100);
  body->CreateCube(1e-4, 100, 1, 100);
  mc3d::CellCluster cluster(2, 123);
  mc3d::SimulationRunner runner(cluster);
  cluster.SetApex({-1, -50, -50});
  cluster.SetSize(2.0001, 100, 100);
  cluster.SetEndTime(1);
  runner.SetSnapshotInterval(10);
  ASSERT_TRUE(cluster.Initialize(1, 2, 1, 0, kKn, 1,
                                 std::make_unique<mc3d::Geometry>(), 0, 0, 1));
  mc3d::CellClusterTestAccess::FaultBoundary(cluster, std::move(body));
  const auto& cells = mc3d::CellClusterTestAccess::GetLookup(cluster);
  mc3d::Particle left({5e-5, -0.1, 0}, {1, 0, 0});
  mc3d::Particle right({5e-5, 0.1, 0}, {1, 0, 0});
  ASSERT_TRUE(cells.front()->TryAcceptParticle(left));
  ASSERT_TRUE(cells.back()->TryAcceptParticle(right));
  EXPECT_THROW(runner.Compute(), std::runtime_error);
  EXPECT_EQ(cells.front()->GetParticleCount(), 1U);
  EXPECT_EQ(cells.back()->GetParticleCount(), 1U);
  EXPECT_DOUBLE_EQ(mc3d::CellClusterTestAccess::GetTime(cluster), 0);
}

TEST(CellClusterIntegrationTest, HyperFreeInflowRepopulatesEmptyDomain) {
  mc3d::SimulationConfig cfg;
  cfg.Lx = cfg.Ly = cfg.Lz = 1;
  cfg.particles_per_cell = 600;
  cfg.temperature = 1.2;
  cfg.S = 0;
  // This duration admits 2.25 particles through one face. The old boundary
  // discarded the entire inflow because its integer part was less than three.
  const double duration = 2.25 / (cfg.particles_per_cell *
      std::sqrt(cfg.temperature / (2 * std::numbers::pi)));
  mc3d::CellCluster cluster(1, 101);
  mc3d::SimulationRunner runner(cluster);
  cluster.SetApex({-0.5, -0.5, -0.5});
  cluster.SetSize(1, 1, 1);
  cluster.SetEndTime(duration);
  runner.SetSnapshotInterval(1);
  ASSERT_TRUE(cluster.Initialize(1, 1, 1, 0, kKn, 0.2,
      std::make_unique<mc3d::Geometry>(), 0, 0, cfg.temperature));
  cluster.SetBoundaryCondition(mc3d::MakeBoundary(
      mc3d::MakeBoundaryDescriptor(mc3d::BoundaryFace::ZNeg, cfg),
      mc3d::BoundaryType::HyperFree, cfg));

  // Keep arrivals inside the other five faces: this test counts inflow,
  // not stochastic escape through transverse open faces.
  for (auto face : {mc3d::BoundaryFace::XNeg, mc3d::BoundaryFace::XPos,
                    mc3d::BoundaryFace::YNeg, mc3d::BoundaryFace::YPos,
                    mc3d::BoundaryFace::ZPos})
    cluster.SetBoundaryCondition(mc3d::MakeBoundary(
        mc3d::MakeBoundaryDescriptor(face, cfg), mc3d::BoundaryType::Mirror, cfg));
  runner.Compute();

  const auto& cells = mc3d::CellClusterTestAccess::GetLookup(cluster);
  ASSERT_EQ(cells.size(), 1U);
  EXPECT_EQ(cells.front()->GetParticleCount(), 2U);
  EXPECT_TRUE(std::isfinite(cells.front()->ComputeMoments().energy));
  EXPECT_DOUBLE_EQ(mc3d::CellClusterTestAccess::GetTime(cluster), duration);
}

TEST(CellClusterIntegrationTest, HyperFreeAllFacesPreserveUniformReservoir) {
  for (double speed_ratio : {0., 2., 5.}) {
    SCOPED_TRACE(speed_ratio);

    mc3d::SimulationConfig cfg;
    cfg.Lx = 2; cfg.Ly = 1; cfg.Lz = 0.5;
    cfg.particles_per_cell = 100;
    cfg.S = speed_ratio;
    cfg.temperature = 1;
    mc3d::CellCluster cluster(1, 813);
  mc3d::SimulationRunner runner(cluster);
    cluster.SetApex({-1,-0.5,-0.25});
    cluster.SetSize(2,1,0.5);
    cluster.SetEndTime(0.6);
    runner.SetSnapshotInterval(10);
    ASSERT_TRUE(cluster.Initialize(8,4,2,6400,kKn,0.3,
        std::make_unique<mc3d::Geometry>(),cfg.S,0,1));
    for (int face = 0; face < 6; ++face)
      cluster.SetBoundaryCondition(mc3d::MakeBoundary(
          mc3d::MakeBoundaryDescriptor(static_cast<mc3d::BoundaryFace>(face),cfg),
          mc3d::BoundaryType::HyperFree,cfg));
    runner.Compute();
    double count = 0, temperature = 0;
    mc3d::Point velocity(0,0,0);
    for (auto* cell : mc3d::CellClusterTestAccess::GetLookup(cluster)) {
      const auto moments = cell->ComputeMoments();
      const double n = moments.count;
      count += n;
      temperature += n * moments.temperature;
      velocity += moments.velocity * n;
    }
    EXPECT_NEAR(count,6400,320);
    EXPECT_NEAR(temperature / count,1,0.08);
    EXPECT_NEAR(velocity.x / count,speed_ratio * std::sqrt(2.),0.06);
    EXPECT_NEAR(velocity.y / count,0,0.06);
    EXPECT_NEAR(velocity.z / count,0,0.06);
  }
}

TEST(SimulationOutputTest, ReportsWriteFailure) {
  ScopedWorkingDirectory guard("mc3d_failed_output_test");
  mc3d::CellCluster cluster(mc3d::CellCluster::kDefaultThreadPoolSize, 123);
  mc3d::SimulationRunner runner(cluster);
  EXPECT_FALSE(runner.Writer().WriteFile("missing/snapshot.dat"));
  EXPECT_THROW(mc3d::SimulationRunner::RequireWrite(false), std::runtime_error);
}

TEST(SimulationOutputTest, FlushesUnscheduledResolutionAtGracefulStop) {
  std::string every_step;
  std::string sparse;
  for (const double interval : {0., 2.}) {
    ScopedWorkingDirectory guard("mc3d_interrupted_resolution");
    mc3d::CellCluster cluster(1, 123);
    mc3d::SimulationRunner runner(cluster);
    cluster.SetApex({0, 0, 0});
    cluster.SetSize(1, 1, 1);
    cluster.SetEndTime(1.);
    ASSERT_TRUE(cluster.Initialize(4, 1, 1, 120, kKn, kCu,
                                   std::make_unique<mc3d::Geometry>(), 0, 0, kTemperature));
    runner.SetResolutionDiagnostics(true);
    runner.SetSnapshotInterval(interval);
    const auto second_step = "resolution_cells_2.csv";
    runner.progress = [&](double, std::size_t step) {
      if (step != 2) return;
      EXPECT_EQ(std::filesystem::exists(second_step), interval == 0.);
      mc3d::stop_requested = 1;
    };
    runner.Compute();
    mc3d::stop_requested = 0;
    ASSERT_EQ(runner.Steps(), 2U);
    ASSERT_LT(runner.Time(), 1.);
    std::ifstream rows(second_step);
    ASSERT_TRUE(rows);
    std::ostringstream data;
    data << rows.rdbuf();
    ASSERT_FALSE(data.str().empty());
    (interval == 0. ? every_step : sparse) = data.str();
  }
  EXPECT_EQ(sparse, every_step);
}

TEST(BoundaryPhasesTest, LaterFacesProcessEarlierTransitArrivals) {
  class EmitBoundary : public mc3d::Boundary {
   public:
    bool bound = false;
    void BindCells(std::deque<mc3d::Cell>& cells) override { bound = cells.size() == 1; }
    mc3d::BoundaryInflow GenerateInflow(double) override {
      mc3d::BoundaryInflow result;
      result.transit.emplace_back(mc3d::Point(2,0.5,0.5), mc3d::Point(0,0,0));
      return result;
    }
  };
  class ReturnBoundary : public mc3d::Boundary {
   public:
    int ProcessOutgoing(std::vector<mc3d::Particle>& particles, double) override {
      for (auto& particle : particles) particle.position.x = 0.5;
      return 0;
    }
  };
  mc3d::CellCluster cluster(1, 7);
  cluster.SetApex({0,0,0});
  cluster.SetSize(1,1,1);
  cluster.SetEndTime(0.001);
  ASSERT_TRUE(cluster.Initialize(1,1,1,0,kKn,0.2,
      std::make_unique<mc3d::Geometry>(),0,0,1));
  auto emit = std::make_unique<EmitBoundary>();
  auto* bound = emit.get();
  cluster.SetBoundaryCondition(std::move(emit));
  EXPECT_TRUE(bound->bound);
  cluster.SetBoundaryCondition(std::make_unique<ReturnBoundary>());
  EXPECT_TRUE(cluster.TimeStep().finished);
  const auto& cells = mc3d::CellClusterTestAccess::GetLookup(cluster);
  EXPECT_EQ(cells.front()->GetParticleCount(), 1u);
  EXPECT_DOUBLE_EQ(cells.front()->GetParticleMassCenter().x, 0.5);
}

namespace {
void ExpectSameParticle(const mc3d::Particle& a, const mc3d::Particle& b) {
  EXPECT_EQ(a.position.x, b.position.x);
  EXPECT_EQ(a.position.y, b.position.y);
  EXPECT_EQ(a.position.z, b.position.z);
  EXPECT_EQ(a.velocity.x, b.velocity.x);
  EXPECT_EQ(a.velocity.y, b.velocity.y);
  EXPECT_EQ(a.velocity.z, b.velocity.z);
}
}

TEST(CellClusterDistributionTest, BatchesMatchSequentialRoutingAndPreserveChunkOrder) {
  using Access = mc3d::CellClusterTestAccess;
  for (unsigned workers : {1U, 4U, 8U}) {
    for (size_t count : {0U, 1U, 1023U, 1024U, 1025U, 4097U, 8193U}) {
      for (int pattern = 0; pattern < 4; ++pattern) {
        SCOPED_TRACE(workers);
        SCOPED_TRACE(count);
        SCOPED_TRACE(pattern);
        mc3d::CellCluster actual(workers, 123), reference(1, 123);
        for (auto* cluster : {&actual, &reference}) {
          cluster->SetApex({4,-7,2});
          cluster->SetSize(3,2,2);
          ASSERT_TRUE(cluster->Initialize(3,2,2,0,kKn,kCu,
              std::make_unique<mc3d::Geometry>(),0,0,1));
          for (auto* cell : Access::GetLookup(*cluster)) {
            mc3d::Particle existing(cell->GetCenter(), {-1,0,0});
            ASSERT_TRUE(cell->TryAcceptParticle(existing));
          }
        }
        std::vector<mc3d::Particle> source;
        for (size_t i = 0; i < count; ++i) {
          auto position = Access::GetLookup(actual)[(i * 7) % 12]->GetCenter();
          if (pattern == 1) position = {100,0,0}; // all rejected
          if (pattern == 2) position = {4.5,-6.5,2.5}; // contended destination
          if (pattern == 3) {
            const std::array<double,8> x{4,5,7,
                std::nextafter(4.,0.), std::nextafter(4.,5.),
                std::nextafter(5.,4.), std::nextafter(5.,6.), std::nextafter(7.,6.)};
            position = {x[i % x.size()],-7,2};
          }
          source.emplace_back(position,mc3d::Point(double(i),2,-3));
        }
        auto buffer = source;
        std::vector<mc3d::Particle> rejected;
        for (auto particle : source) {
          size_t index = 0;
          if (!Access::FindCellIndex(reference,particle.position,index) ||
              !Access::GetLookup(reference)[index]->TryAcceptParticle(particle))
            rejected.push_back(particle);
        }
        Access::DistributeParticles(actual,buffer);
        ASSERT_EQ(buffer.size(),rejected.size());
        for (size_t i = 0; i < buffer.size(); ++i) ExpectSameParticle(buffer[i],rejected[i]);
        const auto chunk_size = std::max<size_t>(1024,(count+workers-1)/workers);
        for (size_t cell = 0; cell < 12; ++cell) {
          const auto& got = Access::Particles(*Access::GetLookup(actual)[cell]);
          const auto& expected = Access::Particles(*Access::GetLookup(reference)[cell]);
          ASSERT_EQ(got.size(),expected.size());
          ASSERT_FALSE(got.empty());
          ExpectSameParticle(got.front(),expected.front());
          std::vector<long long> previous((count+chunk_size-1)/chunk_size,-1);
          for (size_t i = 1; i < got.size(); ++i) {
            const auto id = static_cast<size_t>(got[i].velocity.x);
            ASSERT_LT(id,source.size());
            EXPECT_GT(static_cast<long long>(id),previous[id/chunk_size]);
            previous[id/chunk_size] = id;
          }
          auto ordered = got;
          if (workers > 1) std::sort(ordered.begin()+1,ordered.end(),
              [](const auto& a,const auto& b){return a.velocity.x < b.velocity.x;});
          for (size_t i = 0; i < ordered.size(); ++i) ExpectSameParticle(ordered[i],expected[i]);
        }
      }
    }
  }
}

TEST(CellClusterDistributionTest, RoutesHighDestinationIndices) {
  using Access = mc3d::CellClusterTestAccess;
  mc3d::CellCluster cluster(4,123);
  cluster.SetApex({0,0,0});
  cluster.SetSize(300,1,1);
  ASSERT_TRUE(cluster.Initialize(300,1,1,0,kKn,kCu,
      std::make_unique<mc3d::Geometry>(),0,0,1));
  std::vector<mc3d::Particle> buffer;
  for (size_t i = 0; i < 6000; ++i)
    buffer.emplace_back(mc3d::Point((i*137)%300+.5,.5,.5),mc3d::Point(double(i),0,0));
  Access::DistributeParticles(cluster,buffer);
  EXPECT_TRUE(buffer.empty());
  std::vector<bool> seen(6000);
  for (size_t cell = 0; cell < 300; ++cell) {
    const auto& particles = Access::Particles(*Access::GetLookup(cluster)[cell]);
    ASSERT_EQ(particles.size(),20U);
    for (const auto& particle : particles) {
      const auto id = static_cast<size_t>(particle.velocity.x);
      ASSERT_LT(id,seen.size());
      EXPECT_FALSE(seen[id]);
      seen[id] = true;
      EXPECT_EQ((id*137)%300,cell);
      EXPECT_EQ(particle.position.x,cell+.5);
    }
  }
  EXPECT_TRUE(std::all_of(seen.begin(),seen.end(),[](bool value){return value;}));
}

TEST(CellClusterTimeStepTest, ParallelPreparationMatchesSequentialOracleExactly) {
  using Access = mc3d::CellClusterTestAccess;
  for (unsigned workers : {1U,4U,8U}) {
    for (unsigned count : {0U,1U,31U,32U,33U,65U,257U}) {
      SCOPED_TRACE(workers);
      SCOPED_TRACE(count);
      mc3d::CellCluster cluster(workers,123);
      if (count) {
        cluster.SetApex({0,0,0});
        cluster.SetSize(count,2,3);
        ASSERT_TRUE(cluster.Initialize(count,1,1,0,kKn,kCu,
            std::make_unique<mc3d::Geometry>(),0,0,1));
      }
      const auto& cells = Access::GetLookup(cluster);
      for (size_t i = 0; i < cells.size(); ++i) {
        // Include empty cells, unequal populations, and tied local minima.
        const auto particles = i == 3 ? 1000U : i % 7;
        for (size_t j = 0; j < particles; ++j) {
          mc3d::Particle particle(cells[i]->GetCenter(),
              {double(j%3)-1, double(j%5)-2, double(j%7)-3});
          ASSERT_TRUE(cells[i]->TryAcceptParticle(particle));
        }
        cells[i]->SetSize(1 + (i%3)*.25,2,3);
      }
      for (int round = 0; round < 3; ++round) {
        SCOPED_TRACE(round);
        if (round == 1) {
          for (auto* cell : cells) {
            mc3d::Particle extra(cell->GetCenter(),{7,-3,2});
            ASSERT_TRUE(cell->TryAcceptParticle(extra));
          }
        }
        const double cu = .37, t = .2;
        const double end = round == 2 ? t + 1e-6 : std::numeric_limits<double>::infinity();
        Access::ConfigureTime(cluster,cu,t,end);
        std::vector<double> local_dt;
        std::vector<mc3d::CellMoments> moments;
        std::vector<utils::Pcg32> engines;
        double expected = std::numeric_limits<double>::infinity();
        for (auto* cell : cells) {
          engines.push_back(Access::Engine(*cell));
          const auto local = cell->CalculateDt();
          local_dt.push_back(local);
          moments.push_back(cell->ComputeMoments());
          if (local < expected) expected = local;
          // Poison stored moments to ensure the cluster recomputes them.
          cell->SetVelocity({999,999,999});
          cell->SetTemperature(999);
          cell->SetDt(-1);
        }
        expected *= cu;
        if (round == 2) cluster.collision_courant = 0;
        double expected_collision_dt = std::numeric_limits<double>::infinity();
        for (auto* cell : cells) {
          const double rate = cell->CollisionFrequencyBound();
          if (rate > 0 && cluster.collision_courant > 0)
            expected_collision_dt = std::min(expected_collision_dt, cluster.collision_courant / rate);
        }
        expected = std::min(expected, expected_collision_dt);
        if (t + expected > end) expected = end - t;
        cluster.CalculateDt();
        EXPECT_EQ(cluster.collision_dt, expected_collision_dt);
        EXPECT_EQ(Access::GetDt(cluster),expected);
        for (size_t i = 0; i < cells.size(); ++i) {
          EXPECT_EQ(cells[i]->PeekDt(),local_dt[i]);
          const auto velocity = Access::StoredVelocity(*cells[i]);
          EXPECT_EQ(velocity.x,moments[i].velocity.x);
          EXPECT_EQ(velocity.y,moments[i].velocity.y);
          EXPECT_EQ(velocity.z,moments[i].velocity.z);
          EXPECT_EQ(Access::StoredTemperature(*cells[i]),moments[i].temperature);
          auto actual_engine = Access::Engine(*cells[i]);
          EXPECT_EQ(actual_engine(),engines[i]());
        }
        Access::SyncDt(cluster);
        EXPECT_EQ(Access::GetDt(cluster),expected);
        for (auto* cell : cells) EXPECT_EQ(cell->PeekDt(),expected);
      }
    }
  }
}

TEST(CellClusterTimeStepTest, SubmissionFailureDoesNotPublishGlobalDt) {
  using Access = mc3d::CellClusterTestAccess;
  mc3d::CellCluster cluster(4,123);
  cluster.SetApex({0,0,0});
  cluster.SetSize(65,1,1);
  ASSERT_TRUE(cluster.Initialize(65,1,1,0,kKn,kCu,
      std::make_unique<mc3d::Geometry>(),0,0,1));
  const double previous = Access::GetDt(cluster);
  Access::ConfigureTime(cluster,.1,0,1e-6);
  Access::StopPool(cluster);
  EXPECT_THROW(Access::SyncDt(cluster),std::runtime_error);
  EXPECT_EQ(Access::GetDt(cluster),previous);
}

namespace {
using GatherAccess = mc3d::CellClusterTestAccess;
void InitializeGatherFixture(mc3d::CellCluster& cluster, size_t count, int pattern) {
  if (count) {
    cluster.SetApex({0,0,0});
    cluster.SetSize(count,1,1);
    ASSERT_TRUE(cluster.Initialize(count,1,1,0,kKn,kCu,
        std::make_unique<mc3d::Geometry>(),0,0,1));
  }
  GatherAccess::Buffer(cluster).emplace_back(mc3d::Point(-99,0,0),mc3d::Point(-1,0,0));
  const auto& cells = GatherAccess::GetLookup(cluster);
  size_t id = 0;
  for (size_t i = 0; i < count; ++i) {
    if (pattern != 3) {
      auto& particles = GatherAccess::MutableParticles(*cells[i]);
      const size_t population = i == 3 ? 1000 : i % 11;
      for (size_t j = 0; j < population; ++j) {
        double x = i + .5;
        if (pattern == 1) x = i + 1.5;
        if (pattern == 2) {
          const std::array<double,7> positions{double(i),i+1.,
              std::nextafter(double(i),-1.),std::nextafter(double(i),i+1.),
              std::nextafter(i+1.,double(i)),std::nextafter(i+1.,i+2.),-1.};
          x = positions[j % positions.size()];
        }
        particles.emplace_back(mc3d::Point(x,.5,.5),mc3d::Point(double(id++),2,3));
      }
    }
    if (i % 3 == 0)
      cells[i]->GetBuffer().emplace_back(mc3d::Point(i+1.5,.5,.5),mc3d::Point(double(id++),4,5));
  }
}

void ReferenceGather(mc3d::CellCluster& cluster) {
  auto& buffer = GatherAccess::Buffer(cluster);
  for (auto* cell : GatherAccess::GetLookup(cluster)) {
    cell->Sort();
    cell->SortNeighbors();
    auto& outgoing = cell->GetBuffer();
    buffer.insert(buffer.end(),std::make_move_iterator(outgoing.begin()),
                  std::make_move_iterator(outgoing.end()));
    outgoing.clear();
  }
}

void CompareGatherState(mc3d::CellCluster& actual, mc3d::CellCluster& expected) {
  auto compare = [](const auto& a,const auto& b) {
    ASSERT_EQ(a.size(),b.size());
    for (size_t i = 0; i < a.size(); ++i) ExpectSameParticle(a[i],b[i]);
  };
  compare(GatherAccess::Buffer(actual),GatherAccess::Buffer(expected));
  const auto& a = GatherAccess::GetLookup(actual);
  const auto& b = GatherAccess::GetLookup(expected);
  ASSERT_EQ(a.size(),b.size());
  for (size_t i = 0; i < a.size(); ++i) {
    compare(GatherAccess::Particles(*a[i]),GatherAccess::Particles(*b[i]));
    EXPECT_TRUE(a[i]->GetBuffer().empty());
    EXPECT_TRUE(b[i]->GetBuffer().empty());
  }
}
}

TEST(CellClusterGatherTest, FusedMotionMatchesSeparateMotionAndPartition) {
  for (int count : {0, 1, 15, 16, 17, 33, 100}) {
    for (int pattern = 0; pattern < 5; ++pattern) {
      SCOPED_TRACE(count);
      SCOPED_TRACE(pattern);
      mc3d::Cell actual(123, 0), expected(123, 0);
      for (auto* cell : {&actual, &expected}) {
        cell->SetApex({0, 0, 0});
        cell->SetSize(1, 1, 1);
        cell->SetDt(0.5);
        cell->GetBuffer().emplace_back(-1, 0, 0, -1, 0, 0);
        for (int i = 0; i < count; ++i) {
          // Exact lower and upper faces, multi-cell jumps, and mixed exits.
          const double vx = pattern == 0 ? -1 : pattern == 1 ? 1 :
                            pattern == 2 ? -7 : i % 2;
          const double vz = pattern == 4 && i % 3 == 0 ? 5 : 0;
          GatherAccess::MutableParticles(*cell).emplace_back(
              0.5, 0.25, 0.5, vx, i / 128.0, vz);
        }
      }
      expected.MoveParticles();
      expected.Sort();
      GatherAccess::MoveAndSort(actual);
      auto compare = [](const auto& a, const auto& b) {
        ASSERT_EQ(a.size(), b.size());
        for (size_t i = 0; i < a.size(); ++i) ExpectSameParticle(a[i], b[i]);
      };
      compare(GatherAccess::Particles(actual), GatherAccess::Particles(expected));
      compare(actual.GetBuffer(), expected.GetBuffer());
    }
  }
}

TEST(CellClusterGatherTest, SortAppendsSmallAndLargeExitGroupsInPartitionOrder) {
  for (int exits : {0, 1, 15, 16, 17, 100}) {
    SCOPED_TRACE(exits);
    mc3d::Cell cell(123, 0);
    cell.SetApex({0, 0, 0});
    cell.SetSize(1, 1, 1);
    auto& particles = GatherAccess::MutableParticles(cell);
    for (int i = 0; i < 2 * exits + 1; ++i)
      particles.emplace_back(i % 2 ? 1.0 : 0.5, 0.5, 0.5, i, 0, 0);
    cell.GetBuffer().emplace_back(-1, 0, 0, -1, 0, 0);

    auto expected = particles;
    const auto first = std::partition(expected.begin(), expected.end(),
        [](const auto& p) { return p.position.x < 1; });
    auto outgoing = cell.GetBuffer();
    outgoing.insert(outgoing.end(), first, expected.end());
    expected.erase(first, expected.end());

    cell.Sort();
    ASSERT_EQ(particles.size(), expected.size());
    ASSERT_EQ(cell.GetBuffer().size(), outgoing.size());
    for (size_t i = 0; i < expected.size(); ++i) ExpectSameParticle(particles[i], expected[i]);
    for (size_t i = 0; i < outgoing.size(); ++i) ExpectSameParticle(cell.GetBuffer()[i], outgoing[i]);
  }
}

TEST(CellClusterGatherTest, MatchesOriginalOrderAcrossWorkersAndChunkBoundaries) {
  for (unsigned workers : {1U,4U,8U})
    for (size_t count : {0U,1U,31U,32U,33U,65U,257U})
      for (int pattern = 0; pattern < 4; ++pattern) {
        SCOPED_TRACE(workers);
        SCOPED_TRACE(count);
        SCOPED_TRACE(pattern);
        mc3d::CellCluster actual(workers,123), expected(1,123);
        InitializeGatherFixture(actual,count,pattern);
        InitializeGatherFixture(expected,count,pattern);
        for (int round = 0; round < 2; ++round) {
          GatherAccess::Gather(actual);
          ReferenceGather(expected);
          CompareGatherState(actual,expected);
        }
      }
}

TEST(CellClusterGatherTest, NeighborLinksPreserveOriginalTraversal) {
  for (int topology = 0; topology < 4; ++topology) {
    SCOPED_TRACE(topology);
    mc3d::CellCluster actual(4,123), expected(1,123);
    for (auto* cluster : {&actual,&expected}) {
      InitializeGatherFixture(*cluster,65,2);
      const auto& cells = GatherAccess::GetLookup(*cluster);
      if (topology != 1) cells[0]->AddNeighbor(*cells[1]);
      if (topology == 1 || topology == 3) cells[1]->AddNeighbor(*cells[0]);
      if (topology == 2) cells[1]->AddNeighbor(*cells[2]);
      GatherAccess::MutableParticles(*cells[1]).emplace_back(
          mc3d::Point(.5,.5,.5),mc3d::Point(99999,0,0));
    }
    for (int round = 0; round < 2; ++round) {
      GatherAccess::Gather(actual);
      ReferenceGather(expected);
      CompareGatherState(actual,expected);
    }
  }
}

TEST(CellClusterGatherTest, DetectsNeighborAddedAfterPreviousCollection) {
  mc3d::CellCluster actual(4,123), expected(1,123);
  InitializeGatherFixture(actual,65,2);
  InitializeGatherFixture(expected,65,2);
  GatherAccess::Gather(actual);
  ReferenceGather(expected);
  for (auto* cluster : {&actual,&expected}) {
    const auto& cells = GatherAccess::GetLookup(*cluster);
    cells[0]->AddNeighbor(*cells[1]);
    cells[0]->GetBuffer().emplace_back(mc3d::Point(1.5,.5,.5),mc3d::Point(99,2,3));
  }
  GatherAccess::StopPool(actual); // The neighbor path must not submit tasks.
  EXPECT_NO_THROW(GatherAccess::Gather(actual));
  ReferenceGather(expected);
  CompareGatherState(actual,expected);
}

TEST(CellClusterGatherTest, SubmissionFailurePreservesGlobalBuffer) {
  mc3d::CellCluster cluster(4,123);
  InitializeGatherFixture(cluster,65,2);
  const auto before = GatherAccess::Buffer(cluster);
  GatherAccess::StopPool(cluster);
  EXPECT_THROW(GatherAccess::Gather(cluster),std::runtime_error);
  const auto& after = GatherAccess::Buffer(cluster);
  ASSERT_EQ(after.size(),before.size());
  for (size_t i = 0; i < before.size(); ++i) ExpectSameParticle(after[i],before[i]);
}


static_assert(!std::is_copy_constructible_v<mc3d::Cell>);
static_assert(!std::is_move_constructible_v<mc3d::Cell>);
static_assert(!std::is_copy_assignable_v<mc3d::Cell>);
static_assert(!std::is_move_assignable_v<mc3d::Cell>);

TEST(CellStorageTest, OwnedStreamsMatchRegistryAndStayIndependent) {
  using Access = mc3d::CellClusterTestAccess;
  utils::RandomStreams reference(123);
  mc3d::Cell first(123, 0), other(123, 7);
  for (int i = 0; i < 100; ++i) {
    EXPECT_EQ(Access::Random(first).Engine()(), reference.At(0)->Engine()());
    EXPECT_EQ(Access::Random(other).Engine()(), reference.At(7)->Engine()());
  }
  EXPECT_THROW((mc3d::Cell(123, utils::Pcg32::kMaxStreamId + 1)), std::invalid_argument);
}

TEST(CellStorageTest, SharedStreamRetainsIdentityAndLifetime) {
  using Access = mc3d::CellClusterTestAccess;
  auto shared = std::make_shared<utils::RandomStream>(123);
  std::weak_ptr<utils::RandomStream> weak = shared;
  utils::RandomStream expected(123);
  {
    mc3d::Cell first(shared), second(shared);
    EXPECT_EQ(&Access::Random(first), shared.get());
    EXPECT_EQ(&Access::Random(second), shared.get());
    EXPECT_EQ(Access::Random(first).Engine()(), expected.Engine()());
    EXPECT_EQ(shared->Engine()(), expected.Engine()());
    shared.reset();
    EXPECT_FALSE(weak.expired());
    EXPECT_EQ(Access::Random(second).Engine()(), expected.Engine()());
  }
  EXPECT_TRUE(weak.expired());
}

TEST(CellStorageTest, LazyStreamsAndDequeAddressesRemainStable) {
  using Access = mc3d::CellClusterTestAccess;
  mc3d::Cell empty(nullptr);
  EXPECT_TRUE(Access::Lazy(empty));
  auto* random = &Access::Random(empty);
  EXPECT_FALSE(Access::Lazy(empty));
  EXPECT_EQ(random, &Access::Random(empty));
  std::deque<mc3d::Cell> cells;
  cells.emplace_back();
  EXPECT_TRUE(Access::Lazy(cells.front()));
  auto* first = &cells.front();
  for (int i = 0; i < 1024; ++i) cells.emplace_back(123, i);
  EXPECT_EQ(first, &cells.front());
}

TEST(CellStorageTest, ConcurrentAcceptanceHasNoLossOrDuplicates) {
  mc3d::Cell cell(123, 0);
  cell.SetApex({0, 0, 0});
  cell.SetSize(1, 1, 1);
  std::vector<std::thread> workers;
  std::atomic<int> accepted{0};
  for (int worker = 0; worker < 4; ++worker) workers.emplace_back([&, worker] {
    for (int i = 0; i < 500; ++i) {
      mc3d::Particle particle({.5, .5, .5}, {double(worker * 500 + i), 0, 0});
      if (cell.TryAcceptParticle(particle)) ++accepted;
    }
  });
  for (auto& worker : workers) worker.join();
  EXPECT_EQ(accepted, 2000);
  std::vector<int> ids;
  for (const auto& p : mc3d::CellClusterTestAccess::Particles(cell)) ids.push_back(int(p.velocity.x));
  std::sort(ids.begin(), ids.end());
  ASSERT_EQ(ids.size(), 2000);
  for (int i = 0; i < 2000; ++i) EXPECT_EQ(ids[i], i);
}

TEST(CellClusterIntegrationTest, SurfaceHeatingAndLoadsReachSnapshots) {
  ScopedWorkingDirectory guard("mc3d_surface_loads_test");
  auto geometry = std::make_unique<mc3d::Geometry>();
  geometry->CreateCube(-0.25, 0.5, 0.5, 0.5);
  auto* body = geometry.get();
  mc3d::CellCluster cluster(2, 123);
  mc3d::SimulationRunner runner(cluster);
  cluster.SetApex({-0.5,-0.5,-0.5});
  cluster.SetSize(1,1,1);
  cluster.SetEndTime(0.03);
  ASSERT_TRUE(cluster.Initialize(4,4,4,512,0.05,0.2,std::move(geometry),2,0,1,1,10));
  runner.SetForceReference(0.25, 2*std::sqrt(2.), 0.2);
  ASSERT_TRUE(runner.Writer().WriteFile("initial.dat"));
  EXPECT_TRUE(std::filesystem::exists("initial.dat.surface.csv"));
  mc3d::Point integrated_force(0,0,0);
  mc3d::StepResult result{};
  for (int n = 0; n < 100; ++n) {
    result = runner.Step();
    integrated_force += result.body_force * result.dt;
    mc3d::Point total_impulse(0,0,0);
    for (std::size_t i = 0; i < body->PolygonCount(); ++i) {
      const auto& p = body->GetPolygon(i);
      total_impulse += p.force / 512;
      EXPECT_NEAR(p.heat_capacity * (p.wall_temperature-1), p.absorbed_heat, 1e-12);
      EXPECT_DOUBLE_EQ(p.pending_heat, 0);
    }
    EXPECT_NEAR((integrated_force-total_impulse).Mod(), 0, 1e-12);
    EXPECT_NEAR((result.mean_body_force*result.time-total_impulse).Mod(), 0, 1e-12);
    if (result.finished) break;
  }
  EXPECT_TRUE(result.finished);
  EXPECT_GT(integrated_force.Mod(), 0);
  ASSERT_TRUE(runner.Writer().WriteFile("final.dat"));
  EXPECT_TRUE(std::filesystem::exists("final.dat.surface.csv"));
  std::ifstream file("body_loads.csv");
  std::string header, row, last;
  std::getline(file, header);
  EXPECT_NE(header.find("Cx;Cy;Cz;Cd;Cl"), std::string::npos);
  while (std::getline(file, row)) last = row;
  std::replace(last.begin(), last.end(), ';', ' ');
  std::istringstream values(last);
  std::vector<double> columns;
  for (double value; values >> value;) columns.push_back(value);
  ASSERT_EQ(columns.size(), 21u);
  EXPECT_NEAR(columns[8], 0.25, 1e-12);
  EXPECT_NEAR(columns[9], 4, 1e-12);
  EXPECT_NEAR(columns[11], result.body_force.x, 1e-12);
  EXPECT_NEAR(columns[12], result.body_force.y, 1e-12);
  EXPECT_NEAR(columns[14], columns[11]*std::cos(0.2)+columns[12]*std::sin(0.2), 1e-12);
  EXPECT_NEAR(columns[15], -columns[11]*std::sin(0.2)+columns[12]*std::cos(0.2), 1e-12);
  EXPECT_NEAR(columns[16], result.mean_body_force.x, 1e-12);
}


TEST(BodyParticleCheckTest, MatchesSerialOracleWithoutChangingParticlesOrRandom) {
  using A = mc3d::CellClusterTestAccess;
  for (auto threads : {1, 4, 12}) for (auto size : {0, 1, 32, 33, 100, 400}) {
    for (int shape = 0; shape < 3; ++shape) {
      mc3d::CellCluster c(threads, 123);
      auto body = std::make_unique<mc3d::Geometry>();
      if (shape == 1) body->CreateCube(-.5, 1, 1, 1);
      if (shape == 2) body->CreateWedge();
      A::BodyCells(c, std::move(body), size);
      std::vector<std::vector<mc3d::Particle>> particles;
      std::vector<utils::Pcg32> engines;
      for (auto* cell : A::GetLookup(c)) {
        particles.push_back(A::Particles(*cell));
        engines.push_back(A::Engine(*cell));
      }
      EXPECT_EQ(A::CountBody(c), A::BodyOracle(c));
      EXPECT_EQ(A::CountBody(c), A::BodyOracle(c));
      for (std::size_t i = 0; i < particles.size(); ++i) {
        auto engine = A::Engine(*A::GetLookup(c)[i]);
        EXPECT_EQ(engine(), engines[i]());
        const auto& actual = A::Particles(*A::GetLookup(c)[i]);
        ASSERT_EQ(actual.size(), particles[i].size());
        for (std::size_t j = 0; j < actual.size(); ++j) {
          for (auto pair : {std::pair{actual[j].position, particles[i][j].position},
                            std::pair{actual[j].velocity, particles[i][j].velocity}}) {
            EXPECT_EQ(pair.first.x, pair.second.x);
            EXPECT_EQ(pair.first.y, pair.second.y);
            EXPECT_EQ(pair.first.z, pair.second.z);
          }
        }
      }
    }
  }
  mc3d::CellCluster no_body(4, 123);
  A::BodyCells(no_body, nullptr, 100);
  EXPECT_EQ(A::CountBody(no_body), 0);
  EXPECT_FALSE(A::Cached(no_body));
}

TEST(BodyParticleCheckTest, CacheTracksBoundsAndReadsCurrentParticles) {
  using A = mc3d::CellClusterTestAccess;
  mc3d::CellCluster c(4, 123);
  auto body = std::make_unique<mc3d::Geometry>();
  body->CreateCube(-.5, 1, 1, 1);
  A::BodyCells(c, std::move(body), 100);
  ASSERT_EQ(A::CountBody(c), 100);
  A::MutableParticles(*A::GetLookup(c)[0]).clear();
  EXPECT_EQ(A::CountBody(c), 99);
  auto same_bounds = std::make_unique<mc3d::Geometry>();
  same_bounds->CreateCube(-.5, 1, 1, 1);
  A::BodyCells(c, std::move(same_bounds), 1);
  EXPECT_EQ(A::CountBody(c), 100);
  EXPECT_EQ(A::Candidates(c), 101);
  A::Body(c)->Move({10, 0, 0});
  EXPECT_EQ(A::CountBody(c), 0);
  EXPECT_EQ(A::Candidates(c), 0);
  A::Body(c)->Move({-10, 0, 0});
  EXPECT_EQ(A::CountBody(c), A::BodyOracle(c));
  c.SetSize(1, 1, 1);
  EXPECT_FALSE(A::Cached(c));
  A::CountBody(c);
  c.SetApex({0, 0, 0});
  EXPECT_FALSE(A::Cached(c));
  A::CountBody(c);
  auto empty = std::make_unique<mc3d::Geometry>();
  A::ClearCells(c);
  c.Initialize(1, 1, 1, 0, .04, .5, std::move(empty), 0, 0, 1);
  EXPECT_FALSE(A::Cached(c));
  EXPECT_EQ(A::CountBody(c), 0);
}

TEST(BodyParticleCheckTest, StoppedPoolFailsWithoutPublishingPartialCount) {
  using A = mc3d::CellClusterTestAccess;
  mc3d::CellCluster c(4, 123);
  auto body = std::make_unique<mc3d::Geometry>();
  body->CreateCube(-.5, 1, 1, 1);
  A::BodyCells(c, std::move(body), 100);
  A::StopPool(c);
  EXPECT_THROW(A::CountBody(c), std::runtime_error);
}

namespace {
class CheckConcaveGeometry : public mc3d::Geometry {
 public:
  void Triangle(mc3d::Point a, mc3d::Point b, mc3d::Point c, mc3d::Point normal) {
    InvalidateQueries();
    poligons.push_back(std::make_unique<mc3d::Polygon>(a, b, c, normal));
  }
};
std::unique_ptr<CheckConcaveGeometry> MakeCheckConcavePrism() {
  auto geometry = std::make_unique<CheckConcaveGeometry>();
  // Extrude the L-shaped polygon (0,0)-(2,0)-(2,1)-(1,1)-(1,2)-(0,2).
  const std::array<mc3d::Point, 6> outline{
      {{0, 0, 0}, {2, 0, 0}, {2, 1, 0}, {1, 1, 0}, {1, 2, 0}, {0, 2, 0}}};
  for (std::size_t i = 0; i < outline.size(); ++i) {
    auto a = outline[i];
    auto b = outline[(i + 1) % outline.size()];
    auto top_a = a + mc3d::Point(0, 0, 1);
    auto top_b = b + mc3d::Point(0, 0, 1);
    mc3d::Point normal(b.y - a.y, a.x - b.x, 0);
    geometry->Triangle(a, b, top_b, normal);
    geometry->Triangle(a, top_b, top_a, normal);
  }
  const std::array<std::array<mc3d::Point, 4>, 3> squares{
      {{{{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0}}},
       {{{1, 0, 0}, {2, 0, 0}, {2, 1, 0}, {1, 1, 0}}},
       {{{0, 1, 0}, {1, 1, 0}, {1, 2, 0}, {0, 2, 0}}}}};
  for (const auto& square : squares) {
    geometry->Triangle(square[0], square[2], square[1], {0, 0, -1});
    geometry->Triangle(square[0], square[3], square[2], {0, 0, -1});
    const auto rise = mc3d::Point(0, 0, 1);
    geometry->Triangle(square[0] + rise, square[1] + rise, square[2] + rise,
                       {0, 0, 1});
    geometry->Triangle(square[0] + rise, square[2] + rise, square[3] + rise,
                       {0, 0, 1});
  }
  return geometry;
}
}
TEST(BodyParticleCheckTest, CountsConcaveInteriorAndNotchExactly) {
  using A = mc3d::CellClusterTestAccess;
  for (auto workers : {1, 4, 12}) {
    mc3d::CellCluster c(workers, 123);
    A::BodyCells(c, MakeCheckConcavePrism(), 100);
    for (auto* cell : A::GetLookup(c)) {
      auto& p = A::MutableParticles(*cell);
      p.clear();
      p.emplace_back(mc3d::Point(.5, .5, .5), mc3d::Point(0, 0, 0));
      p.emplace_back(mc3d::Point(1.5, 1.5, .5), mc3d::Point(0, 0, 0));
      p.emplace_back(mc3d::Point(0, .5, .5), mc3d::Point(0, 0, 0));
    }
    const auto expected = A::BodyOracle(c);
    ASSERT_GT(expected, 0);
    EXPECT_EQ(A::CountBody(c), expected);
  }
}


TEST(DirectDistributionTest, SegmentedInputMatchesSerialRoutingAndBoundaryOrder) {
  using A = mc3d::CellClusterTestAccess;
  for (auto workers : {1,4,12}) for (auto outside_percent : {0,1,100}) {
    mc3d::CellCluster actual(workers,123), expected(1,123);
    for (auto* c : {&actual,&expected}) {
      c->SetApex({0,0,0}); c->SetSize(5,1,1);
      ASSERT_TRUE(c->Initialize(5,1,1,0,kKn,kCu,std::make_unique<mc3d::Geometry>(),0,0,1));
      std::size_t id=0;
      // A pre-existing prefix plus uneven spans and a long same-destination batch.
      const std::array<std::size_t,6> sizes{3,1,1023,1024,1025,4097};
      for (std::size_t span=0;span<sizes.size();++span) {
        auto& buffer=span ? A::GetLookup(*c)[span-1]->GetBuffer() : A::Buffer(*c);
        for (std::size_t i=0;i<sizes[span];++i,++id) {
          const bool outside=id%100<static_cast<std::size_t>(outside_percent);
          buffer.emplace_back(mc3d::Point(outside ? -1. : 4.5,.5,.5),mc3d::Point(double(id),2,3));
        }
      }
    }
    for (int repeat=0;repeat<2;++repeat) {
      A::DirectTransport(actual);
      ReferenceGather(expected);
      A::ReferenceRoute(expected);
      const auto& left=A::Buffer(actual); const auto& right=A::Buffer(expected);
      ASSERT_EQ(left.size(),right.size());
      for (std::size_t i=0;i<left.size();++i) ExpectSameParticle(left[i],right[i]);
      for (std::size_t i=0;i<A::GetLookup(actual).size();++i) {
        auto a=A::Particles(*A::GetLookup(actual)[i]);
        auto b=A::Particles(*A::GetLookup(expected)[i]);
        if (workers>1) {
          auto less=[](const auto& x,const auto& y){return x.velocity.x<y.velocity.x;};
          std::sort(a.begin(),a.end(),less); std::sort(b.begin(),b.end(),less);
        }
        ASSERT_EQ(a.size(),b.size());
        for (std::size_t j=0;j<a.size();++j) ExpectSameParticle(a[j],b[j]);
        EXPECT_TRUE(A::GetLookup(actual)[i]->GetBuffer().empty());
      }
    }
  }
}

TEST(DirectDistributionTest, InternalTrafficDoesNotAllocateGlobalParticleStorage) {
  using A=mc3d::CellClusterTestAccess;
  mc3d::CellCluster c(4,123);
  c.SetApex({0,0,0}); c.SetSize(2,1,1);
  ASSERT_TRUE(c.Initialize(2,1,1,0,kKn,kCu,std::make_unique<mc3d::Geometry>(),0,0,1));
  for (int i=0;i<10000;++i)
    A::GetLookup(c)[0]->GetBuffer().emplace_back(mc3d::Point(1.5,.5,.5),mc3d::Point(i,0,0));
  A::DirectTransport(c);
  EXPECT_EQ(A::Buffer(c).capacity(),0);
  EXPECT_EQ(A::GetLookup(c)[1]->GetParticleCount(),10000);
}

TEST(DirectDistributionTest, SubmissionFailureRetainsSourceBuffers) {
  using A=mc3d::CellClusterTestAccess;
  mc3d::CellCluster c(4,123);
  c.SetApex({0,0,0}); c.SetSize(1,1,1);
  ASSERT_TRUE(c.Initialize(1,1,1,0,kKn,kCu,std::make_unique<mc3d::Geometry>(),0,0,1));
  auto& local=A::GetLookup(c)[0]->GetBuffer();
  local.assign(4097,mc3d::Particle({.5,.5,.5},{1,2,3}));
  A::StopPool(c);
  EXPECT_THROW(A::RouteGathered(c),std::runtime_error);
  EXPECT_EQ(local.size(),4097);
  EXPECT_TRUE(A::Buffer(c).empty());
}

TEST(CellClusterTimeStepTest, DenseGasReachesEndWithIndependentCollisionLimit) {
  using Access = mc3d::CellClusterTestAccess;
  mc3d::CellCluster cluster(1, 123);
  cluster.SetApex({0, 0, 0});
  cluster.SetSize(1, 1, 1);
  cluster.SetEndTime(.05);
  ASSERT_TRUE(cluster.Initialize(1, 1, 1, 0, .1, .8,
                                 std::make_unique<mc3d::Geometry>(), 0, 0, 1));
  auto* cell = Access::GetLookup(cluster).front();
  cell->SetReferenceParticleCount(1);
  for (int i = 0; i < 24; ++i) {
    mc3d::Particle particle({.5, .5, .5}, {i % 2 ? 1. : -1., 0, 0});
    ASSERT_TRUE(cell->TryAcceptParticle(particle));
  }
  const double expected_rate = 23 * std::sqrt(48. / 23) / (std::sqrt(2.) * .1);
  cluster.CalculateDt();
  EXPECT_NEAR(Access::GetDt(cluster), .1 / expected_rate, 1e-14);
  bool finished = false;
  int steps = 0;
  while (!finished && steps++ < 20000) {
    finished = Access::RunTimeStep(cluster);
    EXPECT_EQ(cell->GetParticleCount(), 24);
    const auto moments = cell->ComputeMoments();
    EXPECT_NEAR(moments.energy, .5, 1e-12);
    EXPECT_NEAR(moments.velocity.Mod(), 0, 1e-12);
  }
  EXPECT_TRUE(finished);
  EXPECT_DOUBLE_EQ(Access::GetTime(cluster), .05);
}
