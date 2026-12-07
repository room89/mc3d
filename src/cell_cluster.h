#pragma once
#include "collision_parameters.h"
#include "config.h"

#include <cell.h>
#include <exit_code.h>
#include <free_boundary.h>
#include <geometry.h>
#include <giper_free_boundary.h>
#include <inner_cell.h>
#include <mirror_boundary.h>
#include <pereodic_boundary.h>
#include <point.h>

#include <array>
#include <cstdlib>
#include <ctime>
#include <fstream>
#include <limits>
#include <memory>
#include <optional>
#include <utils/threadpool.hpp>
#include <vector>
#include <utility>

namespace mc3d {

class CellClusterTestAccess;
struct StepResult {
  double time;
  double dt;
  bool finished;
  std::size_t inner_particles;
  Point body_force{0, 0, 0};
  Point mean_body_force{0, 0, 0};
};

class StatisticalDiagnostics;
class CellCluster {
  friend class StatisticalDiagnostics;

 public:
  ConservedQuantity step_incoming, step_outgoing;
  // Open faces in x-, x+, y-, y+, z-, z+ order, then multi-face exits.
  std::array<std::size_t, 7> step_outgoing_counts{};
  Point step_body_impulse{0, 0, 0}, step_mirror_impulse{0, 0, 0};
  double step_body_heat = 0, step_mirror_heat = 0;
  CollisionParameters collision_parameters;
  double collision_courant = 0.1;
  double transport_dt = std::numeric_limits<double>::infinity();
  double collision_dt = std::numeric_limits<double>::infinity();
  inline static constexpr std::size_t kDefaultThreadPoolSize = 4;
  friend class CellClusterTestAccess;
  friend class SnapshotWriter;
  friend class SimulationRunner;
  void CalculateDt();  // вычисление шага по времени для данного кластера
  void SetDtInCells(
      double dt);  // установка шага по времени во все ячейки
  std::function<void()> before_step;
  StepResult TimeStep();
  explicit CellCluster(std::size_t thread_pool_size =
                           kDefaultThreadPoolSize, uint32_t seed = std::random_device{}());  // конструктор по умолчанию
  ~CellCluster();                                    // деструктор
  void SetApex(Point apex);  // задание опорной точки кластера
  void SetSize(double Lx, double Ly, double Lz);  // задание размеров кластера
  void SetEndTime(double t_end);  // задание времени окончания рассчета
  void SetDataSaveDtime(double data_dt);
  // инициализация кластера(параметры:	ncx, ncy, ncz	- количество ячеек по
  // координатам, np - уровень статистик, Kn - Кнудсен
  bool Initialize(unsigned int ncx, unsigned int ncy, unsigned int ncz,
                  double density, double Kn, double Cu,
                  std::unique_ptr<Geometry>&& body_, double S, double alpha,
                  double T, double wall_temperature = 1.0,
                  std::optional<double> wall_heat_capacity = std::nullopt);
  void SetBoundaryCondition(
      std::vector<std::unique_ptr<Boundary>>&& boundaries);
  void SetBoundaryCondition(std::unique_ptr<Boundary> boundary);
  void ApplyInitialStep(const SimulationConfig& config);
  void FragmentCells();
  void TestCells();
  void CleanInnerParticles();

 private:
  StepResult AdvanceTimeStep(bool reuse_speed_bound, bool report_equilibrium);
  void CalculateTimeLimits(bool report_equilibrium);
  void CalculateCellTimeSteps(bool report_equilibrium);
  struct OutgoingSource {
    std::vector<Particle>* particles;
    std::size_t end;
  };
  using OutgoingSources = std::vector<OutgoingSource>;
  bool HasNeighbors() const;
  OutgoingSources GatherParticles(bool already_sorted = false);
  // Returned storage statistics are consumed only by the standalone memory probe.
  struct RoutingStorage { std::size_t size = 0, capacity = 0; };
  RoutingStorage DistributeSources(const OutgoingSources& sources, std::vector<Particle>& output);
  uint32_t random_seed_;
  int numproc;  // количество процессов(не путать с нитями), специально для MPI
  int proc_id;  // номер процесса
  unsigned int i_j_k;  // переменная используется при инициализации кластера|
                       //  todo: удалить
  unsigned int np;     // уровень статистики
  unsigned int ncx, ncy, ncz;  // начальное количество ячеек по x, y, z
  unsigned int N;  // начальное количество частиц в кластере(в ячейках кластера)
  unsigned int step;
  double Lx, Ly, Lz;  // начальные размеры кластера
  Point apex;         // координаты опорной точки кластера.
  double Kn;          // Кнудсен
  double Cu;          // число Куранта
  double t;           // время с начала расчёта(физическое)
  // No end-time limit until SetEndTime is called (including during Initialize).
  double t_end = std::numeric_limits<double>::infinity();
  double dt;          // шаг по времени(должен быть равен во всех кластерах)
  double begin_time;  // время начала расчета(для вычисления времени работы)
  double begin_iter_time;  // время начала выполнения шага по времени
  deque<double> times;     // дэк с временами выполнения шага по времени
  deque<double>
      send_times;  // дэк с временами синхронизации данных между кластерами
  deque<double> bound_times;  // дэк с временами выполнения граничных условий
  deque<double> sort_times;   // дэк с временами сортировки частиц по ячейкам
  deque<double>
      calc_times;     // дэк с временами расчета соударений между частицами
  deque<Cell> cells;  // двусвязный список ячеек кластера.
  deque<Cell>::iterator cell_iter;       // итератор для обхода ячеек
  std::vector<Particle> partile_buffer;  // буфер кластера
  inline void BoundaryCondition();       // выполнение граничных условий
  std::vector<std::unique_ptr<Boundary>>
      boundary_cond_outer;  // внешние граничные условия
  inline bool
  SendData();  // посылка данных на все класстеры за исключением кластера из
               // которого посылают. не используется, возможно стоит удалить
  inline bool RecvData();  // прием данных с класстеров. не используеться,
                           // возможно стоит удалить
  inline void SyncData();  // синхронизация данных между кластерами. замена для
                           // методов:  send_data(), recv_data()
  void SyncDt(bool report_equilibrium = true);    // синхронизация шага по времени. тоже самое что и
                         // методы: send_dt() и recv_dt(), только в одном методе
  ofstream log;  // переменная для вывода логов, пока не реализовано
  void DistributeParticles(std::vector<Particle>& buffer);
  bool FindCellIndex(const Point& position, size_t& cell_index) const;
  std::unique_ptr<Geometry> body_;
  std::vector<Cell*> body_check_cells_;
  std::optional<std::pair<Point, Point>> body_check_bounds_;
  std::size_t body_check_cell_count_ = 0;
  void InvalidateBodyCheck();
  std::size_t CountBodyParticles();
  double data_dt;
  double data_t;
  double density;
  Point body_impulse_{0, 0, 0};
  double volume;

  utils::ThreadPool thread_pool_;
  std::vector<Cell*> cell_lookup_;
  double cell_dx_ = 0.0;
  double cell_dy_ = 0.0;
  double cell_dz_ = 0.0;
};
};  // namespace mc3d
