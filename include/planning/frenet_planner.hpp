#pragma once

#include <algorithm>
#include <vector>

#include "planning/spline.hpp"

namespace planning {

struct FrenetState {
  double s = 0, s_d = 0, s_dd = 0;  // longitudinal position, speed, acceleration
  double d = 0, d_d = 0, d_dd = 0;  // lateral offset and its time derivatives
};

/// Circular obstacle. Its future comes either from a predicted trajectory sampled every `pred_dt`
/// seconds (e.g. lane-following prediction) or, if none is given, from constant velocity.
struct Obstacle {
  double x, y, vx = 0.0, vy = 0.0, radius = 1.0;
  std::vector<double> pred_x, pred_y;
  double pred_dt = 0.1;

  void at(double t, double& ox, double& oy) const {
    if (!pred_x.empty()) {
      const size_t i = std::min(pred_x.size() - 1, static_cast<size_t>(std::max(0.0, t / pred_dt + 0.5)));
      ox = pred_x[i];
      oy = pred_y[i];
      return;
    }
    ox = x + vx * t;
    oy = y + vy * t;
  }
};

struct Trajectory {
  std::vector<double> t, s, s_d, s_dd, d, d_d, d_dd;
  std::vector<double> x, y, yaw, v, kappa;
  double cost = 0.0;
  double target_d = 0.0, horizon = 0.0, target_speed = 0.0;
};

struct PlannerConfig {
  double dt = 0.1;
  double min_T = 3.0, max_T = 5.0, T_step = 0.5;
  double max_road_offset = 3.5;   // m, half width of the drivable corridor
  double d_step = 0.5;            // m, lateral sampling
  double target_speed = 12.0;     // m/s
  double speed_step = 1.5;        // m/s, speeds sampled from speed_step up to target + 2 steps,
                                  // so the planner can also slow down behind a slower vehicle
  double max_speed = 18.0;        // m/s
  double max_accel = 4.0;         // m/s^2
  double max_curvature = 0.25;    // 1/m (kinematic steering limit)
  double vehicle_radius = 1.3;    // m, ego footprint as a circle ...
  double footprint_offset = 1.4;  // m, ... centred this far ahead of the reference point
  double safety_margin = 0.4;     // m
  // cost weights
  double k_jerk = 0.1, k_time = 0.1, k_dev = 1.0, k_lat = 1.0, k_lon = 1.0;
};

/// Sampling-based optimal trajectory planner in the Frenet frame of a reference line
/// (Werling, Ziegler, Kammel, Thrun, ICRA 2010). Generates quintic lateral and quartic
/// longitudinal candidates, rejects those violating speed, acceleration, curvature or collision
/// constraints and returns the cheapest one.
class FrenetPlanner {
 public:
  FrenetPlanner(const Spline2D& ref, const PlannerConfig& cfg = PlannerConfig{});

  /// Returns false if every candidate was infeasible.
  bool plan(const FrenetState& start, const std::vector<Obstacle>& obstacles, Trajectory& best);

  int last_candidates() const { return last_candidates_; }
  int last_feasible() const { return last_feasible_; }
  const PlannerConfig& config() const { return cfg_; }
  PlannerConfig& config() { return cfg_; }

 private:
  bool to_global(Trajectory& tr) const;
  bool feasible(const Trajectory& tr, const std::vector<Obstacle>& obstacles) const;

  const Spline2D& ref_;
  PlannerConfig cfg_;
  int last_candidates_ = 0, last_feasible_ = 0;
};

}  // namespace planning
