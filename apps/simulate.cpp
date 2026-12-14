// Closed-loop experiments on the test track (data/track.csv):
//   1. Path tracking: Pure Pursuit vs Stanley vs LQR at two speed limits.
//   2. Planning in the loop: Frenet planner + LQR around parked cars and a slower vehicle.
// Usage: simulate [track.csv] [out_dir]
#include <chrono>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <memory>
#include <string>
#include <vector>

#include "planning/controllers.hpp"
#include "planning/frenet_planner.hpp"

using namespace planning;

static constexpr double kDt = 0.02;  // simulation and control step, 50 Hz

struct TrackingResult {
  double rms_cte = 0, max_cte = 0, max_lat_acc = 0, lap_time = 0;
  bool finished = false;
};

static TrackingResult run_tracking(const TrackedPath& path, LateralController& ctrl, double v_max,
                                   const std::string& csv_path) {
  BicycleModel car;
  VehicleState s;
  s.x = path.points().front().x;
  s.y = path.points().front().y + 0.5;  // start half a metre off the line
  s.yaw = path.points().front().yaw;
  SpeedPI speed;
  std::ofstream csv(csv_path);
  csv << "t,x,y,v,cte\n";

  TrackingResult r;
  double sum_sq = 0;
  int n = 0;
  for (double t = 0; t < 120.0; t += kDt) {
    const auto proj = path.project(s.x, s.y);
    if (proj.p.s >= path.length() - 1.0) {
      r.finished = true;
      r.lap_time = t;
      break;
    }
    if (t > 5.0) {  // ignore the recovery from the initial 0.5 m offset
      sum_sq += proj.cte * proj.cte;
      r.max_cte = std::max(r.max_cte, std::abs(proj.cte));
      ++n;
    }
    r.max_lat_acc = std::max(r.max_lat_acc, s.v * s.v * std::abs(std::tan(s.steer)) / car.params().wheelbase);
    const double v_ref = std::min(proj.p.v, v_max);
    car.step(s, ctrl.steer(s, path, car), speed.accel(s.v, v_ref, kDt), kDt);
    csv << t << ',' << s.x << ',' << s.y << ',' << s.v << ',' << proj.cte << '\n';
  }
  r.rms_cte = n ? std::sqrt(sum_sq / n) : 0;
  return r;
}

// Obstacles that drive along the reference line (s advances at `speed`, lateral offset fixed).
struct LaneObstacle {
  double s0, d, speed, radius;
};

static void lane_obstacle_xy(const Spline2D& ref, const LaneObstacle& o, double t, double& x, double& y,
                             double& vx, double& vy) {
  const double s = std::min(o.s0 + o.speed * t, ref.length() - 0.1);
  double rx, ry;
  ref.position(s, rx, ry);
  const double th = ref.yaw(s);
  x = rx - o.d * std::sin(th);
  y = ry + o.d * std::cos(th);
  vx = o.speed * std::cos(th);
  vy = o.speed * std::sin(th);
}

static int run_planning(const Spline2D& ref, const std::string& out_dir) {
  PlannerConfig pc;
  pc.target_speed = 11.0;
  FrenetPlanner planner(ref, pc);
  BicycleModel car;
  LQRLateral lqr(kDt);
  SpeedPI speed;

  const std::vector<LaneObstacle> obstacles = {
      {35.0, 0.0, 0.0, 1.2},    // car parked in the lane
      {75.0, 1.2, 0.0, 1.2},    // car parked half on the lane, left side
      {110.0, -0.3, 4.0, 1.2},  // slow vehicle ahead
  };

  VehicleState s;
  ref.position(0.0, s.x, s.y);
  s.yaw = ref.yaw(0.0);
  s.v = 8.0;

  std::ofstream csv(out_dir + "/planner_run.csv");
  csv << "t,x,y,v,d,obs1x,obs1y,obs2x,obs2y,obs3x,obs3y\n";
  std::ofstream cands(out_dir + "/planner_snapshot.csv");
  cands << "x,y\n";

  Trajectory plan;
  bool have_plan = false;
  double plan_time = 0.0;
  double min_clearance = 1e9, max_ms = 0, sum_ms = 0, v_sum = 0;
  int cycles = 0, failures = 0, collisions = 0, steps = 0, candidates = 0;
  bool finished = false;
  double t = 0.0;

  for (; t < 90.0; t += kDt) {
    // Current obstacle states (ground truth) and their constant-velocity predictions.
    std::vector<Obstacle> pred;
    std::vector<double> ox(3), oy(3);
    for (size_t k = 0; k < obstacles.size(); ++k) {
      double x, y, vx, vy;
      lane_obstacle_xy(ref, obstacles[k], t, x, y, vx, vy);
      ox[k] = x;
      oy[k] = y;
      // Lane-following prediction over the planning horizon (what a prediction module would give).
      Obstacle ob{x, y, vx, vy, obstacles[k].radius, {}, {}, pc.dt};
      for (double tp = 0.0; tp <= pc.max_T + 1e-9; tp += pc.dt) {
        double px, py, pvx, pvy;
        lane_obstacle_xy(ref, obstacles[k], t + tp, px, py, pvx, pvy);
        ob.pred_x.push_back(px);
        ob.pred_y.push_back(py);
      }
      pred.push_back(std::move(ob));
    }

    // Replan at 10 Hz.
    if (!have_plan || t - plan_time >= 0.1 - 1e-9) {
      FrenetState st;
      double s_now, d_now;
      ref.project(s.x, s.y, s_now, d_now);
      if (s_now > ref.length() - 15.0) {
        finished = true;
        break;
      }
      // Stitch to the previous plan when the car follows it, else start from the measured state.
      bool stitched = false;
      if (have_plan) {
        const size_t i = std::min<size_t>(static_cast<size_t>(std::lround((t - plan_time) / pc.dt)),
                                          plan.x.size() - 1);
        if (std::hypot(plan.x[i] - s.x, plan.y[i] - s.y) < 1.0) {
          st = {plan.s[i], plan.s_d[i], plan.s_dd[i], plan.d[i], plan.d_d[i], plan.d_dd[i]};
          stitched = true;
        }
      }
      if (!stitched) st = {s_now, s.v, 0.0, d_now, 0.0, 0.0};

      const auto t0 = std::chrono::steady_clock::now();
      Trajectory next;
      const bool ok = planner.plan(st, pred, next);
      const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
      max_ms = std::max(max_ms, ms);
      sum_ms += ms;
      candidates += planner.last_candidates();
      ++cycles;
      if (ok) {
        plan = std::move(next);
        plan_time = t;
        have_plan = true;
        if (cycles == 40) {
          for (size_t i = 0; i < plan.x.size(); ++i) cands << plan.x[i] << ',' << plan.y[i] << '\n';
        }
      } else {
        ++failures;
      }
    }

    // Track the current plan (emergency stop if no feasible plan exists yet).
    const TrackedPath tp = TrackedPath::from_trajectory(plan);
    const auto proj = tp.project(s.x, s.y);
    const double steer = lqr.steer(s, tp, car);
    const double accel = have_plan ? speed.accel(s.v, proj.p.v, kDt) : -car.params().max_decel;
    car.step(s, steer, accel, kDt);

    // Safety bookkeeping with the true obstacle positions (ego footprint ~ circle at car centre).
    const double cx = s.x + 0.5 * car.params().wheelbase * std::cos(s.yaw);
    const double cy = s.y + 0.5 * car.params().wheelbase * std::sin(s.yaw);
    for (size_t k = 0; k < obstacles.size(); ++k) {
      const double gap = std::hypot(cx - ox[k], cy - oy[k]) - obstacles[k].radius - pc.vehicle_radius;
      min_clearance = std::min(min_clearance, gap);
      if (gap < 0) ++collisions;
    }
    double s_now, d_now;
    ref.project(s.x, s.y, s_now, d_now);
    v_sum += s.v;
    ++steps;
    csv << t << ',' << s.x << ',' << s.y << ',' << s.v << ',' << d_now;
    for (size_t k = 0; k < 3; ++k) csv << ',' << ox[k] << ',' << oy[k];
    csv << '\n';
  }

  std::printf("\nExperiment 2: Frenet planner + LQR, 2 parked cars and a vehicle at 4 m/s\n");
  std::printf("  reached end of track : %s in %.1f s\n", finished ? "yes" : "no", t);
  std::printf("  collisions           : %d\n", collisions);
  std::printf("  minimum clearance    : %.2f m (between footprint circles)\n", min_clearance);
  std::printf("  mean speed           : %.1f m/s\n", v_sum / std::max(steps, 1));
  std::printf("  planning cycles      : %d at 10 Hz, %d without a feasible trajectory\n", cycles, failures);
  std::printf("  candidates per cycle : %d\n", candidates / std::max(cycles, 1));
  std::printf("  planning time        : mean %.2f ms, max %.2f ms\n", sum_ms / std::max(cycles, 1), max_ms);
  return collisions == 0 && finished ? 0 : 1;
}

int main(int argc, char** argv) {
  const std::string track = argc > 1 ? argv[1] : "data/track.csv";
  const std::string out = argc > 2 ? argv[2] : ".";
  std::vector<double> wx, wy;
  load_waypoints(track.c_str(), wx, wy);
  const Spline2D ref(wx, wy);

  std::printf("Track length %.0f m, max curvature %.3f 1/m\n", ref.length(), [&] {
    double k = 0;
    for (double s = 0; s < ref.length(); s += 0.5) k = std::max(k, std::abs(ref.curvature(s)));
    return k;
  }());

  std::printf("\nExperiment 1: path tracking with a curvature-limited speed profile (a_lat <= 3 m/s^2)\n");
  std::printf("  %-13s %-8s %10s %10s %12s %9s\n", "controller", "v_max", "RMS CTE", "max CTE",
              "max a_lat", "lap time");
  for (double vmax : {8.0, 15.0}) {
    const TrackedPath path = TrackedPath::from_spline(ref, 0.2, 3.0, vmax);
    std::vector<std::unique_ptr<LateralController>> ctrls;
    ctrls.emplace_back(new PurePursuit());
    ctrls.emplace_back(new Stanley());
    ctrls.emplace_back(new LQRLateral(kDt));
    for (auto& c : ctrls) {
      std::string tag = c->name();
      for (auto& ch : tag) ch = ch == ' ' ? '_' : static_cast<char>(std::tolower(ch));
      const auto r = run_tracking(path, *c, vmax, out + "/tracking_" + tag + "_" +
                                                     std::to_string(static_cast<int>(vmax)) + ".csv");
      std::printf("  %-13s %4.0f m/s %8.3f m %8.3f m %8.2f m/s2 %7.1f s%s\n", c->name().c_str(), vmax,
                  r.rms_cte, r.max_cte, r.max_lat_acc, r.lap_time, r.finished ? "" : " (DNF)");
    }
  }
  return run_planning(ref, out);
}
