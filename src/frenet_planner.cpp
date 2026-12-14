#include "planning/frenet_planner.hpp"

#include <cmath>
#include <limits>

#include "planning/polynomials.hpp"

namespace planning {

FrenetPlanner::FrenetPlanner(const Spline2D& ref, const PlannerConfig& cfg) : ref_(ref), cfg_(cfg) {}

bool FrenetPlanner::to_global(Trajectory& tr) const {
  const size_t n = tr.s.size();
  for (size_t i = 0; i < n; ++i) {
    if (tr.s[i] >= ref_.length()) break;
    double rx, ry;
    ref_.position(tr.s[i], rx, ry);
    const double th = ref_.yaw(tr.s[i]);
    tr.x.push_back(rx - tr.d[i] * std::sin(th));
    tr.y.push_back(ry + tr.d[i] * std::cos(th));
  }
  const size_t m = tr.x.size();
  if (m < 3) return false;
  for (size_t i = 0; i + 1 < m; ++i) {
    const double dx = tr.x[i + 1] - tr.x[i], dy = tr.y[i + 1] - tr.y[i];
    tr.yaw.push_back(std::atan2(dy, dx));
    tr.v.push_back(std::hypot(dx, dy) / cfg_.dt);
  }
  tr.yaw.push_back(tr.yaw.back());
  tr.v.push_back(tr.v.back());
  for (size_t i = 0; i + 1 < m; ++i) {
    const double ds = std::max(std::hypot(tr.x[i + 1] - tr.x[i], tr.y[i + 1] - tr.y[i]), 1e-6);
    double dyaw = tr.yaw[i + 1] - tr.yaw[i];
    dyaw = std::atan2(std::sin(dyaw), std::cos(dyaw));
    tr.kappa.push_back(dyaw / ds);
  }
  tr.kappa.push_back(tr.kappa.back());
  // keep the Frenet arrays the same length as the global ones
  for (auto* v : {&tr.t, &tr.s, &tr.s_d, &tr.s_dd, &tr.d, &tr.d_d, &tr.d_dd}) v->resize(m);
  return true;
}

bool FrenetPlanner::feasible(const Trajectory& tr, const std::vector<Obstacle>& obstacles) const {
  for (size_t i = 0; i < tr.x.size(); ++i) {
    if (tr.s_d[i] > cfg_.max_speed || tr.s_d[i] < -0.1) return false;
    if (std::abs(tr.s_dd[i]) > cfg_.max_accel) return false;
    if (std::abs(tr.kappa[i]) > cfg_.max_curvature) return false;
    for (const auto& ob : obstacles) {
      double ox, oy;
      ob.at(tr.t[i], ox, oy);
      const double cx = tr.x[i] + cfg_.footprint_offset * std::cos(tr.yaw[i]);
      const double cy = tr.y[i] + cfg_.footprint_offset * std::sin(tr.yaw[i]);
      const double clearance = cfg_.vehicle_radius + ob.radius + cfg_.safety_margin;
      if (std::hypot(cx - ox, cy - oy) < clearance) return false;
    }
  }
  return true;
}

bool FrenetPlanner::plan(const FrenetState& st, const std::vector<Obstacle>& obstacles, Trajectory& best) {
  last_candidates_ = last_feasible_ = 0;
  double best_cost = std::numeric_limits<double>::infinity();
  bool found = false;

  for (double di = -cfg_.max_road_offset; di <= cfg_.max_road_offset + 1e-9; di += cfg_.d_step) {
    for (double T = cfg_.min_T; T <= cfg_.max_T + 1e-9; T += cfg_.T_step) {
      const QuinticPolynomial lat(st.d, st.d_d, st.d_dd, di, 0.0, 0.0, T);
      for (double tv = cfg_.target_speed + 2 * cfg_.speed_step; tv > 0.0; tv -= cfg_.speed_step) {
        const QuarticPolynomial lon(st.s, st.s_d, st.s_dd, tv, 0.0, T);
        ++last_candidates_;

        Trajectory tr;
        double jd = 0.0, js = 0.0;
        for (double t = 0.0; t <= T + 1e-9; t += cfg_.dt) {
          tr.t.push_back(t);
          tr.d.push_back(lat.p(t));
          tr.d_d.push_back(lat.v(t));
          tr.d_dd.push_back(lat.a(t));
          tr.s.push_back(lon.p(t));
          tr.s_d.push_back(lon.v(t));
          tr.s_dd.push_back(lon.a(t));
          jd += lat.j(t) * lat.j(t);
          js += lon.j(t) * lon.j(t);
        }
        const double dv = cfg_.target_speed - tr.s_d.back();
        const double c_lat = cfg_.k_jerk * jd + cfg_.k_time * T + cfg_.k_dev * di * di;
        const double c_lon = cfg_.k_jerk * js + cfg_.k_time * T + cfg_.k_dev * dv * dv;
        tr.cost = cfg_.k_lat * c_lat + cfg_.k_lon * c_lon;
        if (tr.cost >= best_cost) continue;  // cannot beat the incumbent, skip the expensive checks

        if (!to_global(tr) || !feasible(tr, obstacles)) continue;
        ++last_feasible_;
        tr.target_d = di;
        tr.horizon = T;
        tr.target_speed = tv;
        best_cost = tr.cost;
        best = std::move(tr);
        found = true;
      }
    }
  }
  return found;
}

}  // namespace planning
