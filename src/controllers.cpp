#include "planning/controllers.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace planning {
namespace {
double wrap(double a) { return std::atan2(std::sin(a), std::cos(a)); }
}  // namespace

TrackedPath::TrackedPath(std::vector<PathPoint> pts) : pts_(std::move(pts)) {
  if (pts_.size() < 2) throw std::invalid_argument("path needs at least two points");
  pts_[0].s = 0.0;
  for (size_t i = 1; i < pts_.size(); ++i) {
    pts_[i].s = pts_[i - 1].s + std::hypot(pts_[i].x - pts_[i - 1].x, pts_[i].y - pts_[i - 1].y);
  }
}

TrackedPath TrackedPath::from_spline(const Spline2D& ref, double ds, double a_lat_max, double v_max) {
  std::vector<PathPoint> pts;
  for (double s = 0.0; s <= ref.length(); s += ds) {
    PathPoint p;
    ref.position(s, p.x, p.y);
    p.yaw = ref.yaw(s);
    p.kappa = ref.curvature(s);
    p.v = v_max;
    pts.push_back(p);
  }
  // Speed profile: lateral acceleration limit v^2 |kappa| <= a_lat_max, then a backward pass so
  // the car can brake (at 3 m/s^2) before each curve, and a forward pass for the acceleration limit.
  for (auto& p : pts) p.v = std::min(p.v, std::sqrt(a_lat_max / std::max(std::abs(p.kappa), 1e-4)));
  const double decel = 3.0, accel = 2.0;
  for (int i = static_cast<int>(pts.size()) - 2; i >= 0; --i) {
    pts[i].v = std::min(pts[i].v, std::sqrt(pts[i + 1].v * pts[i + 1].v + 2 * decel * ds));
  }
  for (size_t i = 1; i < pts.size(); ++i) {
    pts[i].v = std::min(pts[i].v, std::sqrt(pts[i - 1].v * pts[i - 1].v + 2 * accel * ds));
  }
  return TrackedPath(std::move(pts));
}

TrackedPath TrackedPath::from_trajectory(const Trajectory& tr) {
  std::vector<PathPoint> pts;
  for (size_t i = 0; i < tr.x.size(); ++i) {
    PathPoint p;
    p.x = tr.x[i];
    p.y = tr.y[i];
    p.yaw = tr.yaw[i];
    p.kappa = tr.kappa[i];
    p.v = tr.s_d[i];
    if (!pts.empty() && std::hypot(p.x - pts.back().x, p.y - pts.back().y) < 1e-3) continue;
    pts.push_back(p);
  }
  return TrackedPath(std::move(pts));
}

TrackedPath::Projection TrackedPath::project(double x, double y) const {
  Projection best;
  double best_d2 = 1e18;
  for (size_t i = 0; i + 1 < pts_.size(); ++i) {
    const PathPoint& a = pts_[i];
    const PathPoint& b = pts_[i + 1];
    const double ex = b.x - a.x, ey = b.y - a.y;
    const double len2 = ex * ex + ey * ey;
    double u = len2 > 0 ? ((x - a.x) * ex + (y - a.y) * ey) / len2 : 0.0;
    u = std::clamp(u, 0.0, 1.0);
    const double px = a.x + u * ex, py = a.y + u * ey;
    const double d2 = (x - px) * (x - px) + (y - py) * (y - py);
    if (d2 < best_d2) {
      best_d2 = d2;
      best.p.x = px;
      best.p.y = py;
      best.p.yaw = a.yaw + u * wrap(b.yaw - a.yaw);
      best.p.kappa = a.kappa + u * (b.kappa - a.kappa);
      best.p.v = a.v + u * (b.v - a.v);
      best.p.s = a.s + u * (b.s - a.s);
      best.cte = -(x - px) * std::sin(best.p.yaw) + (y - py) * std::cos(best.p.yaw);
    }
  }
  return best;
}

PathPoint TrackedPath::at_s(double s) const {
  if (s <= 0) return pts_.front();
  if (s >= pts_.back().s) return pts_.back();
  auto it = std::upper_bound(pts_.begin(), pts_.end(), s,
                             [](double v, const PathPoint& p) { return v < p.s; });
  const PathPoint& b = *it;
  const PathPoint& a = *(it - 1);
  const double u = (s - a.s) / std::max(b.s - a.s, 1e-9);
  PathPoint p;
  p.x = a.x + u * (b.x - a.x);
  p.y = a.y + u * (b.y - a.y);
  p.yaw = a.yaw + u * wrap(b.yaw - a.yaw);
  p.kappa = a.kappa + u * (b.kappa - a.kappa);
  p.v = a.v + u * (b.v - a.v);
  p.s = s;
  return p;
}

// ---------------- Pure Pursuit ----------------
double PurePursuit::steer(const VehicleState& s, const TrackedPath& path, const BicycleModel& m) {
  const double L = m.params().wheelbase;
  const double ld = std::max(ld_min_, k_ * s.v + ld_min_);
  const auto proj = path.project(s.x, s.y);
  const PathPoint goal = path.at_s(proj.p.s + ld);
  const double alpha = wrap(std::atan2(goal.y - s.y, goal.x - s.x) - s.yaw);
  return std::atan2(2.0 * L * std::sin(alpha), ld);
}

// ---------------- Stanley ----------------
double Stanley::steer(const VehicleState& s, const TrackedPath& path, const BicycleModel& m) {
  double fx, fy;
  m.front_axle(s, fx, fy);
  const auto proj = path.project(fx, fy);
  const double heading_err = wrap(proj.p.yaw - s.yaw);
  // A vehicle left of the path (cte > 0) must steer right (negative angle).
  return heading_err + std::atan2(-k_ * proj.cte, s.v + k_soft_);
}

// ---------------- LQR ----------------
LQRLateral::LQRLateral(double dt, double q_ey, double q_epsi, double r, double preview_time)
    : dt_(dt), q_ey_(q_ey), q_epsi_(q_epsi), r_(r), preview_(preview_time) {}

Eigen::RowVector2d LQRLateral::gain(double v, double L) const {
  v = std::max(v, 1.0);
  Eigen::Matrix2d A;
  A << 1.0, v * dt_,
       0.0, 1.0;
  Eigen::Vector2d B(0.0, v * dt_ / L);
  Eigen::Matrix2d Q = Eigen::Vector2d(q_ey_, q_epsi_).asDiagonal();
  Eigen::Matrix2d P = Q;
  for (int i = 0; i < 2000; ++i) {  // discrete algebraic Riccati equation by fixed-point iteration
    const double denom = r_ + B.dot(P * B);
    const Eigen::Matrix2d Pn = A.transpose() * P * A -
                               (A.transpose() * P * B) * (B.transpose() * P * A) / denom + Q;
    if ((Pn - P).cwiseAbs().maxCoeff() < 1e-10) {
      P = Pn;
      break;
    }
    P = Pn;
  }
  return (B.transpose() * P * A) / (r_ + B.dot(P * B));
}

double LQRLateral::steer(const VehicleState& s, const TrackedPath& path, const BicycleModel& m) {
  const double L = m.params().wheelbase;
  const auto proj = path.project(s.x, s.y);
  const double e_y = proj.cte;
  const double e_psi = wrap(s.yaw - proj.p.yaw);
  // Feed-forward from the curvature slightly ahead, to compensate the steering lag.
  const PathPoint ahead = path.at_s(proj.p.s + s.v * preview_);
  const double ff = std::atan(L * ahead.kappa);
  const Eigen::RowVector2d K = gain(s.v, L);
  return ff - K * Eigen::Vector2d(e_y, e_psi);
}

// ---------------- Speed ----------------
double SpeedPI::accel(double v, double v_ref, double dt) {
  const double e = v_ref - v;
  const double u = kp_ * e + ki_ * integral_;
  if (std::abs(u) < 3.0) integral_ += e * dt;  // conditional integration (anti-windup)
  return u;
}

}  // namespace planning
