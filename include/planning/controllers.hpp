#pragma once

#include <Eigen/Dense>
#include <string>
#include <vector>

#include "planning/frenet_planner.hpp"
#include "planning/vehicle.hpp"

namespace planning {

struct PathPoint {
  double x = 0, y = 0, yaw = 0, kappa = 0, v = 0, s = 0;
};

/// Dense polyline the controllers track (from the reference spline or from a planned trajectory).
class TrackedPath {
 public:
  explicit TrackedPath(std::vector<PathPoint> pts);
  static TrackedPath from_spline(const Spline2D& ref, double ds, double a_lat_max, double v_max);
  static TrackedPath from_trajectory(const Trajectory& tr);

  struct Projection {
    PathPoint p;     // interpolated closest point
    double cte = 0;  // signed cross-track error, > 0 when the query point is left of the path
  };
  Projection project(double x, double y) const;
  PathPoint at_s(double s) const;
  double length() const { return pts_.back().s; }
  const std::vector<PathPoint>& points() const { return pts_; }

 private:
  std::vector<PathPoint> pts_;
};

class LateralController {
 public:
  virtual ~LateralController() = default;
  virtual std::string name() const = 0;
  virtual double steer(const VehicleState& s, const TrackedPath& path, const BicycleModel& m) = 0;
};

/// Geometric pursuit of a look-ahead point (Coulter, 1992). Look-ahead grows with speed.
class PurePursuit : public LateralController {
 public:
  PurePursuit(double k = 0.35, double ld_min = 3.0) : k_(k), ld_min_(ld_min) {}
  std::string name() const override { return "Pure Pursuit"; }
  double steer(const VehicleState& s, const TrackedPath& path, const BicycleModel& m) override;

 private:
  double k_, ld_min_;
};

/// Front-axle heading + cross-track law (Thrun et al., Stanley, DARPA Grand Challenge 2005).
class Stanley : public LateralController {
 public:
  Stanley(double k = 1.2, double k_soft = 1.0) : k_(k), k_soft_(k_soft) {}
  std::string name() const override { return "Stanley"; }
  double steer(const VehicleState& s, const TrackedPath& path, const BicycleModel& m) override;

 private:
  double k_, k_soft_;
};

/// Discrete LQR on the kinematic lateral error model [e_y, e_psi] with curvature feed-forward and
/// a short preview to compensate the steering actuator lag.
class LQRLateral : public LateralController {
 public:
  LQRLateral(double dt = 0.02, double q_ey = 1.0, double q_epsi = 1.0, double r = 20.0,
             double preview_time = 0.15);
  std::string name() const override { return "LQR"; }
  double steer(const VehicleState& s, const TrackedPath& path, const BicycleModel& m) override;

  /// Gain for speed v (exposed for tests).
  Eigen::RowVector2d gain(double v, double wheelbase) const;

 private:
  double dt_, q_ey_, q_epsi_, r_, preview_;
};

/// PI speed controller with anti-windup.
class SpeedPI {
 public:
  SpeedPI(double kp = 1.2, double ki = 0.15) : kp_(kp), ki_(ki) {}
  double accel(double v, double v_ref, double dt);

 private:
  double kp_, ki_, integral_ = 0.0;
};

}  // namespace planning
