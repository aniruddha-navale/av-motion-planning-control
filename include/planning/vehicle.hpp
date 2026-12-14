#pragma once

#include <cmath>

namespace planning {

struct VehicleParams {
  double wheelbase = 2.8;          // m
  double max_steer = 0.6;          // rad
  double max_steer_rate = 0.7;     // rad/s, steering actuator limit
  double steer_time_constant = 0.08;  // s, first-order steering lag
  double max_accel = 3.0;          // m/s^2
  double max_decel = 6.0;          // m/s^2
};

/// Kinematic bicycle model, reference point at the rear axle.
struct VehicleState {
  double x = 0, y = 0, yaw = 0, v = 0;
  double steer = 0;  // actual front wheel angle (after actuator dynamics)
};

class BicycleModel {
 public:
  explicit BicycleModel(const VehicleParams& p = VehicleParams{}) : p_(p) {}

  /// Integrate one step with a commanded steering angle and acceleration (actuator limits applied).
  void step(VehicleState& s, double steer_cmd, double accel_cmd, double dt) const;

  void front_axle(const VehicleState& s, double& fx, double& fy) const {
    fx = s.x + p_.wheelbase * std::cos(s.yaw);
    fy = s.y + p_.wheelbase * std::sin(s.yaw);
  }
  const VehicleParams& params() const { return p_; }

 private:
  VehicleParams p_;
};

}  // namespace planning
