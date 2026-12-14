#include "planning/vehicle.hpp"

#include <algorithm>

namespace planning {

void BicycleModel::step(VehicleState& s, double steer_cmd, double accel_cmd, double dt) const {
  steer_cmd = std::clamp(steer_cmd, -p_.max_steer, p_.max_steer);
  // First-order lag towards the command, then a rate limit (models a real EPS actuator).
  double d_steer = (steer_cmd - s.steer) * std::min(1.0, dt / p_.steer_time_constant);
  const double max_d = p_.max_steer_rate * dt;
  d_steer = std::clamp(d_steer, -max_d, max_d);
  s.steer = std::clamp(s.steer + d_steer, -p_.max_steer, p_.max_steer);

  const double a = std::clamp(accel_cmd, -p_.max_decel, p_.max_accel);
  s.x += s.v * std::cos(s.yaw) * dt;
  s.y += s.v * std::sin(s.yaw) * dt;
  s.yaw += s.v / p_.wheelbase * std::tan(s.steer) * dt;
  s.yaw = std::atan2(std::sin(s.yaw), std::cos(s.yaw));
  s.v = std::max(0.0, s.v + a * dt);
}

}  // namespace planning
