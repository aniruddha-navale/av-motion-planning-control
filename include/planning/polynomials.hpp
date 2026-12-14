#pragma once

#include <array>

namespace planning {

/// x(t) = a0 + a1 t + ... + a5 t^5 meeting position, velocity and acceleration at t = 0 and t = T.
/// Minimum-jerk lateral motion (Werling et al., ICRA 2010).
class QuinticPolynomial {
 public:
  QuinticPolynomial(double x0, double v0, double a0, double x1, double v1, double a1, double T);
  double p(double t) const;
  double v(double t) const;
  double a(double t) const;
  double j(double t) const;

 private:
  std::array<double, 6> c_{};
};

/// Quartic with free end position: used for velocity keeping in the longitudinal direction.
class QuarticPolynomial {
 public:
  QuarticPolynomial(double x0, double v0, double a0, double v1, double a1, double T);
  double p(double t) const;
  double v(double t) const;
  double a(double t) const;
  double j(double t) const;

 private:
  std::array<double, 5> c_{};
};

}  // namespace planning
