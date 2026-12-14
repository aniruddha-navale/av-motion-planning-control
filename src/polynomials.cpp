#include "planning/polynomials.hpp"

#include <Eigen/Dense>

namespace planning {

QuinticPolynomial::QuinticPolynomial(double x0, double v0, double a0, double x1, double v1,
                                     double a1, double T) {
  c_[0] = x0;
  c_[1] = v0;
  c_[2] = a0 / 2.0;
  const double T2 = T * T, T3 = T2 * T, T4 = T3 * T, T5 = T4 * T;
  Eigen::Matrix3d A;
  A << T3, T4, T5,
       3 * T2, 4 * T3, 5 * T4,
       6 * T, 12 * T2, 20 * T3;
  Eigen::Vector3d b(x1 - c_[0] - c_[1] * T - c_[2] * T2,
                    v1 - c_[1] - 2 * c_[2] * T,
                    a1 - 2 * c_[2]);
  const Eigen::Vector3d x = A.colPivHouseholderQr().solve(b);
  c_[3] = x(0);
  c_[4] = x(1);
  c_[5] = x(2);
}

double QuinticPolynomial::p(double t) const {
  return c_[0] + t * (c_[1] + t * (c_[2] + t * (c_[3] + t * (c_[4] + t * c_[5]))));
}
double QuinticPolynomial::v(double t) const {
  return c_[1] + t * (2 * c_[2] + t * (3 * c_[3] + t * (4 * c_[4] + t * 5 * c_[5])));
}
double QuinticPolynomial::a(double t) const {
  return 2 * c_[2] + t * (6 * c_[3] + t * (12 * c_[4] + t * 20 * c_[5]));
}
double QuinticPolynomial::j(double t) const { return 6 * c_[3] + t * (24 * c_[4] + t * 60 * c_[5]); }

QuarticPolynomial::QuarticPolynomial(double x0, double v0, double a0, double v1, double a1, double T) {
  c_[0] = x0;
  c_[1] = v0;
  c_[2] = a0 / 2.0;
  const double T2 = T * T, T3 = T2 * T;
  Eigen::Matrix2d A;
  A << 3 * T2, 4 * T3,
       6 * T, 12 * T2;
  Eigen::Vector2d b(v1 - c_[1] - 2 * c_[2] * T, a1 - 2 * c_[2]);
  const Eigen::Vector2d x = A.colPivHouseholderQr().solve(b);
  c_[3] = x(0);
  c_[4] = x(1);
}

double QuarticPolynomial::p(double t) const {
  return c_[0] + t * (c_[1] + t * (c_[2] + t * (c_[3] + t * c_[4])));
}
double QuarticPolynomial::v(double t) const {
  return c_[1] + t * (2 * c_[2] + t * (3 * c_[3] + t * 4 * c_[4]));
}
double QuarticPolynomial::a(double t) const { return 2 * c_[2] + t * (6 * c_[3] + t * 12 * c_[4]); }
double QuarticPolynomial::j(double t) const { return 6 * c_[3] + t * 24 * c_[4]; }

}  // namespace planning
