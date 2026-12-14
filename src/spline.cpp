#include "planning/spline.hpp"

#include <Eigen/Dense>
#include <algorithm>
#include <cmath>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>

namespace planning {

CubicSpline1D::CubicSpline1D(const std::vector<double>& x, const std::vector<double>& y)
    : x_(x), a_(y) {
  const int n = static_cast<int>(x.size());
  if (n < 2 || y.size() != x.size()) throw std::invalid_argument("spline needs >= 2 matching knots");
  std::vector<double> h(n - 1);
  for (int i = 0; i < n - 1; ++i) {
    h[i] = x[i + 1] - x[i];
    if (h[i] <= 0) throw std::invalid_argument("spline knots must be strictly increasing");
  }

  // Tridiagonal system for the second-derivative coefficients c (natural boundary: c0 = cn = 0).
  Eigen::MatrixXd A = Eigen::MatrixXd::Zero(n, n);
  Eigen::VectorXd B = Eigen::VectorXd::Zero(n);
  A(0, 0) = 1.0;
  A(n - 1, n - 1) = 1.0;
  for (int i = 1; i < n - 1; ++i) {
    A(i, i - 1) = h[i - 1];
    A(i, i) = 2.0 * (h[i - 1] + h[i]);
    A(i, i + 1) = h[i];
    B(i) = 3.0 * (a_[i + 1] - a_[i]) / h[i] - 3.0 * (a_[i] - a_[i - 1]) / h[i - 1];
  }
  const Eigen::VectorXd c = A.partialPivLu().solve(B);
  c_.assign(c.data(), c.data() + n);
  b_.resize(n - 1);
  d_.resize(n - 1);
  for (int i = 0; i < n - 1; ++i) {
    d_[i] = (c_[i + 1] - c_[i]) / (3.0 * h[i]);
    b_[i] = (a_[i + 1] - a_[i]) / h[i] - h[i] * (c_[i + 1] + 2.0 * c_[i]) / 3.0;
  }
}

int CubicSpline1D::segment(double t) const {
  auto it = std::upper_bound(x_.begin(), x_.end(), t);
  int i = static_cast<int>(it - x_.begin()) - 1;
  return std::clamp(i, 0, static_cast<int>(x_.size()) - 2);
}

double CubicSpline1D::eval(double t) const {
  const int i = segment(t);
  const double dx = t - x_[i];
  return a_[i] + b_[i] * dx + c_[i] * dx * dx + d_[i] * dx * dx * dx;
}

double CubicSpline1D::d1(double t) const {
  const int i = segment(t);
  const double dx = t - x_[i];
  return b_[i] + 2.0 * c_[i] * dx + 3.0 * d_[i] * dx * dx;
}

double CubicSpline1D::d2(double t) const {
  const int i = segment(t);
  const double dx = t - x_[i];
  return 2.0 * c_[i] + 6.0 * d_[i] * dx;
}

double CubicSpline1D::d3(double t) const { return 6.0 * d_[segment(t)]; }

Spline2D::Spline2D(const std::vector<double>& x, const std::vector<double>& y) {
  s_.push_back(0.0);
  for (size_t i = 1; i < x.size(); ++i) s_.push_back(s_.back() + std::hypot(x[i] - x[i - 1], y[i] - y[i - 1]));
  sx_ = CubicSpline1D(s_, x);
  sy_ = CubicSpline1D(s_, y);
}

void Spline2D::position(double s, double& x, double& y) const {
  x = sx_.eval(s);
  y = sy_.eval(s);
}

double Spline2D::yaw(double s) const { return std::atan2(sy_.d1(s), sx_.d1(s)); }

double Spline2D::curvature(double s) const {
  const double dx = sx_.d1(s), dy = sy_.d1(s), ddx = sx_.d2(s), ddy = sy_.d2(s);
  return (dx * ddy - ddx * dy) / std::pow(dx * dx + dy * dy, 1.5);
}

void Spline2D::project(double x, double y, double& s_out, double& d_out) const {
  // Coarse search on a 0.5 m grid, then Newton refinement on the squared distance.
  double best_s = 0.0, best = 1e18;
  for (double s = 0.0; s <= length(); s += 0.5) {
    double px, py;
    position(s, px, py);
    const double d2 = (px - x) * (px - x) + (py - y) * (py - y);
    if (d2 < best) {
      best = d2;
      best_s = s;
    }
  }
  double s = best_s;
  for (int it = 0; it < 10; ++it) {
    double px, py;
    position(s, px, py);
    const double dx = sx_.d1(s), dy = sy_.d1(s);
    const double g = (px - x) * dx + (py - y) * dy;  // half derivative of squared distance
    const double hss = dx * dx + dy * dy + (px - x) * sx_.d2(s) + (py - y) * sy_.d2(s);
    if (std::abs(hss) < 1e-9) break;
    const double step = g / hss;
    s = std::clamp(s - step, 0.0, length());
    if (std::abs(step) < 1e-6) break;
  }
  double px, py;
  position(s, px, py);
  const double th = yaw(s);
  s_out = s;
  d_out = -(x - px) * std::sin(th) + (y - py) * std::cos(th);
}

void load_waypoints(const char* path, std::vector<double>& x, std::vector<double>& y) {
  std::ifstream f(path);
  if (!f) throw std::runtime_error(std::string("cannot open ") + path);
  std::string line;
  std::getline(f, line);  // header
  while (std::getline(f, line)) {
    if (line.empty()) continue;
    std::stringstream ss(line);
    std::string a, b;
    std::getline(ss, a, ',');
    std::getline(ss, b, ',');
    x.push_back(std::stod(a));
    y.push_back(std::stod(b));
  }
}

}  // namespace planning
