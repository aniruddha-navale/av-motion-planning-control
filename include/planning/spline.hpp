#pragma once

#include <vector>

namespace planning {

/// Natural cubic spline y(x) through sorted knots.
class CubicSpline1D {
 public:
  CubicSpline1D() = default;
  CubicSpline1D(const std::vector<double>& x, const std::vector<double>& y);
  double eval(double t) const;
  double d1(double t) const;
  double d2(double t) const;
  double d3(double t) const;

 private:
  int segment(double t) const;
  std::vector<double> x_, a_, b_, c_, d_;
};

/// 2D reference path parameterised by arc length s (chord-length approximation at the knots).
class Spline2D {
 public:
  Spline2D(const std::vector<double>& x, const std::vector<double>& y);

  double length() const { return s_.back(); }
  void position(double s, double& x, double& y) const;
  double yaw(double s) const;
  double curvature(double s) const;

  /// Closest point on the path to (x, y): returns s and the signed lateral offset d (left > 0).
  void project(double x, double y, double& s, double& d) const;

 private:
  std::vector<double> s_;
  CubicSpline1D sx_, sy_;
};

/// Read "x,y" waypoints from a CSV file with a header line.
void load_waypoints(const char* path, std::vector<double>& x, std::vector<double>& y);

}  // namespace planning
