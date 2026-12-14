#include <gtest/gtest.h>

#include <cmath>

#include "planning/polynomials.hpp"
#include "planning/spline.hpp"

using namespace planning;

TEST(Spline, InterpolatesKnots) {
  std::vector<double> x{0, 1, 2.5, 4}, y{1, 3, -1, 2};
  CubicSpline1D sp(x, y);
  for (size_t i = 0; i < x.size(); ++i) EXPECT_NEAR(sp.eval(x[i]), y[i], 1e-9);
  EXPECT_NEAR(sp.d2(0.0), 0.0, 1e-9);  // natural boundary
  EXPECT_NEAR(sp.d2(4.0), 0.0, 1e-9);
}

TEST(Spline, CircleCurvatureIsInverseRadius) {
  const double R = 20.0;
  std::vector<double> x, y;
  for (int i = 0; i <= 36; ++i) {
    const double a = i * M_PI / 36.0;  // half circle, counter-clockwise
    x.push_back(R * std::cos(a));
    y.push_back(R * std::sin(a));
  }
  Spline2D path(x, y);
  // Away from the natural-spline ends the curvature should match 1/R closely.
  for (double s = 0.3 * path.length(); s < 0.7 * path.length(); s += 1.0) {
    EXPECT_NEAR(path.curvature(s), 1.0 / R, 2e-3);
  }
}

TEST(Spline, ProjectionGivesSignedOffset) {
  Spline2D path({0, 10, 20, 30}, {0, 0, 0, 0});
  double s, d;
  path.project(12.0, 1.5, s, d);
  EXPECT_NEAR(s, 12.0, 1e-6);
  EXPECT_NEAR(d, 1.5, 1e-6);
  path.project(5.0, -2.0, s, d);
  EXPECT_NEAR(d, -2.0, 1e-6);
}

TEST(Polynomials, QuinticMeetsBoundaryConditions) {
  QuinticPolynomial q(1.0, 0.5, -0.2, 3.0, 0.0, 0.0, 4.0);
  EXPECT_NEAR(q.p(0), 1.0, 1e-9);
  EXPECT_NEAR(q.v(0), 0.5, 1e-9);
  EXPECT_NEAR(q.a(0), -0.2, 1e-9);
  EXPECT_NEAR(q.p(4), 3.0, 1e-9);
  EXPECT_NEAR(q.v(4), 0.0, 1e-9);
  EXPECT_NEAR(q.a(4), 0.0, 1e-9);
}

TEST(Polynomials, QuarticReachesTargetSpeed) {
  QuarticPolynomial q(0.0, 5.0, 0.0, 12.0, 0.0, 5.0);
  EXPECT_NEAR(q.v(5.0), 12.0, 1e-9);
  EXPECT_NEAR(q.a(5.0), 0.0, 1e-9);
  EXPECT_GT(q.p(5.0), 25.0);
}
