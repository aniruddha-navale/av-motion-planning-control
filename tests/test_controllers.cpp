#include <gtest/gtest.h>

#include <cmath>
#include <memory>

#include "planning/controllers.hpp"

using namespace planning;

static TrackedPath straight_path(double v) {
  std::vector<PathPoint> pts;
  for (int i = 0; i <= 500; ++i) pts.push_back({0.5 * i, 0.0, 0.0, 0.0, v, 0.0});
  return TrackedPath(pts);
}

// Every controller must remove a 1.5 m initial offset on a straight road.
class ConvergenceTest : public ::testing::TestWithParam<int> {};

TEST_P(ConvergenceTest, RemovesLateralOffset) {
  std::unique_ptr<LateralController> c;
  if (GetParam() == 0) c.reset(new PurePursuit());
  if (GetParam() == 1) c.reset(new Stanley());
  if (GetParam() == 2) c.reset(new LQRLateral(0.02));
  const TrackedPath path = straight_path(10.0);
  BicycleModel car;
  VehicleState s;
  s.y = 1.5;
  s.v = 10.0;
  for (int k = 0; k < 600; ++k) car.step(s, c->steer(s, path, car), 0.0, 0.02);
  EXPECT_LT(std::abs(path.project(s.x, s.y).cte), 0.05) << c->name();
  EXPECT_LT(std::abs(s.yaw), 0.02) << c->name();
}

INSTANTIATE_TEST_SUITE_P(AllControllers, ConvergenceTest, ::testing::Values(0, 1, 2));

TEST(LQR, ClosedLoopIsStableAcrossSpeeds) {
  LQRLateral lqr(0.02);
  for (double v : {2.0, 8.0, 15.0, 25.0}) {
    const double dt = 0.02, L = 2.8;
    Eigen::Matrix2d A;
    A << 1.0, v * dt, 0.0, 1.0;
    const Eigen::Vector2d B(0.0, v * dt / L);
    const Eigen::Matrix2d Acl = A - B * lqr.gain(v, L);
    const Eigen::EigenSolver<Eigen::Matrix2d> es(Acl);
    for (int i = 0; i < 2; ++i) EXPECT_LT(std::abs(es.eigenvalues()(i)), 1.0) << "v=" << v;
  }
}

TEST(Vehicle, SteeringRateIsLimited) {
  BicycleModel car;
  VehicleState s;
  s.v = 5.0;
  car.step(s, 0.6, 0.0, 0.02);
  EXPECT_LE(s.steer, car.params().max_steer_rate * 0.02 + 1e-12);
}

TEST(TrackedPath, CrossTrackErrorSign) {
  const TrackedPath path = straight_path(5.0);
  EXPECT_GT(path.project(10.0, 0.7).cte, 0.0);
  EXPECT_LT(path.project(10.0, -0.7).cte, 0.0);
}
