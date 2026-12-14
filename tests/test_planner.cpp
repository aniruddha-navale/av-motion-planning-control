#include <gtest/gtest.h>

#include <cmath>

#include "planning/frenet_planner.hpp"

using namespace planning;

static Spline2D straight_road() { return Spline2D({0, 50, 100, 150, 200}, {0, 0, 0, 0, 0}); }

TEST(FrenetPlanner, KeepsLaneOnEmptyRoad) {
  const Spline2D road = straight_road();
  FrenetPlanner planner(road);
  Trajectory tr;
  ASSERT_TRUE(planner.plan({10.0, 10.0, 0.0, 0.0, 0.0, 0.0}, {}, tr));
  EXPECT_NEAR(tr.target_d, 0.0, 1e-9);
  for (double d : tr.d) EXPECT_NEAR(d, 0.0, 1e-6);
}

TEST(FrenetPlanner, ReturnsToLaneCentreFromOffset) {
  const Spline2D road = straight_road();
  FrenetPlanner planner(road);
  Trajectory tr;
  ASSERT_TRUE(planner.plan({10.0, 10.0, 0.0, 1.5, 0.0, 0.0}, {}, tr));
  EXPECT_LT(std::abs(tr.d.back()), std::abs(tr.d.front()));
}

TEST(FrenetPlanner, SwervesAroundObstacleInLaneWithClearance) {
  const Spline2D road = straight_road();
  FrenetPlanner planner(road);
  const Obstacle ob{40.0, 0.0, 0.0, 0.0, 1.2, {}, {}, 0.1};
  Trajectory tr;
  ASSERT_TRUE(planner.plan({10.0, 10.0, 0.0, 0.0, 0.0, 0.0}, {ob}, tr));
  EXPECT_GT(std::abs(tr.target_d), 1.0);
  const double need = planner.config().vehicle_radius + ob.radius + planner.config().safety_margin;
  for (size_t i = 0; i < tr.x.size(); ++i) {
    const double cx = tr.x[i] + planner.config().footprint_offset * std::cos(tr.yaw[i]);
    const double cy = tr.y[i] + planner.config().footprint_offset * std::sin(tr.yaw[i]);
    EXPECT_GE(std::hypot(cx - ob.x, cy - ob.y), need - 1e-9);
  }
  EXPECT_GT(planner.last_candidates(), planner.last_feasible());
}

TEST(FrenetPlanner, SlowsDownBehindSlowerVehicleWhenItCannotPass) {
  const Spline2D road = straight_road();
  PlannerConfig cfg;
  cfg.max_road_offset = 0.5;  // narrow corridor: overtaking is impossible
  FrenetPlanner planner(road, cfg);
  const Obstacle lead{30.0, 0.0, 4.0, 0.0, 1.2, {}, {}, 0.1};  // 4 m/s, 20 m ahead
  Trajectory tr;
  ASSERT_TRUE(planner.plan({10.0, 10.0, 0.0, 0.0, 0.0, 0.0}, {lead}, tr));
  EXPECT_LT(tr.target_speed, cfg.target_speed);
}

TEST(FrenetPlanner, UsesPredictedTrajectoryWhenGiven) {
  Obstacle ob{0.0, 0.0, 0.0, 0.0, 1.0, {0.0, 1.0, 2.0}, {5.0, 6.0, 7.0}, 0.1};
  double x, y;
  ob.at(0.1, x, y);
  EXPECT_DOUBLE_EQ(x, 1.0);
  EXPECT_DOUBLE_EQ(y, 6.0);
  ob.at(9.0, x, y);  // beyond the horizon: hold the last prediction
  EXPECT_DOUBLE_EQ(x, 2.0);
}

TEST(FrenetPlanner, FailsWhenRoadIsFullyBlocked) {
  const Spline2D road = straight_road();
  PlannerConfig cfg;
  cfg.min_T = cfg.max_T = 3.0;
  FrenetPlanner planner(road, cfg);
  std::vector<Obstacle> wall;
  for (double y = -4.0; y <= 4.0; y += 1.0) wall.push_back({22.0, y, 0.0, 0.0, 0.8, {}, {}, 0.1});
  Trajectory tr;
  EXPECT_FALSE(planner.plan({10.0, 10.0, 0.0, 0.0, 0.0, 0.0}, wall, tr));
}
