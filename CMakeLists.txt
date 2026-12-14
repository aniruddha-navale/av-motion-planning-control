cmake_minimum_required(VERSION 3.16)
project(av_motion_planning_control LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

find_package(Eigen3 3.3 REQUIRED NO_MODULE)

add_library(planning
  src/spline.cpp
  src/polynomials.cpp
  src/frenet_planner.cpp
  src/vehicle.cpp
  src/controllers.cpp)
target_include_directories(planning PUBLIC include)
target_link_libraries(planning PUBLIC Eigen3::Eigen)
target_compile_options(planning PRIVATE -Wall -Wextra -Wpedantic)

add_executable(simulate apps/simulate.cpp)
target_link_libraries(simulate PRIVATE planning)

option(BUILD_TESTING "Build unit tests" ON)
if(BUILD_TESTING)
  enable_testing()
  find_package(GTest REQUIRED)
  add_executable(unit_tests tests/test_spline.cpp tests/test_planner.cpp tests/test_controllers.cpp)
  target_link_libraries(unit_tests PRIVATE planning GTest::gtest_main)
  target_compile_definitions(unit_tests PRIVATE TRACK_CSV="${CMAKE_CURRENT_SOURCE_DIR}/data/track.csv")
  include(GoogleTest)
  gtest_discover_tests(unit_tests)
endif()
