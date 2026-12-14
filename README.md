# Motion Planning and Vehicle Control for Automated Driving

A C++17 planning and control stack with a Python MPC, tested in closed loop on a curvy test track:

* **Frenet-frame optimal trajectory planner** (Werling et al., ICRA 2010): samples quintic lateral
  and quartic longitudinal polynomials, rejects candidates that break speed, acceleration,
  curvature or collision constraints and picks the minimum-jerk, minimum-deviation trajectory.
  Replans at 10 Hz with trajectory stitching.
* **Four path-tracking controllers** on the same vehicle model: Pure Pursuit, Stanley, a discrete
  **LQR** with curvature feed-forward, and a **linear MPC** with steering and steering-rate
  constraints solved by **OSQP**.
* **Kinematic bicycle model** with a realistic steering actuator (first-order lag and rate limit),
  a curvature-limited speed profile and a PI speed controller.

![planner](docs/planner.png)

## Results

### Path tracking (test track, 359 m, lateral acceleration target 3 m/s^2)

Car starts 0.5 m off the line; errors are measured after the first 5 s.

| Controller | v_max | RMS cross-track error | Max cross-track error | Lap time |
|---|---|---|---|---|
| Pure Pursuit | 8 m/s | 2.3 cm | 7.7 cm | 46.5 s |
| Stanley | 8 m/s | 7.4 cm | 12.2 cm | 46.4 s |
| LQR | 8 m/s | 1.2 cm | 3.1 cm | 46.5 s |
| **MPC (OSQP)** | 8 m/s | **0.8 cm** | **1.4 cm** | 46.5 s |
| Pure Pursuit | 15 m/s | 3.2 cm | 9.9 cm | 33.8 s |
| Stanley | 15 m/s | 6.6 cm | 10.4 cm | 33.7 s |
| LQR | 15 m/s | 1.6 cm | 3.8 cm | 33.8 s |
| **MPC (OSQP)** | 15 m/s | **1.2 cm** | **2.3 cm** | 33.7 s |

MPC solves in **0.7 ms on average (2.8 ms worst case)** per 50 Hz control step. It is the most
accurate because it sees the curvature over a 1.25 s horizon and plans within the steering-rate
limit, instead of commanding rates the actuator cannot deliver.

![tracking](docs/tracking.png)

### Planning in the loop

Frenet planner + LQR around two parked cars (one fully in the lane, one half in it) and a vehicle
driving at 4 m/s that has to be overtaken in a curve:

| Metric | Value |
|---|---|
| Collisions | **0** |
| Minimum clearance between footprint circles | 0.33 m |
| Mean speed (target 11 m/s) | 10.2 m/s |
| Candidates evaluated per cycle | 750 |
| Planning time per cycle | **2.1 ms mean, about 6 ms max** (one CPU core) |
| Cycles without a feasible trajectory | 5 of 352 (the car keeps following the previous plan) |

Two design decisions made the difference here:

* **Lane-following obstacle prediction.** With constant-velocity prediction the slow car was
  predicted to drive straight off the curve into the overtaking lane, which blocked every
  candidate. Predicting along the lane cut planning failures from 31 to 5 cycles.
* **Sampling target speeds down to standstill**, so the planner can follow a slower vehicle when
  overtaking is not yet possible, instead of failing.

## Build and run

```bash
sudo apt install libeigen3-dev libgtest-dev cmake g++
pip install -r requirements.txt

cmake -S . -B build && cmake --build build -j
ctest --test-dir build --output-on-failure        # 17 C++ unit tests
python -m pytest tests/python                     # 3 MPC tests

mkdir -p build/out
./build/simulate data/track.csv build/out          # tracking comparison + planner run
python scripts/mpc_tracking.py data/track.csv build/out
python scripts/plot_results.py build/out docs
```

## Layout

```
include/planning/   spline, polynomials, Frenet planner, vehicle model, controllers
src/                implementation
apps/simulate.cpp   closed-loop experiments
scripts/            MPC with OSQP, plotting
tests/              GoogleTest (C++) and pytest (MPC)
data/track.csv      test track waypoints
```

## Implementation notes

* **Reference line.** Natural cubic splines in x(s) and y(s) give a smooth lane centre with
  analytic heading and curvature; projection uses a coarse search plus Newton refinement.
* **LQR.** Error state `[e_y, e_psi]`, discretised at 50 Hz, gain from the discrete algebraic
  Riccati equation for the current speed. Curvature feed-forward is taken 0.15 s ahead to
  compensate the steering lag. The weights were chosen so the loop stays stable from a 1.5 m offset
  at 5 to 20 m/s (unit tested); a more aggressive gain diverged with the actuator limits.
* **MPC.** Same error model, 25 steps of 0.05 s, steering bounds and steering-rate bounds as hard
  constraints, quadratic cost on errors, steering deviation from feed-forward and steering rate.
* **Speed control** is a simple PI without acceleration feed-forward, so at 15 m/s the car enters
  curves slightly fast (peak lateral acceleration about 4.2 m/s^2 instead of 3).

## Next steps

* Dynamic bicycle model with tyre slip for higher speeds, and an MPC on that model.
* Lattice or optimisation-based planner (e.g. iLQR) and comparison against Frenet sampling.
* ROS 2 nodes for planner and controller, tested in CARLA or on a scale vehicle.

## License

MIT
