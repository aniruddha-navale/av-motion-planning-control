import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "scripts"))
import mpc_tracking as m  # noqa: E402


def test_mpc_removes_offset_on_straight_road():
    path = m.Path(np.array([0.0, 50.0, 100.0, 150.0, 200.0]), np.zeros(5), v_max=10.0)
    s = m.State(0.0, 1.5, 0.0, 10.0)
    mpc = m.LateralMPC()
    hint = 0
    for _ in range(600):
        hint, cte = path.project(s.x, s.y, hint)
        steer = mpc.control(cte, m.wrap(s.yaw - path.yaw[hint]), s.v, path.kappa[hint:hint + 25])
        m.step(s, steer, 0.0)
    _, cte = path.project(s.x, s.y)
    assert abs(cte) < 0.05
    assert abs(s.yaw) < 0.02


def test_mpc_respects_steering_rate_limit():
    mpc = m.LateralMPC()
    prev = 0.0
    for e_y in (2.0, 2.0, 2.0, -2.0):
        u = mpc.control(e_y, 0.0, 10.0, np.zeros(25))
        assert abs(u - prev) <= m.MAX_STEER_RATE * mpc.dt + 1e-4
        assert abs(u) <= m.MAX_STEER + 1e-6
        prev = u


def test_track_lap_is_accurate():
    wx, wy = m.load_track(os.path.join(os.path.dirname(__file__), "..", "..", "data", "track.csv"))
    rms, max_cte, lap, _, _ = m.run(m.Path(wx, wy, v_max=8.0), 8.0)
    assert rms < 0.03
    assert max_cte < 0.1
    assert math.isfinite(lap)
