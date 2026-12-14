"""Linear MPC path tracking with steering angle and steering-rate constraints, solved with OSQP.

Same kinematic bicycle, actuator model, speed profile and test track as the C++ experiments, so
the numbers are directly comparable with Pure Pursuit, Stanley and LQR.

Usage: python scripts/mpc_tracking.py [data/track.csv] [out_dir]
"""
from __future__ import annotations

import csv
import math
import sys
import time
from dataclasses import dataclass

import numpy as np
import osqp
import scipy.sparse as sp
from scipy.interpolate import CubicSpline

WHEELBASE = 2.8
MAX_STEER = 0.6
MAX_STEER_RATE = 0.7
STEER_TAU = 0.08
DT = 0.02


def wrap(a: float) -> float:
    return math.atan2(math.sin(a), math.cos(a))


class Path:
    """Dense reference path with yaw, curvature and a curvature-limited speed profile."""

    def __init__(self, wx, wy, ds=0.2, a_lat_max=3.0, v_max=15.0):
        s_knots = np.concatenate([[0.0], np.cumsum(np.hypot(np.diff(wx), np.diff(wy)))])
        sx = CubicSpline(s_knots, wx, bc_type="natural")
        sy = CubicSpline(s_knots, wy, bc_type="natural")
        self.s = np.arange(0.0, s_knots[-1], ds)
        self.x, self.y = sx(self.s), sy(self.s)
        dx, dy, ddx, ddy = sx(self.s, 1), sy(self.s, 1), sx(self.s, 2), sy(self.s, 2)
        self.yaw = np.arctan2(dy, dx)
        self.kappa = (dx * ddy - ddx * dy) / np.power(dx * dx + dy * dy, 1.5)
        v = np.minimum(v_max, np.sqrt(a_lat_max / np.maximum(np.abs(self.kappa), 1e-4)))
        for i in range(len(v) - 2, -1, -1):  # brake before curves
            v[i] = min(v[i], math.sqrt(v[i + 1] ** 2 + 2 * 3.0 * ds))
        for i in range(1, len(v)):  # acceleration limit
            v[i] = min(v[i], math.sqrt(v[i - 1] ** 2 + 2 * 2.0 * ds))
        self.v = v
        self.ds = ds
        self.length = self.s[-1]

    def project(self, x, y, hint=None):
        lo, hi = (0, len(self.s)) if hint is None else (max(0, hint - 50), min(len(self.s), hint + 200))
        i = lo + int(np.argmin((self.x[lo:hi] - x) ** 2 + (self.y[lo:hi] - y) ** 2))
        cte = -(x - self.x[i]) * math.sin(self.yaw[i]) + (y - self.y[i]) * math.cos(self.yaw[i])
        return i, cte


@dataclass
class State:
    x: float
    y: float
    yaw: float
    v: float
    steer: float = 0.0


def step(s: State, steer_cmd: float, accel: float, dt: float = DT) -> None:
    steer_cmd = float(np.clip(steer_cmd, -MAX_STEER, MAX_STEER))
    d = (steer_cmd - s.steer) * min(1.0, dt / STEER_TAU)
    d = float(np.clip(d, -MAX_STEER_RATE * dt, MAX_STEER_RATE * dt))
    s.steer = float(np.clip(s.steer + d, -MAX_STEER, MAX_STEER))
    a = float(np.clip(accel, -6.0, 3.0))
    s.x += s.v * math.cos(s.yaw) * dt
    s.y += s.v * math.sin(s.yaw) * dt
    s.yaw = wrap(s.yaw + s.v / WHEELBASE * math.tan(s.steer) * dt)
    s.v = max(0.0, s.v + a * dt)


class LateralMPC:
    """min sum q_y e_y^2 + q_psi e_psi^2 + r (d - d_ff)^2 + r_d (d_k - d_{k-1})^2
    s.t. kinematic error dynamics, |d| <= max steer, |d_k - d_{k-1}| <= rate * dt."""

    def __init__(self, horizon=25, dt=0.05, q_y=1.0, q_psi=1.0, r=1.0, r_d=20.0):
        self.N, self.dt = horizon, dt
        self.q_y, self.q_psi, self.r, self.r_d = q_y, q_psi, r, r_d
        self.prev = 0.0
        self.solve_ms: list[float] = []

    def control(self, e_y, e_psi, v, kappas):
        N, dt, L = self.N, self.dt, WHEELBASE
        v = max(v, 1.0)
        nx, nu = 2 * (N + 1), N
        ff = np.arctan(L * np.asarray(kappas[:N]))
        gain = v * dt / L * (1.0 + (L * np.asarray(kappas[:N])) ** 2)  # d tan(d)/dd at d_ff

        # Cost: variables z = [x_0..x_N, u_0..u_{N-1}]
        P_diag = np.concatenate([np.tile([self.q_y, self.q_psi], N + 1), np.full(nu, self.r)])
        D = sp.diags([np.ones(nu), -np.ones(nu - 1)], [0, -1], shape=(nu, nu)).tocsc()
        P_u = sp.diags(np.full(nu, self.r)) + self.r_d * (D.T @ D)
        P = sp.block_diag([sp.diags(P_diag[:nx]), P_u]).tocsc()
        q = np.concatenate([np.zeros(nx), -self.r * ff])
        q[nx] -= self.r_d * self.prev  # (u_0 - u_prev)^2 term

        # Dynamics: x_{k+1} = A x_k + B_k (u_k - ff_k)
        rows, cols, vals = [], [], []
        l_eq = np.zeros(nx)
        l_eq[0], l_eq[1] = e_y, e_psi
        for i in range(2):
            rows.append(i); cols.append(i); vals.append(1.0)
        for k in range(N):
            r0 = 2 * (k + 1)
            # e_y: x_{k+1,0} - x_{k,0} - v dt x_{k,1} = 0
            rows += [r0, r0, r0]; cols += [r0, 2 * k, 2 * k + 1]; vals += [1.0, -1.0, -v * dt]
            # e_psi: x_{k+1,1} - x_{k,1} - g_k u_k = -g_k ff_k
            rows += [r0 + 1, r0 + 1, r0 + 1]; cols += [r0 + 1, 2 * k + 1, nx + k]; vals += [1.0, -1.0, -gain[k]]
            l_eq[r0 + 1] = -gain[k] * ff[k]
        A_eq = sp.csc_matrix((vals, (rows, cols)), shape=(nx, nx + nu))

        # Steering bounds and rate bounds (the first rate row is relative to the last command).
        A_u = sp.hstack([sp.csc_matrix((nu, nx)), sp.eye(nu)])
        A_du = sp.hstack([sp.csc_matrix((nu, nx)), D])
        rate = MAX_STEER_RATE * dt
        l_du = np.full(nu, -rate); u_du = np.full(nu, rate)
        l_du[0] += self.prev; u_du[0] += self.prev
        A = sp.vstack([A_eq, A_u, A_du]).tocsc()
        lo = np.concatenate([l_eq, np.full(nu, -MAX_STEER), l_du])
        hi = np.concatenate([l_eq, np.full(nu, MAX_STEER), u_du])

        t0 = time.perf_counter()
        prob = osqp.OSQP()
        prob.setup(P, q, A, lo, hi, verbose=False, eps_abs=1e-5, eps_rel=1e-5, polishing=True)
        res = prob.solve(raise_error=False)
        self.solve_ms.append(1000 * (time.perf_counter() - t0))
        u = res.x[nx] if res.x is not None and res.info.status_val in (1, 2) else ff[0]
        self.prev = float(u)
        return self.prev


def run(path: Path, v_max: float, out_csv: str | None = None):
    s = State(path.x[0], path.y[0] + 0.5, path.yaw[0], 0.0)
    mpc = LateralMPC()
    integ, hint, t = 0.0, 0, 0.0
    sq, n, max_cte = 0.0, 0, 0.0
    rows = []
    while t < 120.0:
        hint, cte = path.project(s.x, s.y, hint)
        if path.s[hint] >= path.length - 1.0:
            break
        if t > 5.0:
            sq += cte * cte; n += 1; max_cte = max(max_cte, abs(cte))
        e_psi = wrap(s.yaw - path.yaw[hint])
        # curvature sampled along the horizon at the distance the car will travel
        idx = [min(len(path.s) - 1, hint + int(k * mpc.dt * max(s.v, 1.0) / path.ds)) for k in range(mpc.N)]
        steer = mpc.control(cte, e_psi, s.v, path.kappa[idx])
        v_ref = min(path.v[hint], v_max)
        e_v = v_ref - s.v
        accel = 1.2 * e_v + 0.15 * integ
        if abs(accel) < 3.0:
            integ += e_v * DT
        step(s, steer, accel)
        rows.append((t, s.x, s.y, s.v, cte))
        t += DT
    if out_csv:
        with open(out_csv, "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["t", "x", "y", "v", "cte"])
            w.writerows(rows)
    rms = math.sqrt(sq / max(n, 1))
    return rms, max_cte, t, float(np.mean(mpc.solve_ms)), float(np.max(mpc.solve_ms))


def load_track(path_csv: str):
    with open(path_csv) as f:
        rd = csv.DictReader(f)
        pts = [(float(r["x"]), float(r["y"])) for r in rd]
    return np.array([p[0] for p in pts]), np.array([p[1] for p in pts])


def main():
    track = sys.argv[1] if len(sys.argv) > 1 else "data/track.csv"
    out = sys.argv[2] if len(sys.argv) > 2 else "."
    wx, wy = load_track(track)
    print("Linear MPC (OSQP), horizon 25 x 0.05 s, steering and steering-rate constraints")
    print(f"  {'v_max':>6} {'RMS CTE':>9} {'max CTE':>9} {'lap time':>9} {'solve mean':>11} {'solve max':>10}")
    for v_max in (8.0, 15.0):
        path = Path(wx, wy, v_max=v_max)
        rms, mx, lap, ms_mean, ms_max = run(path, v_max, f"{out}/tracking_mpc_{int(v_max)}.csv")
        print(f"  {v_max:4.0f}m/s {rms:8.3f}m {mx:8.3f}m {lap:8.1f}s {ms_mean:9.2f}ms {ms_max:8.2f}ms")


if __name__ == "__main__":
    main()
