"""Make the README figures from the CSV files written by `simulate` and `mpc_tracking.py`.

Usage: python scripts/plot_results.py [results_dir] [docs_dir]
"""
import csv
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


def read(path):
    with open(path) as f:
        rows = list(csv.DictReader(f))
    return {k: [float(r[k]) for r in rows] for k in rows[0]}


def main(res: str, docs: str) -> None:
    os.makedirs(docs, exist_ok=True)
    track = read("data/track.csv")

    # 1. Cross-track error along the lap at 15 m/s for every controller.
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13, 5), gridspec_kw={"width_ratios": [1, 1.4]})
    ax1.plot(track["x"], track["y"], "o", color="0.6", ms=4, label="waypoints")
    names = [("pure_pursuit", "Pure Pursuit"), ("stanley", "Stanley"), ("lqr", "LQR"), ("mpc", "MPC (OSQP)")]
    for key, label in names:
        p = os.path.join(res, f"tracking_{key}_15.csv")
        if not os.path.exists(p):
            continue
        d = read(p)
        ax1.plot(d["x"], d["y"], lw=1.2, label=label)
        ax2.plot(d["t"], [100 * c for c in d["cte"]], lw=1.0, label=label)
    ax1.set_aspect("equal")
    ax1.set_title("Test track, v_max = 15 m/s")
    ax1.set_xlabel("x [m]")
    ax1.set_ylabel("y [m]")
    ax1.legend(fontsize=8)
    ax2.set_title("Cross-track error")
    ax2.set_xlabel("time [s]")
    ax2.set_ylabel("CTE [cm]")
    ax2.set_ylim(-25, 25)
    ax2.grid(alpha=0.3)
    ax2.legend(fontsize=8, ncol=4)
    fig.tight_layout()
    fig.savefig(os.path.join(docs, "tracking.png"), dpi=120)

    # 2. Planner in the loop.
    d = read(os.path.join(res, "planner_run.csv"))
    fig, ax = plt.subplots(figsize=(10, 7))
    import numpy as np
    from scipy.interpolate import CubicSpline
    wx, wy = np.array(track["x"]), np.array(track["y"])
    sk = np.concatenate([[0.0], np.cumsum(np.hypot(np.diff(wx), np.diff(wy)))])
    ss = np.linspace(0, sk[-1], 800)
    ax.plot(CubicSpline(sk, wx, bc_type="natural")(ss), CubicSpline(sk, wy, bc_type="natural")(ss),
            "--", color="0.6", lw=1, label="reference line (lane centre)")
    sc = ax.scatter(d["x"], d["y"], c=d["v"], s=3, cmap="viridis", label="ego path")
    plt.colorbar(sc, ax=ax, label="ego speed [m/s]")
    colors = ["tab:red", "tab:orange", "tab:purple"]
    labels = ["parked car", "parked car (half in lane)", "slow vehicle 4 m/s"]
    for k in range(3):
        xs, ys = d[f"obs{k + 1}x"], d[f"obs{k + 1}y"]
        ax.plot(xs[::25], ys[::25], "o", color=colors[k], ms=5, alpha=0.6, label=labels[k])
    snap = os.path.join(res, "planner_snapshot.csv")
    if os.path.exists(snap):
        s = read(snap)
        ax.plot(s["x"], s["y"], color="black", lw=2, label="one planned trajectory (5 s)")
    ax.set_aspect("equal")
    ax.set_xlabel("x [m]")
    ax.set_ylabel("y [m]")
    ax.set_title("Frenet planner + LQR: overtaking parked cars and a slower vehicle")
    ax.legend(fontsize=8, loc="lower left")
    fig.tight_layout()
    fig.savefig(os.path.join(docs, "planner.png"), dpi=120)
    print("saved figures to", docs)


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "build/out", sys.argv[2] if len(sys.argv) > 2 else "docs")
