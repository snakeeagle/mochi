"""Compare a fixed-step RK4 run against BDF on the same right-hand side, and export it.

Reads the ``.npz`` files written by ``explicit_integrator_study.py`` (RK4) and the BDF
reference run, both sampled on the same crank-angle grid, and writes:

    results/data/integrator/<model>_bdf_vs_rk4.dat   Tecplot: every state, both integrators
    results/integrator/<model>_*.png                 one plot per file

Usage::

    python scripts/compare_integrators.py prod
    python scripts/compare_integrators.py rig
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from mochi.film9.io import point_zone, write_dat  # noqa: E402

DATA = ROOT / "results" / "data" / "integrator"
FIGS = ROOT / "results" / "integrator"

#: (column name, state index, scale to report units, unit) -- Tecplot names stay ASCII.
POSITIONS = (
    ("e_jx_um", 0, 1e6, "um"),
    ("e_jy_um", 1, 1e6, "um"),
    ("dphi_r_deg", 2, 180 / np.pi, "deg"),
    ("x_in_um", 3, 1e6, "um"),
    ("y_in_um", 4, 1e6, "um"),
    ("phi_in_deg", 5, 180 / np.pi, "deg"),
    ("x_out_um", 6, 1e6, "um"),
    ("y_out_um", 7, 1e6, "um"),
    ("phi_out_deg", 8, 180 / np.pi, "deg"),
)


def load_pair(model: str, rk4_tag: str, bdf_name: str, rev_index: int | None):
    rk = np.load(DATA / f"{model}_{rk4_tag}.npz")
    bdf = np.load(DATA / bdf_name)
    t_rk, y_rk = rk["t"], rk["y"]
    t_b, y_b = bdf["t"], bdf["y"]
    # Put BDF on the RK4 grid (BDF was sampled by dense output on a 0.25 deg grid).
    y_b_on = np.vstack([np.interp(t_rk, t_b, y_b[i], left=np.nan, right=np.nan) for i in range(18)])
    omega = float(rk["omega"])
    return t_rk, y_rk, y_b_on, omega, rk


def main(argv=None) -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("model", choices=("prod", "rig"))
    parser.add_argument("--rk4-tag", default=None)
    parser.add_argument("--bdf", default=None)
    args = parser.parse_args(argv)
    tag = args.rk4_tag or "rk4"
    bdf_name = args.bdf or f"{args.model}_bdf.npz"
    t, y_rk, y_b, omega, rk = load_pair(args.model, tag, bdf_name, None)
    theta = np.degrees(omega * t)
    valid = np.all(np.isfinite(y_rk), axis=0) & np.all(np.isfinite(y_b), axis=0)
    print(
        f"{args.model}: RK4 dt {float(rk['dt']):.3g} s, status {rk['status']}, "
        f"{valid.sum()} common samples, theta {theta[valid][0]:.2f}..{theta[valid][-1]:.2f}"
    )
    print(f"{'state':<14}{'max|BDF-RK4|':>14}{'RMS diff':>12}{'BDF range':>14}  unit")
    rows = []
    for name, i, scale, unit in POSITIONS:
        d = (y_rk[i] - y_b[i])[valid] * scale
        span = np.ptp(y_b[i][valid] * scale)
        rows.append((name, np.abs(d).max(), np.sqrt(np.mean(d * d)), span, unit))
        print(
            f"{name:<14}{np.abs(d).max():14.5g}{np.sqrt(np.mean(d * d)):12.4g}{span:14.5g}  {unit}"
        )

    DATA.mkdir(parents=True, exist_ok=True)
    cols = [theta[valid]]
    names = ["theta_deg"]
    for name, i, scale, _ in POSITIONS:
        cols += [y_b[i][valid] * scale, y_rk[i][valid] * scale, (y_rk[i] - y_b[i])[valid] * scale]
        names += [f"{name}_bdf", f"{name}_rk4", f"{name}_diff"]
    write_dat(
        DATA / f"{args.model}_bdf_vs_rk4.dat",
        names,
        [point_zone(f"{args.model}: BDF vs RK4 dt={float(rk['dt']):.3g} s", cols)],
        title=f"{args.model} 9-DOF states, BDF (scipy, rtol 1e-5) vs fixed-step RK4",
    )
    print(f"wrote {DATA / f'{args.model}_bdf_vs_rk4.dat'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
