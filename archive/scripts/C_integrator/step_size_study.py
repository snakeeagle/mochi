"""Where the BDF integrator spends its steps over a crank revolution.

``integrate_rotor_bush_orbit`` hands ``solve_ivp`` a ``t_eval`` grid, so the steps it actually
took are never seen. This drives the same 18-state right-hand side through SciPy's ``BDF``
stepper by hand -- same tolerances, same initial state, same revolutions -- and records every
accepted step: its time, size, order, and how many RHS evaluations / Jacobian rebuilds / LU
factorisations it cost. The last revolution is then binned by crank angle.

Output::

    results/data/orbit/bdf_steps.dat           one row per accepted step (last revolution)
    results/data/orbit/bdf_steps_by_angle.dat   2 deg bins: steps, min/median dt, RHS calls
    results/orbit/bdf_step_size_vs_crank.png    dt against crank angle
    results/orbit/bdf_steps_per_degree.png      steps per 2 deg bin

Usage::

    python scripts/step_size_study.py [--revolutions 4] [--rtol 1e-5]
"""

from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import mochi.film9.dynamics as rbd  # noqa: E402
from mochi.common.chamber import build_cycle_trace  # noqa: E402
from mochi.common.geometry import RotaryGeometry  # noqa: E402
from mochi.film9.io import (  # noqa: E402
    PRODUCTION,
    physics_fingerprint,
    point_zone,
    write_dat,
)

DAT_DIR = ROOT / "results" / "data" / "orbit"
FIG_DIR = ROOT / "results" / "orbit"


class StepRecorder:
    """Stand-in for ``solve_ivp`` that steps SciPy's BDF by hand and keeps every step."""

    def __init__(self) -> None:
        self.t: list[float] = []
        self.h: list[float] = []
        self.order: list[int] = []
        self.nfev: list[int] = []
        self.njev: list[int] = []
        self.nlu: list[int] = []

    def __call__(self, fun, t_span, y0, *, method, t_eval, rtol, atol):
        from scipy.integrate import BDF

        assert method == "BDF"
        solver = BDF(fun, t_span[0], y0, t_span[1], rtol=rtol, atol=atol)
        t_eval = np.asarray(t_eval)
        y_out = np.empty((len(y0), t_eval.size))
        next_out = 0
        t_prev = solver.t
        while solver.status == "running":
            message = solver.step()
            if message is not None:
                raise RuntimeError(message)
            self.t.append(solver.t)
            self.h.append(solver.t - t_prev)
            self.order.append(int(solver.order))
            self.nfev.append(solver.nfev)
            self.njev.append(solver.njev)
            self.nlu.append(solver.nlu)
            dense = None
            while next_out < t_eval.size and t_eval[next_out] <= solver.t:
                dense = solver.dense_output() if dense is None else dense
                y_out[:, next_out] = dense(t_eval[next_out])
                next_out += 1
            t_prev = solver.t

        class Result:
            success = True
            message = ""
            t = t_eval
            y = y_out

        return Result()


def main(argv=None) -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--revolutions", type=int, default=PRODUCTION["revolutions"])
    parser.add_argument("--rtol", type=float, default=1.0e-5)
    parser.add_argument("--velocity-atol", type=float, default=1.0e-6)
    args = parser.parse_args(argv)

    geometry = RotaryGeometry.default()
    recorder = StepRecorder()
    rbd.solve_ivp = recorder  # the module looked the name up at import; rebind it
    print(f"physics {physics_fingerprint()}; stepping BDF by hand ...", flush=True)
    t0 = time.perf_counter()
    orbit = rbd.integrate_rotor_bush_orbit(
        geometry,
        trace=build_cycle_trace(geometry),
        **{**PRODUCTION, "revolutions": args.revolutions},
        rtol=args.rtol,
        velocity_atol=args.velocity_atol,
    )
    wall = time.perf_counter() - t0

    omega = geometry.angular_speed_rad_s
    period = 1.0 / geometry.frequency_hz
    t = np.array(recorder.t)
    h = np.array(recorder.h)
    order = np.array(recorder.order)
    nfev = np.diff(np.concatenate([[0], recorder.nfev]))
    njev = np.diff(np.concatenate([[0], recorder.njev]))
    nlu = np.diff(np.concatenate([[0], recorder.nlu]))
    last = t > t[-1] - period
    theta = np.degrees(omega * t[last]) % 360.0

    print(f"  wall {wall:.0f} s, {t.size} accepted steps over {args.revolutions} rev "
          f"({last.sum()} in the last), RHS calls {recorder.nfev[-1]}, "
          f"Jacobians {recorder.njev[-1]}, LU {recorder.nlu[-1]}")
    hl = h[last]
    print(f"  last revolution: dt min {hl.min()*1e6:.3f} us, median {np.median(hl)*1e6:.1f} us, "
          f"max {hl.max()*1e6:.1f} us; orders used: "
          + ", ".join(f"{k}:{np.mean(order[last]==k)*100:.0f}%" for k in range(1, 6)))
    print(f"  RHS calls per accepted step (last rev): mean {nfev[last].mean():.2f}; "
          f"Jacobian rebuilds {njev[last].sum()}, LU {nlu[last].sum()}")

    edges = np.arange(0.0, 362.0, 2.0)
    idx = np.digitize(theta, edges) - 1
    rows = []
    for b in range(edges.size - 1):
        m = idx == b
        rows.append((
            edges[b] + 1.0, m.sum(),
            hl[m].min() * 1e6 if m.any() else np.nan,
            np.median(hl[m]) * 1e6 if m.any() else np.nan,
            nfev[last][m].sum(), njev[last][m].sum(),
            np.median(order[last][m]) if m.any() else np.nan,
        ))
    bins = np.array(rows)
    dense = bins[np.argsort(-bins[:, 1])][:8]
    print("  busiest 2-deg bins (theta, steps, min dt us, RHS calls, Jacobians):")
    for r in dense:
        print(f"    {r[0]:5.0f}  {int(r[1]):4d}  {r[2]:8.3f}  {int(r[4]):4d}  {int(r[5]):3d}")

    sep_out = np.array(orbit.out_curved_separation_m)
    sep_in = np.array(orbit.in_curved_separation_m)
    ang = np.degrees(np.array(orbit.crank_angle_rad)) % 360.0
    closed = ang[sep_out <= 0.0]
    print(f"  OUT curved closed at theta {closed.min():.0f}..{closed.max():.0f} deg "
          f"({closed.size} of {ang.size} samples); IN min sep {sep_in.min()*1e6:.3f} um")

    DAT_DIR.mkdir(parents=True, exist_ok=True)
    write_dat(
        DAT_DIR / "bdf_steps.dat",
        ["theta_deg", "t_s", "dt_s", "order", "rhs_calls", "jacobians", "lu"],
        [point_zone("accepted BDF steps, last revolution",
                    [theta, t[last], hl, order[last], nfev[last], njev[last], nlu[last]])],
        title=f"BDF steps on the production orbit, rtol={args.rtol:g}, "
              f"velocity_atol={args.velocity_atol:g}",
    )
    write_dat(
        DAT_DIR / "bdf_steps_by_angle.dat",
        ["theta_deg", "steps", "dt_min_us", "dt_median_us", "rhs_calls", "jacobians",
         "order_median"],
        [point_zone("2 deg bins", [bins[:, k] for k in range(7)])],
        title="BDF step statistics per 2 deg of crank angle, last revolution",
    )

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    from mochi.film9.animation import _set_korean_font

    _set_korean_font()
    FIG_DIR.mkdir(parents=True, exist_ok=True)

    fig, ax = plt.subplots(figsize=(9.0, 5.0), dpi=130)
    ax.semilogy(theta, hl * 1e6, ".", ms=3, color="#1b2530", label="채택된 스텝 Δt")
    ax.axvspan(closed.min(), closed.max(), color="#e8752a", alpha=0.12, lw=0,
               label="OUT 곡면 닫힘 구간")
    for x, lab in ((91.0, "롤러 스윙 반전"), (271.0, None)):
        ax.axvline(x, color="#2166ac", ls="--", lw=1.0, label=lab)
    for x, lab in ((0.0, "조각 활주 반전 (TDC/BDC)"), (180.0, None)):
        ax.axvline(x, color="#5aae61", ls=":", lw=1.2, label=lab)
    from matplotlib.ticker import FuncFormatter, LogLocator

    ax.yaxis.set_major_locator(LogLocator(base=10.0))
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    ax.set_xlim(0, 360)
    ax.set_xticks(range(0, 361, 60))
    ax.set_xlabel("크랭크각 θ (deg)")
    ax.set_ylabel("Δt (µs, 로그)")
    ax.set_title(f"BDF 시간 스텝 — 마지막 회전, {last.sum()} 스텝 (rtol {args.rtol:g})",
                 fontsize=11, fontweight="bold")
    ax.grid(True, which="both", color="#eef0f3")
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.06), ncol=4, fontsize=8.5,
              framealpha=0.9)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "bdf_step_size_vs_crank.png")
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(9.0, 4.6), dpi=130)
    ax.bar(bins[:, 0], bins[:, 1], width=2.0, color="#4a5b6c")
    ax.axvspan(closed.min(), closed.max(), color="#e8752a", alpha=0.12, lw=0)
    ax.set_xlim(0, 360)
    ax.set_xticks(range(0, 361, 60))
    ax.set_xlabel("크랭크각 θ (deg)")
    ax.set_ylabel("2° 구간당 스텝 수")
    ax.set_title("스텝이 몰리는 곳 (음영 = OUT 곡면 닫힘)", fontsize=11, fontweight="bold")
    ax.grid(True, axis="y", color="#eef0f3")
    fig.tight_layout()
    fig.savefig(FIG_DIR / "bdf_steps_per_degree.png")
    plt.close(fig)
    print(f"wrote {DAT_DIR / 'bdf_steps.dat'}, {DAT_DIR / 'bdf_steps_by_angle.dat'} and figures")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
