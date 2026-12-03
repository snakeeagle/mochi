"""Stiffness evidence for the 9-DOF rotor + swing-bush model (deck slide, BDF).

Runs the production orbit at one speed with the BDF call intercepted, so the very same
right-hand side and initial state are reused for three checks:

1. the BDF step history over the whole run (``solution.t``);
2. the Jacobian eigenvalues at a state on the converged revolution (central differences);
3. the response to a velocity kick from that state, BDF on a log-spaced time axis, and a
   short explicit RK45 run from the same state to show where its step size is held.

Outputs a cache ``results/cache/integrator_stiffness/compressor_<rpm>rpm.npz``; the figures
and .dat files are written by ``scripts/make_bdf_stiffness_figures.py``.

Usage: PYTHONPATH=src python scripts/bdf_stiffness_compressor.py [rpm]
"""

from __future__ import annotations

import sys
import time
from dataclasses import replace
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import mochi.film9.dynamics as dynamics  # noqa: E402
from mochi.common.chamber import build_cycle_trace  # noqa: E402
from mochi.common.geometry import RotaryGeometry  # noqa: E402
from mochi.film9.io import PRODUCTION  # noqa: E402

CACHE = ROOT / "results" / "cache" / "integrator_stiffness"
_original_solve_ivp = dynamics.solve_ivp
_captured: dict[str, object] = {}


def _capturing_solve_ivp(fun, t_span, y0, **kwargs):
    """Run the production BDF call unchanged, but keep its RHS and a dense solution."""

    kwargs["dense_output"] = True
    solution = _original_solve_ivp(fun, t_span, y0, **kwargs)
    _captured.update(fun=fun, y0=np.asarray(y0, float), t_span=t_span, kwargs=kwargs, sol=solution)
    return solution


class _EvalCap(Exception):
    pass


def main(argv: list[str]) -> int:
    rpm = int(argv[0]) if argv else 1800
    geometry = replace(RotaryGeometry.default(), frequency_hz=rpm / 60.0)
    dynamics.solve_ivp = _capturing_solve_ivp
    started = time.perf_counter()
    dynamics.integrate_rotor_bush_orbit(geometry, trace=build_cycle_trace(geometry), **PRODUCTION)
    print(f"orbit: {time.perf_counter() - started:.0f} s")
    dynamics.solve_ivp = _original_solve_ivp

    fun, sol, kwargs = _captured["fun"], _captured["sol"], _captured["kwargs"]
    t0, t1 = _captured["t_span"]
    period = 1.0 / geometry.frequency_hz
    atol = np.asarray(kwargs["atol"], float)
    rtol = float(kwargs["rtol"])
    print(f"BDF: {sol.t.size - 1} steps, nfev {sol.nfev}, njev {sol.njev}, nlu {sol.nlu}")

    # --- 2. Jacobian at the start of the final revolution ---
    t_star = t1 - period
    y_star = sol.sol(t_star)
    steps = np.empty(18)
    steps[[0, 1, 3, 4, 6, 7]] = 1.0e-10  # m
    steps[[2, 5, 8]] = 1.0e-8  # rad
    steps[[9, 10, 12, 13, 15, 16]] = 1.0e-7  # m/s
    steps[[11, 14, 17]] = 1.0e-5  # rad/s
    jac = np.empty((18, 18))
    for j in range(18):
        up, dn = y_star.copy(), y_star.copy()
        up[j] += steps[j]
        dn[j] -= steps[j]
        jac[:, j] = (np.asarray(fun(t_star, up)) - np.asarray(fun(t_star, dn))) / (2.0 * steps[j])
    eig = np.linalg.eigvals(jac)
    print("eigenvalues (sorted by |Re|):")
    for lam in sorted(eig, key=lambda z: -abs(z.real)):
        print(f"  {lam.real:+.3e} {lam.imag:+.3e}j")

    # --- 3a. Velocity kick, BDF on a log time axis ---
    kick = np.zeros(18)
    kick[[9, 10, 12, 13, 15, 16]] = 1.0e-3  # m/s on e_c and both pieces
    kick[[11, 14, 17]] = 1.0e-1  # rad/s on the three attitudes
    t_log = t_star + np.concatenate(([0.0], np.logspace(-10, np.log10(period), 400)))
    started = time.perf_counter()
    base = _original_solve_ivp(
        fun, (t_star, t_log[-1]), y_star, method="BDF", t_eval=t_log, rtol=rtol, atol=atol
    )
    kicked = _original_solve_ivp(
        fun, (t_star, t_log[-1]), y_star + kick, method="BDF", t_eval=t_log, rtol=rtol, atol=atol
    )
    print(
        f"kick runs: {time.perf_counter() - started:.0f} s, "
        f"BDF steps {kicked.t.size} / nfev {kicked.nfev}"
    )

    # --- 3b. Explicit RK45 from the same state, capped ---
    rk_span = 2.0e-4
    cap = 6000
    count = [0]
    refused = [0]

    def capped(t, y):
        # A trial stage that throws a piece out of its groove is refused by the model; hand
        # RK45 a NaN instead so it rejects the step and shrinks it, as it would on a large error.
        count[0] += 1
        if count[0] > cap:
            raise _EvalCap
        try:
            return fun(t, y)
        except ValueError:
            refused[0] += 1
            return np.full(18, np.nan)

    rk_times: list[float] = [t_star]
    rk_states: list[np.ndarray] = [y_star.copy()]
    rk_failure = ""
    started = time.perf_counter()
    try:
        from scipy.integrate import RK45

        solver = RK45(capped, t_star, y_star, t_star + rk_span, rtol=rtol, atol=atol)
        while solver.status == "running":
            solver.step()
            rk_times.append(solver.t)
            rk_states.append(solver.y.copy())
        rk_done = True
    except _EvalCap:
        rk_done = False
        rk_failure = f"evaluation cap {cap}"
    except ValueError as exc:  # the model refuses a state with a piece out of its groove
        rk_done = False
        rk_failure = str(exc)
    print(
        f"RK45: {len(rk_times) - 1} steps, {count[0]} evals, "
        f"reached {rk_times[-1] - t_star:.3e} s ({'done' if rk_done else 'capped'}), "
        f"{time.perf_counter() - started:.0f} s; refused stages {refused[0]}; {rk_failure}"
    )

    # BDF over the same window from the same state, for a like-for-like step count.
    bdf_win = _original_solve_ivp(
        fun,
        (t_star, t_star + rk_span),
        y_star,
        method="BDF",
        rtol=rtol,
        atol=atol,
        dense_output=True,
    )
    print(f"BDF window: {bdf_win.t.size - 1} steps, nfev {bdf_win.nfev}")

    CACHE.mkdir(parents=True, exist_ok=True)
    np.savez(
        CACHE / f"compressor_{rpm}rpm.npz",
        rpm=rpm,
        period=period,
        t_start=t0,
        bdf_steps_t=sol.t,
        bdf_nfev=sol.nfev,
        rev_t=np.linspace(t_star, t1, 721),
        rev_y=sol.sol(np.linspace(t_star, t1, 721)),
        jac=jac,
        eig=eig,
        kick=kick,
        kick_t=t_log - t_star,
        kick_base=base.y,
        kick_y=kicked.y,
        rk_t=np.asarray(rk_times) - t_star,
        rk_y=np.asarray(rk_states).T,
        rk_failure=rk_failure,
        rk_done=rk_done,
        rk_evals=count[0],
        rk_span=rk_span,
        bdf_win_t=bdf_win.t - t_star,
        bdf_win_nfev=bdf_win.nfev,
        bdf_win_y=bdf_win.y,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
