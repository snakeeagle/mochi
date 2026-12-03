"""Drive a model's own right-hand side with a fixed-step explicit Runge-Kutta scheme.

BDF (``ode15s``'s family) needs a finite-difference Jacobian and a Newton corrector; both
cost and both can stall. This integrates the **same** ``f(t, s)`` that BDF integrates -- the
18-state first-order form of the 9-DOF equations of motion -- with classical RK4 at a
uniform ``dt``, using nothing but evaluations of ``f``. Comparing the two answers whether a
stall is in the equations or in the integrator, and how much accuracy BDF actually buys.

RK4 is only stable while ``dt * |lambda|_max`` stays inside its stability region (about 2.78
on the negative real axis), so ``dt`` has to be chosen from the measured Jacobian spectrum
(see ``--probe``). Implicit Euler driven by fixed-point iteration alone -- the other
derivative-only option -- converges only under ``dt * ||J|| < 1``, the same restriction, at
first order, so it is not run.

The state is checkpointed every ``--save-every`` seconds of wall time; ``--resume`` continues.

Usage::

    python scripts/explicit_integrator_study.py rig --dt 1e-8 --tag rk4_dt1e-8
    python scripts/explicit_integrator_study.py rig --method rkc --rho auto --dt 5e-7
        --start-theta-deg 270 --tag rkc_auto270
    python scripts/explicit_integrator_study.py prod --method rkc --rho 8e10 --dt 2e-6
        --start results/data/integrator/prod_bdf.npz --start-index 4320 --tag rkc_dt2e-6

(each command is one line; wrapped here for width)

``prod_bdf.npz`` is the BDF reference (four revolutions, dense output every 0.25 deg); column
4320 is the start of the fourth revolution.
"""

from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

from explicit_capture import capture_production, capture_rig  # noqa: E402

OUT_DIR = ROOT / "results" / "data" / "integrator"


def rk4_step(rhs, t: float, y: np.ndarray, dt: float) -> np.ndarray:
    k1 = np.asarray(rhs(t, y), dtype=float)
    k2 = np.asarray(rhs(t + 0.5 * dt, y + 0.5 * dt * k1), dtype=float)
    k3 = np.asarray(rhs(t + 0.5 * dt, y + 0.5 * dt * k2), dtype=float)
    k4 = np.asarray(rhs(t + dt, y + dt * k3), dtype=float)
    return y + dt / 6.0 * (k1 + 2.0 * k2 + 2.0 * k3 + k4)


def rkc_coefficients(stages: int, damping: float = 2.0 / 13.0):
    """Second-order Runge-Kutta-Chebyshev coefficients (Sommeijer, Shampine, Verwer 1997).

    Built from the Chebyshev polynomials ``T_j`` and their first two derivatives at
    ``w0 = 1 + damping / s^2``. The damping keeps the stability region a strip of finite width
    around the negative real axis, whose length is about ``0.653 s^2``.
    """

    s = stages
    w0 = 1.0 + damping / s**2
    T = np.zeros(s + 1)
    dT = np.zeros(s + 1)
    d2T = np.zeros(s + 1)
    T[0], T[1] = 1.0, w0
    dT[0], dT[1] = 0.0, 1.0
    d2T[0], d2T[1] = 0.0, 0.0
    for j in range(2, s + 1):
        T[j] = 2.0 * w0 * T[j - 1] - T[j - 2]
        dT[j] = 2.0 * T[j - 1] + 2.0 * w0 * dT[j - 1] - dT[j - 2]
        d2T[j] = 4.0 * dT[j - 1] + 2.0 * w0 * d2T[j - 1] - d2T[j - 2]
    w1 = dT[s] / d2T[s]
    b = np.zeros(s + 1)
    b[2:] = d2T[2:] / dT[2:] ** 2
    b[0] = b[1] = b[2]
    a = 1.0 - b * T
    c = np.zeros(s + 1)
    c[2:] = dT[s] * d2T[2:] / (d2T[s] * dT[2:])
    c[1] = c[2] / dT[2]
    mu_t1 = b[1] * w1
    mu = np.zeros(s + 1)
    nu = np.zeros(s + 1)
    mu_t = np.zeros(s + 1)
    gam_t = np.zeros(s + 1)
    for j in range(2, s + 1):
        mu[j] = 2.0 * b[j] * w0 / b[j - 1]
        nu[j] = -b[j] / b[j - 2]
        mu_t[j] = 2.0 * b[j] * w1 / b[j - 1]
        gam_t[j] = -a[j - 1] * mu_t[j]
    return mu_t1, mu, nu, mu_t, gam_t, c


_RKC_CACHE: dict[int, tuple] = {}


class StiffnessJump(RuntimeError):
    """The spectral radius outgrew any affordable stage count -- reported, not stepped over."""


def rkc_stages(dt: float, rho: float) -> int:
    """Stages so that ``dt * rho`` sits inside the real stability interval (RKC's own rule)."""

    return max(2, 1 + int(np.sqrt(1.0 + 1.54 * dt * rho)))


def rkc_step(rhs, t: float, y: np.ndarray, dt: float, rho, max_stages: int = 4000):
    """One RKC2 step: ``s`` evaluations of ``f``, no Jacobian, no linear solve.

    ``rho`` is a number (a fixed bound) or a :class:`SpectralRadius` estimator.
    """

    f0 = np.asarray(rhs(t, y), dtype=float)
    rho_value = rho(rhs, t, y, f0) if callable(rho) else rho
    s = rkc_stages(dt, rho_value)
    if s > max_stages:
        raise StiffnessJump(f"spectral radius {rho_value:.3e} 1/s needs {s} stages")
    if s not in _RKC_CACHE:
        _RKC_CACHE[s] = rkc_coefficients(s)
    mu_t1, mu, nu, mu_t, gam_t, c = _RKC_CACHE[s]
    y_prev2 = y
    y_prev = y + mu_t1 * dt * f0
    for j in range(2, s + 1):
        f_prev = np.asarray(rhs(t + c[j - 1] * dt, y_prev), dtype=float)
        y_j = (
            (1.0 - mu[j] - nu[j]) * y
            + mu[j] * y_prev
            + nu[j] * y_prev2
            + mu_t[j] * dt * f_prev
            + gam_t[j] * dt * f0
        )
        y_prev2, y_prev = y_prev, y_j
    return y_prev


class SpectralRadius:
    """Running estimate of ``|lambda|_max`` by nonlinear power iteration on ``f`` alone.

    ``J v`` is formed as a difference of two ``f`` calls, so this keeps the scheme
    Jacobian-free. The vector is warm-started from the previous step, as RKC's own ``rcdspc``
    does, so a handful of iterations suffice once it has locked on.
    """

    def __init__(self, size: int, iterations: int = 6, safety: float = 1.2) -> None:
        self.v = np.random.default_rng(0).standard_normal(size)
        self.iterations = iterations
        self.safety = safety
        self.value = 0.0

    def __call__(self, rhs, t: float, y: np.ndarray, f0: np.ndarray) -> float:
        scale = np.sqrt(np.finfo(float).eps) * max(np.linalg.norm(y), 1e-12)
        v = self.v / np.linalg.norm(self.v)
        estimate = 0.0
        for _ in range(self.iterations):
            jv = (np.asarray(rhs(t, y + scale * v), dtype=float) - f0) / scale
            estimate = float(np.linalg.norm(jv))
            if estimate == 0.0 or not np.isfinite(estimate):
                break
            v = jv / estimate
        self.v = v
        self.value = self.safety * estimate
        return self.value


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("model", choices=("prod", "rig"))
    parser.add_argument("--dt", type=float, required=True, help="fixed step (s)")
    parser.add_argument("--span-deg", type=float, default=360.0, help="crank angle to sweep")
    parser.add_argument(
        "--start",
        type=Path,
        default=None,
        help="npz with t/y grid (a BDF run); start from its --start-index column",
    )
    parser.add_argument("--start-index", type=int, default=None)
    parser.add_argument(
        "--start-theta-deg",
        type=float,
        default=None,
        help="rig: start angle for the model's own equilibrium start state",
    )
    parser.add_argument("--out-every-deg", type=float, default=0.25)
    parser.add_argument("--save-every", type=float, default=60.0)
    parser.add_argument("--method", choices=("rk4", "rkc"), default="rk4")
    parser.add_argument(
        "--rho",
        default=None,
        help="RKC: spectral-radius bound (1/s), or 'auto' to estimate each step",
    )
    parser.add_argument("--tag", default="rk4")
    parser.add_argument("--resume", action="store_true")
    args = parser.parse_args(argv)

    cap = (
        capture_production(4)
        if args.model == "prod"
        else capture_rig(
            1, None if args.start_theta_deg is None else float(np.radians(args.start_theta_deg))
        )
    )
    rhs, omega = cap["rhs"], cap["omega"]
    t, y = float(cap["span"][0]), cap["y0"].copy()
    rho = None
    if args.method == "rkc":
        rho = SpectralRadius(18) if args.rho == "auto" else float(args.rho)
    rho_log: list[tuple[float, float]] = []
    if args.start is not None:
        ref = np.load(args.start)
        index = args.start_index if args.start_index is not None else 0
        t, y = float(ref["t"][index]), ref["y"][:, index].copy()

    out_path = OUT_DIR / f"{args.model}_{args.tag}.npz"
    dt_out = np.radians(args.out_every_deg) / omega
    n_out = int(round(args.span_deg / args.out_every_deg))
    grid = t + dt_out * np.arange(n_out + 1)
    Y = np.full((18, grid.size), np.nan)
    Y[:, 0] = y
    k_out = 1
    steps = 0
    status = "running"
    if args.resume and out_path.exists():
        saved = np.load(out_path)
        grid, Y = saved["t"], saved["y"]
        t, y, steps = float(saved["t_now"]), saved["y_now"], int(saved["steps"])
        k_out = int(np.searchsorted(grid, t, side="right"))

    def save(status_: str) -> None:
        np.savez(
            out_path,
            t=grid,
            y=Y,
            t_now=t,
            y_now=y,
            steps=steps,
            dt=args.dt,
            status=status_,
            omega=omega,
            period=cap["period"],
            method=args.method,
            rho=str(args.rho),
            rho_log=np.array(rho_log).reshape(-1, 2),
        )

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    t_end = grid[-1]
    started = time.perf_counter()
    next_save = args.save_every
    theta0 = np.degrees(omega * grid[0])
    while t < t_end - 1e-15:
        h = min(args.dt, t_end - t)
        # Land exactly on output times so the record is the RK4 state, not an interpolant.
        landing = k_out < grid.size and t + h >= grid[k_out]
        if landing:
            h = grid[k_out] - t
        try:
            y_new = rk4_step(rhs, t, y, h) if args.method == "rk4" else rkc_step(rhs, t, y, h, rho)
            if isinstance(rho, SpectralRadius):
                rho_log.append((t, rho.value))
        except StiffnessJump as error:
            print(f"step from theta {np.degrees(omega * t):.5f} deg: {error}", flush=True)
            status = "stiffness_jump"
            break
        except (OverflowError, FloatingPointError, ValueError) as error:
            print(f"step from theta {np.degrees(omega * t):.5f} deg raised {error!r}", flush=True)
            status = "overflow"
            break
        if not np.all(np.isfinite(y_new)):
            status = "nonfinite"
            break
        t, y = (grid[k_out], y_new) if landing else (t + h, y_new)
        steps += 1
        if landing:
            Y[:, k_out] = y
            k_out += 1
        elapsed = time.perf_counter() - started
        if elapsed > next_save:
            save("running")
            print(
                f"{elapsed:7.0f} s | theta {np.degrees(omega * t):8.3f} "
                f"(swept {np.degrees(omega * t) - theta0:7.3f}/{args.span_deg}) | steps {steps}",
                flush=True,
            )
            next_save += args.save_every
    if status == "running":
        status = "finished"
    save(status)
    print(
        f"{status}: theta {np.degrees(omega * t):.4f} deg, steps {steps}, "
        f"method {args.method}, wall {time.perf_counter() - started:.0f} s",
        flush=True,
    )
    return 0 if status == "finished" else 1


if __name__ == "__main__":
    raise SystemExit(main())
