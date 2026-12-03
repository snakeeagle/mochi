"""Capture each model's right-hand side so any integrator can drive the same equations.

``integrate_rotor_bush_orbit`` (production) and ``integrate_rig_orbit`` (reference rig) both
build an 18-state ``f(t, s)`` and hand it straight to ``solve_ivp``. Stubbing ``solve_ivp`` for
one call returns that ``f``, its start state and span untouched, so BDF and a fixed-step
explicit scheme can be compared on exactly the same equations.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))


class _Captured(Exception):
    pass


def _grabber(store):
    def grab(fun, t_span, y0, **kwargs):
        store.update(rhs=fun, span=tuple(t_span), y0=np.asarray(y0, float).copy(), kwargs=kwargs)
        raise _Captured

    return grab


def capture_production(revolutions: int = 4) -> dict:
    import mochi.film9.dynamics as rbd
    from mochi.common.chamber import build_cycle_trace
    from mochi.common.geometry import RotaryGeometry
    from mochi.film9.io import PRODUCTION

    geometry = RotaryGeometry.default()
    store: dict = {}
    real = rbd.solve_ivp
    rbd.solve_ivp = _grabber(store)
    try:
        rbd.integrate_rotor_bush_orbit(
            geometry,
            trace=build_cycle_trace(geometry),
            **{**PRODUCTION, "revolutions": revolutions},
        )
    except _Captured:
        pass
    finally:
        rbd.solve_ivp = real
    store["omega"] = geometry.angular_speed_rad_s
    store["period"] = 1.0 / geometry.frequency_hz
    return store


def capture_rig(revolutions: int = 1, start_theta: float | None = None) -> dict:
    import mochi.film9.reference as R

    store: dict = {}
    real = R.solve_ivp
    R.solve_ivp = _grabber(store)
    try:
        extra = {} if start_theta is None else {"start_theta": start_theta}
        R.integrate_rig_orbit(R.RigGeometry(), revolutions=revolutions, samples=144, **extra)
    except _Captured:
        pass
    finally:
        R.solve_ivp = real
    ref = R.RigGeometry().reference
    store["omega"] = ref.angular_speed_rad_s
    store["period"] = 1.0 / ref.frequency_hz
    return store


def fd_jacobian(rhs, t, y, f0=None, rel=1.0e-7, floor=1.0e-12):
    """Forward-difference Jacobian, column by column (18 extra rhs calls)."""

    f0 = np.asarray(rhs(t, y), float) if f0 is None else f0
    jac = np.empty((y.size, y.size))
    for j in range(y.size):
        step = rel * max(abs(y[j]), floor / rel)
        yp = y.copy()
        yp[j] += step
        jac[:, j] = (np.asarray(rhs(t, yp), float) - f0) / step
    return jac
