"""Run the production orbit once and save its result, for before/after comparisons.

Saves every scalar and per-sample field of ``RotorBushOrbit`` plus the geometry it ran with,
stamped with the physics fingerprint, so two runs of different dimensions can be compared
without re-running either.

Usage::

    python scripts/run_production_orbit.py results/data/geometry_update/orbit_before.npz
"""

from __future__ import annotations

import sys
import time
from dataclasses import fields
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from mochi.common.chamber import build_cycle_trace  # noqa: E402
from mochi.common.geometry import (  # noqa: E402
    RotaryGeometry,
    SwingBush,
)
from mochi.common.journal import JOURNAL_CLEARANCE_M, JOURNAL_RADIUS_M  # noqa: E402
from mochi.film9.dynamics import integrate_rotor_bush_orbit  # noqa: E402
from mochi.film9.io import PRODUCTION, physics_fingerprint  # noqa: E402


def main(argv: list[str]) -> int:
    out = Path(argv[0])
    geometry = RotaryGeometry.default()
    bush = SwingBush()
    started = time.perf_counter()
    orbit = integrate_rotor_bush_orbit(
        geometry, trace=build_cycle_trace(geometry), bush=bush, **PRODUCTION
    )
    wall = time.perf_counter() - started
    record: dict[str, object] = {}
    for item in fields(orbit):
        value = getattr(orbit, item.name)
        if isinstance(value, dict) or value is None:
            continue
        record[item.name] = np.asarray(value, dtype=float)
    record.update(
        journal_radius_m=JOURNAL_RADIUS_M,
        journal_clearance_setting_m=JOURNAL_CLEARANCE_M,
        piece_outer_radius_m=bush.piece_outer_radius_m,
        flat_offset_m=bush.flat_offset_m,
        cutout_radius_m=geometry.cutout_radius_m,
        fingerprint=physics_fingerprint(),
        wall_s=wall,
    )
    out.parent.mkdir(parents=True, exist_ok=True)
    np.savez(out, **record)
    print(
        f"wrote {out} in {wall:.0f} s; bush loss {orbit.bush_friction_power_w:.3f} W, "
        f"min curved film {orbit.minimum_curved_film_m * 1e6:.3f} um, "
        f"min flat film {orbit.minimum_flat_film_m * 1e6:.3f} um"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
