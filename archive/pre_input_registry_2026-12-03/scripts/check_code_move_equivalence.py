"""Short 유막 9 자유도 orbit + G-T static frames, saved for a bitwise before/after comparison.

Used for the 2026-11-27 package split (src/mochi -> common/, film9/, gt7/): run once with
PYTHONPATH on a copy of the old package and once on the new one, then compare every array
with ``np.array_equal``. Bitwise equality is what lets ``mochi.film9.io._SAME_PHYSICS_AS`` map
the new source digest onto the old one, so caches made before a pure code move stay valid.

    PYTHONPATH=src python scripts/check_code_move_equivalence.py out.npz
"""

import sys
import time

import numpy as np

try:
    from mochi.common.chamber import build_cycle_trace
    from mochi.common.geometry import RotaryGeometry
    from mochi.film9.dynamics import integrate_rotor_bush_orbit
    from mochi.film9.io import PRODUCTION, physics_fingerprint
    from mochi.gt7.bush_contact6 import Bush6Config, Bush6Model, solve_static_orbit
except ImportError:
    from mochi.bush_contact6 import Bush6Config, Bush6Model, solve_static_orbit
    from mochi.chamber import build_cycle_trace
    from mochi.dynamics import integrate_rotor_bush_orbit
    from mochi.geometry import RotaryGeometry
    from mochi.io import PRODUCTION, physics_fingerprint

import mochi

print("package", mochi.__file__, "fingerprint", physics_fingerprint())
g = RotaryGeometry.default()
trace = build_cycle_trace(g)
opts = {**PRODUCTION, "revolutions": 1, "samples": 36, "grid_samples": 60, "n_beta": 41, "n_s": 31}
t0 = time.time()
orbit = integrate_rotor_bush_orbit(g, trace=trace, **opts)
print(f"orbit {time.time() - t0:.0f} s")
out = {}
for k, v in vars(orbit).items() if hasattr(orbit, "__dict__") else (
    (f, getattr(orbit, f)) for f in orbit.__dataclass_fields__
):
    try:
        a = np.asarray(v, dtype=float)
    except (TypeError, ValueError):
        continue
    out[f"orbit_{k}"] = a
t0 = time.time()
model = Bush6Model(g, Bush6Config(roller="M1", n_beta=41, n_s=31, grid_samples=60))
frames = solve_static_orbit(model, np.linspace(0.3, 6.0, 6))
print(f"G-T {time.time() - t0:.0f} s")
for j, fr in enumerate(frames):
    for k in fr.__dataclass_fields__:
        try:
            out[f"gt{j}_{k}"] = np.asarray(getattr(fr, k), dtype=float)
        except (TypeError, ValueError):
            pass
np.savez(sys.argv[1], **out)
print(len(out), "arrays")
