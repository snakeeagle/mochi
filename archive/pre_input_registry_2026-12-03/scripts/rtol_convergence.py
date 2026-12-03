"""Does the BDF ``rtol`` change the production orbit? (1800 rpm, user request 2026-10-11)

Why: the bush piece heights ``y_p,k`` are integrated as absolute world coordinates
(20-30 mm from O), so SciPy's per-component error scale ``atol + rtol*|y|`` is
1e-10 + 1e-5 * 0.03 = 3e-7 m on them -- 3000x looser than the 1e-10 m the code intends
for positions, and the error goes straight into the curved eccentricity
``e_c = O_p - O_h``. The rotor bore is integrated as a deviation (``e_j``) and is not
affected. This script measures whether that matters by re-running the same orbit at a
tighter ``rtol`` (model unchanged).

Usage (one case per process, so the cases run in parallel)::

    PYTHONPATH=src python scripts/rtol_convergence.py run 1e-5
    PYTHONPATH=src python scripts/rtol_convergence.py compare 1e-5 1e-6 1e-7
"""

from __future__ import annotations

import json
import sys
import time
from dataclasses import fields, replace
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import mochi.film9.dynamics as dynamics  # noqa: E402
from mochi.common.chamber import build_cycle_trace  # noqa: E402
from mochi.common.geometry import RotaryGeometry  # noqa: E402
from mochi.film9.io import PRODUCTION  # noqa: E402

RPM = 1800
CACHE = ROOT / "results" / "cache" / "integrator_rtol"
OUT = ROOT / "results" / "integrator_rtol"
_stats: dict[str, float] = {}
_original_solve_ivp = dynamics.solve_ivp


def _counting_solve_ivp(fun, t_span, y0, **kwargs):
    solution = _original_solve_ivp(fun, t_span, y0, **kwargs)
    _stats.update(nfev=solution.nfev, njev=solution.njev, nlu=solution.nlu)
    return solution


def run(rtol: float) -> None:
    geometry = replace(RotaryGeometry.default(), frequency_hz=RPM / 60.0)
    dynamics.solve_ivp = _counting_solve_ivp
    started = time.perf_counter()
    orbit = dynamics.integrate_rotor_bush_orbit(
        geometry, trace=build_cycle_trace(geometry), **{**PRODUCTION, "rtol": rtol}
    )
    wall = time.perf_counter() - started
    arrays, scalars = {}, {"rtol": rtol, "wall_s": wall, **_stats}
    for f in fields(orbit):
        value = getattr(orbit, f.name)
        if isinstance(value, tuple) and value and isinstance(value[0], float):
            arrays[f.name] = np.asarray(value)
        elif isinstance(value, float):
            scalars[f.name] = value
        elif isinstance(value, dict) and value and all(
            isinstance(v, float) for v in value.values()
        ):
            for k, v in value.items():
                scalars[f"{f.name}[{k}]"] = v
    CACHE.mkdir(parents=True, exist_ok=True)
    np.savez(CACHE / f"rtol_{rtol:.0e}.npz", **arrays)
    (CACHE / f"rtol_{rtol:.0e}.json").write_text(json.dumps(scalars, indent=1), encoding="utf-8")
    print(f"rtol {rtol:.0e}: {wall:.0f} s, nfev {_stats['nfev']}")


def compare(rtols: list[float]) -> None:
    cases = []
    for r in rtols:
        arrays = dict(np.load(CACHE / f"rtol_{r:.0e}.npz"))
        scalars = json.loads((CACHE / f"rtol_{r:.0e}.json").read_text(encoding="utf-8"))
        cases.append((r, arrays, scalars))
    ref_r, ref_a, ref_s = cases[-1]  # tightest = reference

    keys = [
        "minimum_curved_film_m",
        "minimum_flat_film_m",
        "minimum_curved_separation_m",
        "minimum_flat_separation_m",
        "peak_rotor_eccentricity_ratio",
        "peak_curved_eccentricity_ratio",
        "bush_friction_power_w",
        "curved_friction_power_w",
        "flat_friction_power_w",
        "mean_flat_asperity_load_n",
        "wall_s",
        "nfev",
        "njev",
        "nlu",
    ]
    lines = ["scalar | " + " | ".join(f"rtol {r:.0e}" for r, _, _ in cases)]
    for k in keys:
        lines.append(f"{k} | " + " | ".join(f"{s.get(k, float('nan')):.6g}" for _, _, s in cases))

    series = [
        "eccentricity_x_m",
        "eccentricity_y_m",
        "in_piece_x_m",
        "in_piece_y_m",
        "out_piece_x_m",
        "out_piece_y_m",
        "in_curved_film_m",
        "out_curved_film_m",
        "in_flat_film_m",
        "out_flat_film_m",
    ]
    lines.append("")
    lines.append(f"max |difference| over the last revolution vs rtol {ref_r:.0e} (m)")
    for k in series:
        diffs = [np.max(np.abs(a[k] - ref_a[k])) for _, a, _ in cases[:-1]]
        lines.append(f"{k} | " + " | ".join(f"{d:.3e}" for d in diffs))
    text = "\n".join(lines)
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "rtol_comparison.txt").write_text(text + "\n", encoding="utf-8")
    print(text)

    # Tecplot: curved and flat films vs crank angle, one zone per rtol.
    for name, keys_um in (
        ("curved_film_vs_rtol", ("in_curved_film_m", "out_curved_film_m")),
        ("flat_film_vs_rtol", ("in_flat_film_m", "out_flat_film_m")),
    ):
        with open(OUT / f"{name}.dat", "w", encoding="utf-8") as fh:
            fh.write(f'TITLE = "{name}, {RPM} rpm, last revolution"\n')
            fh.write('VARIABLES = "theta [deg]" "h_IN [um]" "h_OUT [um]"\n')
            for r, a, _ in cases:
                theta = np.degrees(a["crank_angle_rad"])
                fh.write(f'ZONE T="rtol {r:.0e}", I={theta.size}, F=POINT\n')
                for row in zip(theta, a[keys_um[0]] * 1e6, a[keys_um[1]] * 1e6):
                    fh.write(" ".join(f"{v:.8e}" for v in row) + "\n")


if __name__ == "__main__":
    mode, *values = sys.argv[1:]
    if mode == "run":
        run(float(values[0]))
    else:
        compare([float(v) for v in values])
