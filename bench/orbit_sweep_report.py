"""Table and Tecplot .dat of the 1800 rpm orbit 9-DOF sensitivity sweep.

``PYTHONPATH=src:. python -m bench.orbit_sweep_report`` after ``scripts/run_orbit_sweep.py``.
Writes ``results/bench/orbit_sweep.txt`` and ``results/data/bench/orbit_sweep_<var>.dat``
(one row per value: RMS of the nine DOF, the four film thicknesses, scale error, patches kept).
A case whose tracker kept no patch on a body reports that body's prediction only: its error
is the truth's own deviation from the prescribed motion, not a measurement.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from bench.evaluate import ORBIT_BASE, ORBIT_SWEEPS
from mochi.film9.io import point_zone, write_dat

ROOT = Path(__file__).resolve().parents[1]
CACHE = ROOT / "results" / "bench" / "cache" / "orbit_sweep"
DAT = ROOT / "results" / "data" / "bench"
OUT = ROOT / "results" / "bench" / "orbit_sweep.txt"
COLS = (
    "e_cx_um", "e_cy_um", "dphi_r_urad", "x_s_um", "y_s_um", "phi_s_urad",
    "x_d_um", "y_d_um", "phi_d_urad",
)  # fmt: skip
SCALE = np.array([1e3, 1e3, 1e6, 1e3, 1e3, 1e6, 1e3, 1e3, 1e6])
GAPS = ("in_curved_um", "out_curved_um", "in_flat_um", "out_flat_um")


def load(var: str, value) -> dict | None:
    name = "scale_21.6" if value == ORBIT_BASE[var] else f"{var}_{value:g}"
    p = CACHE / f"{name}.json"
    return json.loads(p.read_text(encoding="utf-8")) if p.exists() else None


def row(r: dict) -> dict:
    rms = np.array(r["rms"]) * SCALE
    out = dict(zip(COLS, rms, strict=True))
    out.update({k: r["gap_rms_um"][k] for k in GAPS})
    out["scale_err_pct"] = r["scale_err_pct"]
    for b in ("C", "BS", "BD"):
        k = np.array(r["kept"][b][1:])
        out[f"kept_{b}_mean"] = float(k.mean())
        out[f"lost_{b}_frames"] = int((k < 2).sum())
    return out


def main() -> int:
    DAT.mkdir(parents=True, exist_ok=True)
    lines = [
        "1800 rpm orbit, 72 frames (5 deg), K = 1, one condition changed at a time.",
        "RMS of (estimate - truth); lost = frames with < 2 patches kept on that body.",
        "",
    ]
    for var, values in ORBIT_SWEEPS.items():
        rows = [(v, load(var, v)) for v in values]
        rows = [(v, row(r)) for v, r in rows if r is not None]
        if not rows:
            continue
        lines.append(f"[{var}]  base = {ORBIT_BASE[var]:g}")
        for v, rw in rows:
            lines.append(
                f"  {v:>8g}: "
                + " ".join(f"{c}={rw[c]:.2f}" for c in COLS)
                + " | "
                + " ".join(f"{g}={rw[g]:.2f}" for g in GAPS)
                + f" | scale {rw['scale_err_pct']:+.3f}% | kept C/BS/BD "
                + "/".join(f"{rw[f'kept_{b}_mean']:.1f}" for b in ("C", "BS", "BD"))
                + " lost "
                + "/".join(str(rw[f"lost_{b}_frames"]) for b in ("C", "BS", "BD"))
            )
        names = ["value", *COLS, *GAPS, "scale_err_pct"]
        cols = {n: np.array([v if n == "value" else rw[n] for v, rw in rows]) for n in names}
        write_dat(
            DAT / f"orbit_sweep_{var}.dat",
            names,
            [point_zone(var, [cols[n] for n in names])],
            title=f"9-DOF RMS error on the 1800 rpm orbit vs {var} (K = 1, 72 frames)",
        )
    OUT.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(OUT.read_text(encoding="utf-8"))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
