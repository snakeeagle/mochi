"""How far the live 9-DOF wetted land drifts from the prescribed-pose land of the gas grid (spec 2.3).

    PYTHONPATH=src python scripts/groove_land_mismatch.py

The gas grid splits the groove arc at the prescribed pose (phi_ref, phi_k = 0); the film runs on
the live land (phi_ref + dphi_r, phi_k). Per crank angle and piece end: the angle between the two
and the gas force on that sliver, |dbeta| R_g H p_end (the end's own gas). Flags > 0.5 deg.
Reads results/bush6_contact/<key>/9dof/reference.npz; writes results/groove_gas_fix/land_mismatch.json.
"""

from __future__ import annotations

import json
import sys
from dataclasses import replace
from math import degrees
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

import run_clearance_study as rcs  # noqa: E402

import mochi.common.chamber as ch  # noqa: E402
from mochi.common.geometry import RotaryGeometry, SwingBush  # noqa: E402

OUT = ROOT / "results" / "groove_gas_fix"
GEOM = replace(RotaryGeometry.default(), frequency_hz=60.0)
BUSH = SwingBush()


def main() -> int:
    res = {}
    trace = ch.build_cycle_trace(GEOM, bush=BUSH)
    for key in ("seer_a", "pc2"):
        cond = rcs.CONDITIONS[key]
        z = np.load(ROOT / "results" / "bush6_contact" / key / "9dof" / "reference.npz")
        th = np.asarray(z["theta_rad"])
        worst = {"angle_deg": 0.0, "force_n": 0.0}
        flagged = 0
        rows = []
        for j, t in enumerate(th):
            t = float(t)
            if ch.in_seal_over_window(GEOM, t):
                continue
            r = ch.groove_arc_regions(GEOM, t, BUSH)
            pr = ch.port_timed_pressures(GEOM, t, trace=trace, suction_port_pressure_pa=cond.suction_pa,
                                         discharge_port_pressure_pa=cond.discharge_pa,
                                         polytropic_exponent=cond.polytropic_exponent)
            frame_max = 0.0
            for name, side, grid_land, chamber in (("in", 1.0, r.wet_in, pr.suction_pressure_pa),
                                                   ("out", -1.0, r.wet_out, pr.compression_pressure_pa)):
                phi_k = float(z[f"{name}_piece_attitude_rad"][j])
                centre = (0.0 if side > 0 else np.pi) + phi_k
                bmp = z[f"{name}_land_bmp_rad"][j]  # side * (beta - centre)
                ends = sorted(centre + side * b for b in bmp)
                shift = r.wet_in[0] - (r.wet_in[0] % (2 * np.pi)) if side > 0 else 0.0
                # bring the live ends onto the grid's branch
                ends = [e + 2 * np.pi * round((grid_land[0] - e) / (2 * np.pi)) for e in ends]
                ends[1] = ends[0] + (ends[1] - ends[0])
                p_ends = (cond.recess_pa, chamber) if side > 0 else (chamber, cond.recess_pa)
                for e_live, e_grid, p in zip(ends, grid_land, p_ends, strict=True):
                    d = abs(e_live - e_grid)
                    f = d * GEOM.cutout_radius_m * GEOM.cylinder_height_m * p
                    frame_max = max(frame_max, degrees(d))
                    if degrees(d) > worst["angle_deg"]:
                        worst["angle_deg"] = degrees(d)
                        worst["at_theta_deg"] = degrees(t)
                        worst["piece"] = name
                    worst["force_n"] = max(worst["force_n"], f)
                del shift
            rows.append(frame_max)
            flagged += int(frame_max > 0.5)
        res[key] = {**worst, "frames": len(rows), "frames_over_0.5deg": flagged,
                    "median_deg": float(np.median(rows))}
    (OUT / "land_mismatch.json").write_text(json.dumps(res, indent=1), encoding="utf-8")
    print(json.dumps(res, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
