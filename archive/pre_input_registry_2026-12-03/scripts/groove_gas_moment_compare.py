"""Rotor gas moment and its groove-arc share before and after the groove-arc gas fix (spec 4.4).

    PYTHONPATH=src python scripts/groove_gas_moment_compare.py

Before: the pre-fix grid ``results/bush6_contact/_archive_pre_groove_fix/cache/gas_<key>.npz``
(the bore-angle rule on the whole contour; the same grid fed the 9-DOF and contact models).
After: the 9-DOF grid (``land_mode="film"``) and the contact-model grid (``"linear"``).
The groove share is the groove-arc integral alone; "before" share = before total minus the
unchanged rest of the contour. 3600 rpm, drawing bush, both conditions.
Writes results/groove_gas_fix/gas_moment.{csv,dat}, gas_moment_<key>.png.
"""

from __future__ import annotations

import csv
import sys
from dataclasses import replace
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

import bush6_compare as C  # noqa: E402
import run_clearance_study as rcs  # noqa: E402

import mochi.common.chamber as ch  # noqa: E402
from mochi.common.films import AXIAL_CLEARANCE_M  # noqa: E402
from mochi.common.geometry import RotaryGeometry, SwingBush, prescribed_state  # noqa: E402
from mochi.common.rigid_body import _prescribe_gas  # noqa: E402
from mochi.film9.io import point_zone, write_dat  # noqa: E402

OUT = ROOT / "results" / "groove_gas_fix"
ARCH = ROOT / "results" / "bush6_contact" / "_archive_pre_groove_fix" / "cache"
GEOM = replace(RotaryGeometry.default(), frequency_hz=60.0)
BUSH = SwingBush()
N = 180


def groove_share(key: str, grid, suc, comp, mode: str) -> np.ndarray:
    cond = rcs.CONDITIONS[key]
    hf = GEOM.cylinder_height_m - 2.0 * AXIAL_CLEARANCE_M
    out = np.empty(grid.size)
    for i, th in enumerate(grid):
        t = float(th) if 0.0 < th < 2 * np.pi else float(grid[1] if th == 0.0 else grid[-2])
        r = ch.groove_arc_regions(GEOM, t, BUSH)
        st = prescribed_state(GEOM, t)
        out[i] = ch.groove_arc_gas_load(
            r, st.cutout_center_m, st.rotor_center_m, GEOM.cutout_radius_m, GEOM.cylinder_height_m,
            suc[i], comp[i], cond.recess_pa, mode, BUSH.piece_outer_radius_m, hf,
        )[2]
    return out


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    trace = ch.build_cycle_trace(GEOM, bush=BUSH)
    rows, zones = [], []
    plt = C._plt()
    for key in ("seer_a", "pc2"):
        cond = rcs.CONDITIONS[key]
        old = np.load(ARCH / f"gas_{key}.npz")
        grid, gm_old = old["a0"], old["a3"]
        ports = {"suction_port_pressure_pa": cond.suction_pa, "discharge_port_pressure_pa": cond.discharge_pa,
                 "polytropic_exponent": cond.polytropic_exponent}
        new = {}
        for mode in ("film", "linear"):
            g, gx, gy, gm, _sp, suc, comp = _prescribe_gas(
                GEOM, N, trace, BUSH, ports, recess_pressure_pa=cond.recess_pa, land_mode=mode
            )
            assert np.allclose(g, grid)
            new[mode] = (gm, groove_share(key, g, suc, comp, mode))
        rest = new["linear"][0] - new["linear"][1]  # contour without the groove arc (unchanged)
        groove_old = gm_old - rest
        th = np.degrees(grid)
        comp_rng = (th >= 180.0) & (th <= 350.0)
        for name, tot, grv in (("before", gm_old, groove_old), ("after_9dof_film", *new["film"]),
                               ("after_contact_linear", *new["linear"])):
            rows.append({
                "condition": key, "model": name,
                "Mgas_max_nm": float(np.max(tot)), "Mgas_180_350_mean_nm": float(np.mean(tot[comp_rng])),
                "groove_max_nm": float(np.max(grv)), "groove_180_350_mean_nm": float(np.mean(grv[comp_rng])),
            })
        for name, ref in (("contact_linear", new["linear"][0]), ("9dof_film", new["film"][0])):
            d = gm_old - ref
            rows.append({"condition": key, "model": f"error_before_minus_{name}",
                         "Mgas_max_nm": float(np.max(np.abs(d))), "Mgas_180_350_mean_nm": float(np.mean(d[comp_rng])),
                         "groove_max_nm": np.nan, "groove_180_350_mean_nm": np.nan})
        zones.append(point_zone(cond.label, [th, gm_old, new["film"][0], new["linear"][0], groove_old,
                                              new["film"][1], new["linear"][1]]))
        fig, ax = plt.subplots(figsize=(4.4, 2.9))
        ax.plot(th, gm_old, color="#7f7f7f", lw=1.6, label="수정 전 (두 모델 공통)")
        ax.plot(th, new["film"][0], color="black", lw=1.8, label="수정 후 유막 9 자유도")
        ax.plot(th, new["linear"][0], color="#1f4fbf", lw=1.6, ls="--", label="수정 후 G-T 7 자유도")
        ax.set_xlim(0, 360)
        ax.set_xticks(range(0, 361, 90))
        ax.set_xlabel(r"$\theta$ (°)")
        ax.set_ylabel(r"$M_\mathrm{gas}$ (N$\cdot$m)")
        C._legend_above(ax, ncol=1)
        C._save(fig, OUT / f"gas_moment_{key}.png",
                {"theta_deg": th, "before": gm_old, "after_film": new["film"][0], "after_linear": new["linear"][0]},
                f"rotor gas moment before/after groove fix {key}")
    with open(OUT / "gas_moment.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    write_dat(OUT / "gas_moment.dat",
              ["theta_deg", "Mgas_before_nm", "Mgas_after_film_nm", "Mgas_after_linear_nm",
               "groove_before_nm", "groove_after_film_nm", "groove_after_linear_nm"],
              zones, title="rotor gas moment about O_b and its groove-arc share, before/after (3600 rpm)")
    for r in rows:
        print(r)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
