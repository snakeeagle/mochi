"""Draw the roller-groove oil pocket at its smallest and largest volume (2026-11-08).

    PYTHONPATH=src python scripts/plot_oil_pocket_shape.py

Shows the oil pocket of ``scripts/oil_pocket_volume.py`` (vane-width slot between the bush pieces)
in the global frame (cylinder centre at the origin, vane on the +y axis, fixed), at the two
crank angles of ``results/oil_pocket/volume_1um.json`` where V_o is smallest and largest. The
picture is a 25 um raster for illustration (groove cells from ``pocket_mask``); the volumes in
the titles are the 1 um column integrals of ``oil_pocket_volume.Pocket``. The groove-bottom gaps
outside the slot are drawn but not counted.

Outputs in ``results/oil_pocket/``: ``pocket_shape_vmin.png``, ``pocket_shape_vmax.png``, one plot
each, and a Tecplot ``.dat`` beside each with the raster cells of the slot oil (x, y, counted
axial height).
"""

from __future__ import annotations

import json
import sys
from dataclasses import replace
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

from oil_pocket_pumping import OUT, RPM, STEP, pocket_mask  # noqa: E402
from oil_pocket_volume import FULL_VANE_DEPTH, Pocket  # noqa: E402

from mochi.common.geometry import (  # noqa: E402
    AxialBands,
    RotaryGeometry,
    SwingBush,
    _mouth_cavity_polygon,
    _points_in_polygon,
    prescribed_state,
)
from mochi.film9.io import point_zone, write_dat  # noqa: E402

MM = 1e-3
X_LIM = (-9.5, 9.5)  # mm, same window for both crank angles so the groove travel shows
Y_LIM = (11.0, 39.5)
COLOURS = {
    "gas": "#ffffff",
    "cylinder": "#d9d9d9",
    "rotor": "#ead9b8",
    "bush": "#8c8c8c",
    "full_vane": "#3a3a3a",
    "oil_full": "#2f6db5",
    "oil_ledge": "#9cc3ea",
    "uncounted": "#e8a33d",
}


def window(geometry: RotaryGeometry, bands: AxialBands, theta: float) -> dict:
    """Cell categories on the pocket lattice, extended over the plot window."""

    st = prescribed_state(geometry, np.radians(theta))
    gx, gy = st.cutout_center_m
    r = geometry.cutout_radius_m
    lo = -r - 1e-3 + 0.5 * STEP  # first cell centre of the pocket lattice (groove-local)
    ix = np.arange(np.floor((X_LIM[0] * MM - gx - lo) / STEP), np.ceil((X_LIM[1] * MM - gx - lo) / STEP))
    iy = np.arange(np.floor((Y_LIM[0] * MM - gy - lo) / STEP), np.ceil((Y_LIM[1] * MM - gy - lo) / STEP))
    lx, ly = np.meshgrid(lo + ix * STEP, lo + iy * STEP)
    x, y = lx + gx, ly + gy
    bore = x * x + y * y <= geometry.cylinder_radius_m**2
    rx, ry = st.rotor_center_m
    in_rotor = np.hypot(x - rx, y - ry) <= geometry.rotor_radius_m
    cavity = _mouth_cavity_polygon(geometry, np.radians(theta), None)
    in_cavity = np.zeros(x.shape, dtype=bool)
    in_cavity[in_rotor] = _points_in_polygon(x[in_rotor], y[in_rotor], cavity)
    in_groove = lx * lx + ly * ly <= r * r
    bush = SwingBush().occupies(x, y, (gx, gy))
    slot = np.abs(x) <= 0.5 * geometry.vane_width_m
    step_y = geometry.cylinder_radius_m - bands.full_vane_depth_m
    full_vane = slot & (y >= step_y) & bore
    # Oil cells and their counted height are taken from pocket_mask itself, placed on the
    # window by lattice index, so the picture shows exactly the cells the volume integral sums.
    m = pocket_mask(geometry, bands, theta)
    n = m["oil"].shape[0]
    rows = slice(int(-iy[0]), int(-iy[0]) + n)
    cols = slice(int(-ix[0]), int(-ix[0]) + n)
    oil = np.zeros(x.shape, dtype=bool)
    oil[rows, cols] = m["oil"]
    height = np.zeros(x.shape)
    height[rows, cols] = m["height"]
    assert np.allclose(x[rows, cols], m["x"], atol=1e-9) and np.allclose(y[rows, cols], m["y"], atol=1e-9)
    ledge = height < geometry.cylinder_height_m - 1e-9
    cat = np.zeros(x.shape, dtype=int)  # 0 gas
    cat[~bore] = 1
    cat[in_rotor & ~in_cavity & ~in_groove] = 2
    cat[bush] = 3
    cat[full_vane] = 4
    counted = oil & slot
    cat[counted & ~ledge] = 5
    cat[counted & ledge] = 6
    cat[oil & ~slot] = 7  # groove-bottom gaps outside the slot: drawn, not counted
    return {
        "x": x,
        "y": y,
        "cat": cat,
        "oil": oil,
        "height": height,
        "groove": (gx, gy),
        "tip_y": st.vane_tip_m[1],
        "step_y": step_y,
        "mask": m,
        "counted": counted,
    }


def main() -> int:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import ListedColormap
    from matplotlib.lines import Line2D
    from matplotlib.patches import Circle, Patch, Rectangle

    plt.rcParams["font.family"] = ["Times New Roman", "Malgun Gothic"]
    plt.rcParams["mathtext.fontset"] = "stix"
    plt.rcParams["axes.unicode_minus"] = False
    plt.rcParams["font.size"] = 12
    geometry = replace(RotaryGeometry.default(), frequency_hz=RPM / 60.0)
    bands = AxialBands(full_vane_depth_m=FULL_VANE_DEPTH)  # dug section 11 mm
    summary = json.loads((OUT / "volume_1um.json").read_text(encoding="utf-8"))
    pk = Pocket(geometry)
    cmap = ListedColormap([COLOURS[k] for k in COLOURS])
    kr = {"family": "Malgun Gothic", "size": 10}
    checks = {}
    for stem, key, word in (("vmin", "theta_V_min_deg", "최소"), ("vmax", "theta_V_max_deg", "최대")):
        theta = float(summary[key])
        w = window(geometry, bands, theta)
        parts = pk.volume(theta)
        vol = parts["total"]
        raster = float((w["counted"] * w["height"]).sum()) * STEP * STEP
        checks[stem] = {"theta_deg": theta, "V_o_1um_cm3": vol * 1e6, "V_o_raster_25um_cm3": raster * 1e6,
                        "dug_cm3": parts["dug"] * 1e6, "bottom_cm3": parts["bottom"] * 1e6,
                        "outside_slot_not_counted_cm3": parts["outside_slot"] * 1e6}

        x_mm, y_mm = w["x"] * 1e3, w["y"] * 1e3
        fig, ax = plt.subplots(figsize=(4.6, 3.6), dpi=250)
        ext = (x_mm[0, 0] - 12.5e-3, x_mm[0, -1] + 12.5e-3, y_mm[0, 0] - 12.5e-3, y_mm[-1, 0] + 12.5e-3)
        ax.imshow(w["cat"], origin="lower", extent=ext, cmap=cmap, vmin=-0.5, vmax=7.5,
                  interpolation="nearest")
        gx, gy = (c * 1e3 for c in w["groove"])
        r_mm = geometry.cutout_radius_m * 1e3
        ax.add_patch(Circle((gx, gy), r_mm, fill=False, lw=0.8, ec="k"))
        ax.plot([gx], [gy], marker="+", ms=7, mew=1.0, color="k")
        half = 0.5 * geometry.vane_width_m * 1e3
        tip, step = w["tip_y"] * 1e3, w["step_y"] * 1e3
        ax.add_patch(Rectangle((-half, tip), 2 * half, step - tip, fill=False, lw=1.0, ls="--",
                               ec="#c0392b"))
        a = np.linspace(-0.4, 0.4, 200)
        rb = geometry.cylinder_radius_m * 1e3
        ax.plot(rb * np.sin(a), rb * np.cos(a), "k-", lw=0.8)
        ax.set_xlim(*X_LIM)
        ax.set_ylim(*Y_LIM)
        ax.set_aspect("equal")
        ax.set_xlabel(r"$x$ (mm)")
        ax.set_ylabel(r"$y$ (mm)")
        ax.set_title(rf"$\theta$ = {theta:.0f}°,  $V_o$ = {vol * 1e6:.3f} cm³ ({word})",
                     fontfamily="Malgun Gothic", fontsize=11)
        handles = [
            Patch(fc=COLOURS["oil_ledge"], label="오일 공간 (레지 사이 16.2 mm)"),
            Patch(fc=COLOURS["oil_full"], label="오일 공간 (팁 아래 21 mm)"),
            Patch(fc=COLOURS["uncounted"], label="슬롯 밖 홈 바닥 틈 (제외)"),
            Patch(fc=COLOURS["bush"], label="부시 조각"),
            Patch(fc=COLOURS["full_vane"], label="베인 전체 두께"),
            Line2D([], [], color="#c0392b", ls="--", lw=1.0, label="베인 파인 구간 (11 mm)"),
            Patch(fc=COLOURS["rotor"], ec="0.6", lw=0.5, label="롤러"),
            Patch(fc=COLOURS["cylinder"], ec="0.6", lw=0.5, label="실린더"),
            Patch(fc=COLOURS["gas"], ec="0.6", lw=0.5, label="챔버 (가스)"),
            Line2D([], [], color="k", lw=0.8, label="홈 원, + 홈 중심"),
        ]
        ax.legend(handles=handles, loc="center left", bbox_to_anchor=(1.03, 0.5), frameon=False,
                  prop=kr, handlelength=1.4, borderaxespad=0.0)
        fig.tight_layout()
        fig.savefig(OUT / f"pocket_shape_{stem}.png", bbox_inches="tight", facecolor="white")
        plt.close(fig)

        o = w["counted"]
        write_dat(
            OUT / f"pocket_shape_{stem}.dat",
            ["x_mm", "y_mm", "height_mm"],
            [point_zone(f"oil_cells_theta{theta:.0f}", [w["x"][o] * 1e3, w["y"][o] * 1e3,
                                                        w["height"][o] * 1e3])],
            title=f"Oil pocket cells at theta = {theta:.0f} deg (V_o {stem[1:]}), 25 um raster "
            "(illustration; volume from 1 um columns), vane-width slot only, "
            "global frame (cylinder centre origin, vane on +y), dug vane section 11 mm",
        )
    print(json.dumps(checks, indent=1, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
