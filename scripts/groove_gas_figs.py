"""Slide figure of the groove-arc gas fix: the three spans of the rotor groove arc (spec 5.1).

    PYTHONPATH=src python scripts/groove_gas_figs.py

Draws the rotor groove region at one crank angle (Pressure condition 2, theta = 270 deg, the
prescribed pose) with the groove arc coloured by what faces it: wetted lands Gamma_w (film /
linear), channel side Gamma_ch (crank-side pressure), chamber sides Gamma_m (the piece's chamber).
The piece outlines and the vane are drawn for orientation. The curved clearance is exaggerated
(x 20) so the gap between groove and piece is visible.
Writes results/groove_gas_fix/figures/groove_arc_regions.png (+ .dat).
"""

from __future__ import annotations

import sys
from dataclasses import replace
from math import radians, sin
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

import bush6_compare as C  # noqa: E402

import mochi.common.chamber as ch  # noqa: E402
from mochi.common.geometry import (  # noqa: E402
    MM,
    RotaryGeometry,
    SwingBush,
    prescribed_state,
    rotor_contour,
    vane_outline_mm,
)
from mochi.film9.io import point_zone, write_dat  # noqa: E402

OUT = ROOT / "results" / "groove_gas_fix" / "figures"
GEOM = replace(RotaryGeometry.default(), frequency_hz=60.0)
BUSH = SwingBush()
THETA_DEG = 270.0
EXAG = 20.0
COLORS = {"wet": "#2ca02c", "channel": "#7b3fa0", "mouth_in": "#1f4fbf", "mouth_out": "#d62728"}


def main() -> int:
    plt = C._plt()
    th = radians(THETA_DEG)
    st = prescribed_state(GEOM, th)
    gx, gy = st.cutout_center_m
    r = ch.groove_arc_regions(GEOM, th, BUSH)
    rg = GEOM.cutout_radius_m
    gap = rg - BUSH.piece_outer_radius_m
    fig, ax = plt.subplots(figsize=(3.3, 2.9))
    mat = np.asarray(rotor_contour(GEOM, th).material) / MM
    ax.fill(mat[:, 0], mat[:, 1], color="#e8e8e8", lw=0, zorder=0)
    ax.plot(np.r_[mat[:, 0], mat[0, 0]], np.r_[mat[:, 1], mat[0, 1]], color="#9a9a9a", lw=0.6, zorder=1)
    vx, vy = vane_outline_mm(GEOM, st.vane_tip_m[1])
    ax.fill(vx, vy, color="#cfcfcf", lw=0.6, ec="#7f7f7f", zorder=2)
    # pieces, radius shrunk by the exaggerated clearance so the gap shows
    half = BUSH.half_arc_rad()
    for side in (1.0, -1.0):
        cx = gx + side * BUSH.piece_shift_m
        rp = rg - EXAG * gap
        b = np.linspace(-half, half, 60)
        px = cx + side * rp * np.cos(b)
        py = gy + rp * np.sin(b)
        fx = cx + side * BUSH.flat_offset_m
        ax.fill(np.r_[px, fx, fx] / MM, np.r_[py, gy + rp * sin(half), gy - rp * sin(half)] / MM,
                color="#f2e3c6", ec="#a07a3a", lw=0.6, zorder=3)
    cols = {}
    spans = (("mouth_out", r.mouth_out, "챔버 쪽 $\\Gamma_m$ = 압축실"),
             ("wet", r.wet_out, "젖은 랜드 $\\Gamma_w$"),
             ("channel", r.channel, "채널 쪽 $\\Gamma_{ch}$ = 크랭크 쪽 압력"),
             ("wet", r.wet_in, None),
             ("mouth_in", r.mouth_in, "챔버 쪽 $\\Gamma_m$ = 흡입실"))
    for name, (a, b), label in spans:
        t = np.linspace(a, b, max(int((b - a) / radians(0.5)), 4))
        lw = 4.5 if name.startswith("mouth") else 3.2
        ax.plot((gx + rg * np.cos(t)) / MM, (gy + rg * np.sin(t)) / MM, color=COLORS[name], lw=lw,
                solid_capstyle="butt", label=label, zorder=5)
        cols[f"{name}_{len(cols)}_start_deg"] = np.array([np.degrees(a)])
        cols[f"{name}_{len(cols) - 1}_end_deg"] = np.array([np.degrees(b)])
    ax.plot([gx / MM], [gy / MM], "+", color="black", ms=6, zorder=6)
    ax.text(gx / MM + 0.4, gy / MM - 0.9, "$O_h$", fontsize=11)
    ax.set_xlim(gx / MM - 11.5, gx / MM + 11.5)
    ax.set_ylim(gy / MM - 10.5, gy / MM + 9.5)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0), fontsize=9, frameon=False, handlelength=1.4)
    C._save(fig, OUT / "groove_arc_regions.png", cols,
            f"groove arc regions (world deg about O_h), PC2 pose at theta = {THETA_DEG} deg")
    print(OUT / "groove_arc_regions.png")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
