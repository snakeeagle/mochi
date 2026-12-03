"""Schematic of the flat-film solution domain on the stepped vane, (s, z) plane at BDC.

The bush flat is wetted over the flank length L_f (s, mouth side +). Below the vane's
full-thickness depth (15.4 mm from the bore, PHYSICS.md 3.3) only the two 2.4 mm ledges carry a
film; the 16.2 mm between them opens to the recess at 4.0 MPa (user, 2026-10-09). At theta = 180 deg
71 % of the wetted length lies on the ledges (36 % on average over the cycle), computed from
``prescribed_state`` and ``flat_contact_length_m`` exactly as the model places the pad.

Usage::

    python scripts/stepped_vane_domain_figure.py
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Rectangle

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from mochi.common.films import full_flat_contact_length_m  # noqa: E402
from mochi.common.geometry import (  # noqa: E402
    AxialBands,
    RotaryGeometry,
    SwingBush,
    prescribed_state,
    vane_tip_round,
)

OUT = ROOT / "results" / "stepped_vane"
KR = "Malgun Gothic"
MM = 1.0e3


def main() -> int:
    plt.rcParams["font.family"] = ["Times New Roman", KR]
    plt.rcParams["mathtext.fontset"] = "stix"
    geometry, bush, bands = RotaryGeometry.default(), SwingBush(), AxialBands()
    height = geometry.cylinder_height_m * MM
    ledge = bands.ledge_thickness_m * MM
    y_step = geometry.cylinder_radius_m - bands.full_vane_depth_m
    half = 0.5 * full_flat_contact_length_m(bush)
    _, flank_top, _, _ = vane_tip_round(geometry)
    groove_y = prescribed_state(geometry, np.pi).cutout_center_m[1]
    lower, upper = max(groove_y - half, flank_top), groove_y + half
    s0, s1, s_step = 0.0, (upper - lower) * MM, (y_step - lower) * MM

    fig, ax = plt.subplots(figsize=(5.4, 4.6))
    film, recess = "#cfe0f3", "#f3d9c4"
    ax.add_patch(Rectangle((s_step, 0.0), s1 - s_step, height, fc=film, ec="#1f4e79", lw=1.0))
    for z0 in (0.0, height - ledge):
        ax.add_patch(Rectangle((s0, z0), s_step - s0, ledge, fc=film, ec="#1f4e79", lw=1.0))
    ax.add_patch(
        Rectangle((s0, ledge), s_step - s0, height - 2 * ledge, fc=recess, ec="#c0392b", lw=1.0,
                  hatch="///")  # fmt: skip
    )
    ax.plot([s_step, s_step], [-1.0, height], color="#000000", ls="--", lw=0.8)
    ax.text(0.5 * (s0 + s_step), 0.5 * height, "리세스 4.0 MPa\n(막 없음)", ha="center",
            va="center", fontfamily=KR, fontsize=10, color="#c0392b",
            bbox={"fc": "white", "ec": "none", "pad": 1.5})  # fmt: skip
    for z in (0.5 * ledge, height - 0.5 * ledge):
        ax.text(0.5 * (s0 + s_step), z, "단(ledge) 2.4 mm", ha="center", va="center",
                fontfamily=KR, fontsize=9)  # fmt: skip
    ax.annotate("전체 두께 구간\n(막 높이 $H$ = 21 mm)", xy=(0.5 * (s_step + s1), 0.5 * height),
                xytext=(s1 + 1.0, 0.5 * height), ha="left", va="center", fontfamily=KR,
                fontsize=9, arrowprops={"arrowstyle": "->", "lw": 0.8})  # fmt: skip
    ax.annotate("단차 (내경에서 깊이 15.4 mm)", xy=(s_step, height), xytext=(s_step, height + 2.0),
                ha="center", fontfamily=KR, fontsize=9,
                arrowprops={"arrowstyle": "->", "lw": 0.8})  # fmt: skip
    ax.set_xlim(s0 - 0.6, s1 + 7.0)
    ax.set_ylim(-1.0, height + 3.6)
    ax.set_xlabel(r"$s$ (mm, 베인 따라 마우스 쪽 +)", fontfamily=KR)
    ax.set_ylabel(r"$z$ (mm, 축 방향)", fontfamily=KR)
    ax.set_aspect("equal")
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    fig.tight_layout()
    OUT.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT / "flat_film_domain_bdc.png", dpi=200)
    plt.close(fig)
    print(f"wrote {OUT / 'flat_film_domain_bdc.png'}: L_f {s1:.2f} mm, step at s = {s_step:.2f} mm "
          f"({s_step / s1 * 100:.0f} % on the ledges)")  # fmt: skip
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
