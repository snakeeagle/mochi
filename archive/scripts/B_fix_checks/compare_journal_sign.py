"""Before/after comparison of the 2026-10-08 crank-pin journal sign fix.

The crank angle advances clockwise and the rotor orientation counter-clockwise; the journal
model had treated the rotor spin as if it were in the shaft's sense. Fixed: shear speed
``omega(1 + dphi/dtheta)``, Ocvirk entrainment clockwise, journal friction torque always
dragging the rotor clockwise. Inputs are two ``run_production_orbit.py`` saves.

Usage::

    python scripts/compare_journal_sign.py results/data/journal_sign/orbit_before.npz \
        results/data/journal_sign/orbit_after.npz

Writes one plot per file to ``results/journal_sign/`` and the numbers behind them to
``results/data/journal_sign/comparison.dat``.
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from mochi.film9.io import point_zone, write_dat  # noqa: E402

OUT = ROOT / "results" / "journal_sign"
BEFORE, AFTER = "#9aa5b1", "#c0392b"
KR = "Malgun Gothic"

#: (npz key, label, scale, unit)
SERIES = (
    ("eccentricity_x_m", r"$e_{cx}$", 1e6, "µm"),
    ("eccentricity_y_m", r"$e_{cy}$", 1e6, "µm"),
    ("rotor_attitude_deviation_rad", r"$\delta\varphi_r$", 1e6, "µrad"),
    ("seal_normal_force_n", r"실링 법선력 $N_c$", 1.0, "N"),
    ("in_curved_separation_m", r"흡입측 곡면 최소 분리", 1e6, "µm"),
    ("out_curved_separation_m", r"토출측 곡면 최소 분리", 1e6, "µm"),
    ("in_flat_separation_m", r"흡입측 평면 최소 분리", 1e6, "µm"),
    ("out_flat_separation_m", r"토출측 평면 최소 분리", 1e6, "µm"),
    ("in_piece_attitude_rad", r"$\varphi_s$", 1e6, "µrad"),
    ("out_piece_attitude_rad", r"$\varphi_d$", 1e6, "µrad"),
)


def _theta_deg(z) -> tuple[np.ndarray, np.ndarray]:
    th = np.degrees(np.mod(z["crank_angle_rad"], 2 * np.pi))
    order = np.argsort(th)
    return th[order], order


def main(argv: list[str]) -> int:
    a, b = np.load(argv[0]), np.load(argv[1])
    plt.rcParams["font.family"] = ["Times New Roman", "Malgun Gothic"]
    # Labels mixing Hangul and $...$ need fontfamily=KR explicitly (mathtext has no fallback).
    plt.rcParams["mathtext.fontset"] = "stix"
    OUT.mkdir(parents=True, exist_ok=True)
    th_a, oa = _theta_deg(a)
    th_b, ob = _theta_deg(b)
    cols = [th_a]
    names = ["theta_deg"]
    for key, label, scale, unit in SERIES:
        ya, yb = a[key][oa] * scale, b[key][ob] * scale
        fig, ax = plt.subplots(figsize=(6.0, 3.4))
        ax.plot(th_a, ya, color=BEFORE, lw=1.6, label="수정 전")
        ax.plot(th_b, yb, color=AFTER, lw=1.4, label="수정 후")
        ax.set_xlim(0, 360)
        ax.set_xticks(range(0, 361, 90))
        ax.set_xlabel(r"크랭크각 $\theta$ (°)", fontfamily=KR)
        ax.set_ylabel(f"{label} ({unit})", fontfamily=KR)
        ax.legend(frameon=False, prop={"family": KR, "size": 9}, loc="best")
        fig.tight_layout()
        fig.savefig(OUT / f"{key}.png", dpi=200)
        plt.close(fig)
        cols += [ya, np.interp(th_a, th_b, yb)]
        tag = "um" if unit == "µm" else ("urad" if unit == "µrad" else "N")
        names += [f"{key}_before_{tag}", f"{key}_after_{tag}"]
    # journal orbit e_c in the x-y plane
    fig, ax = plt.subplots(figsize=(4.4, 4.4))
    for z, o, c, lab in ((a, oa, BEFORE, "수정 전"), (b, ob, AFTER, "수정 후")):
        ax.plot(z["eccentricity_x_m"][o] * 1e6, z["eccentricity_y_m"][o] * 1e6, color=c, lw=1.4, label=lab)
    ax.add_patch(plt.Circle((0, 0), float(a["journal_clearance_m"]) * 1e6, fill=False, ls="--", color="#000000", lw=0.8))
    ax.set_aspect("equal")
    ax.set_xlabel(r"$e_{cx}$ (µm)")
    ax.set_ylabel(r"$e_{cy}$ (µm)")
    ax.legend(frameon=False, prop={"family": KR, "size": 9}, loc="upper right")
    fig.tight_layout()
    fig.savefig(OUT / "journal_orbit.png", dpi=200)
    plt.close(fig)
    write_dat(
        ROOT / "results" / "data" / "journal_sign" / "comparison.dat",
        names,
        [point_zone("production orbit 1800 rpm, before vs after journal sign fix", cols)],
        title="Crank-pin journal sign fix (2026-10-08): per-angle before/after",
    )
    print("wrote", OUT)
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
