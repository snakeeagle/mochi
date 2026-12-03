"""Oil-pocket volume on 1 um columns (2026-11-08).

    PYTHONPATH=src python scripts/oil_pocket_volume.py

Replaces the 25 um raster of ``oil_pocket_pumping.pocket_volume`` for the volume itself; the
pumping-flow and pressure results of that script are NOT regenerated here.

Pocket definition (user, 2026-11-08): the vane-width slot between the two bush pieces, inside
the groove circle and below the full-thickness vane, filled with oil at the crank-side pressure.
Counted height 16.2 mm above the vane tip (the dug section: the two 2.4 mm ledges are solid) and
21 mm below it (the groove bottom closed by the roller groove, reached only near BDC). Not
counted: the roller-face crank-side channels, and the groove-bottom gaps outside the slot
(bush-piece corner
fillets and the bush-groove film). Those gaps ride with the groove, so they are the same at every
crank angle; their volume is reported (``outside_slot_cm3``) but left out.

Each column of the slot, 1 um apart in x, is integrated exactly between the groove circle, the
vane tip and the full-thickness step. Bush pieces at the reference position (prescribed motion).

Outputs ``results/oil_pocket/``: ``pocket_volume_1um.png`` and ``.dat`` (V_o and its two height
bands against the crank angle), ``volume_1um.json``.
"""

from __future__ import annotations

import json
import sys
from dataclasses import replace
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from mochi.common.geometry import (  # noqa: E402
    AxialBands,
    RotaryGeometry,
    SwingBush,
    prescribed_state,
)
from mochi.film9.io import point_zone, write_dat  # noqa: E402

OUT = ROOT / "results" / "oil_pocket"
RPM = 3600.0
COLUMN = 1.0e-6  # column pitch (m)
FULL_VANE_DEPTH = 14.0e-3  # dug section 11 mm (user 2026-11-03)


class Pocket:
    def __init__(self, geometry: RotaryGeometry | None = None) -> None:
        self.g = geometry or replace(RotaryGeometry.default(), frequency_hz=RPM / 60.0)
        self.bands = AxialBands(full_vane_depth_m=FULL_VANE_DEPTH)
        b = SwingBush()
        self.shift = b.piece_shift_m
        self.Rp, self.fo, self.fr = b.piece_outer_radius_m, b.flat_offset_m, b.fillet_radius_m
        self.cx = self.fo + self.fr
        self.cy = np.sqrt((self.Rp - self.fr) ** 2 - self.cx**2)
        self.r = self.g.cutout_radius_m
        self.w2 = 0.5 * self.g.vane_width_m
        self.H = self.g.cylinder_height_m
        self.H_dug = self.bands.open_gap_m(self.g)
        self.step_y = self.g.cylinder_radius_m - FULL_VANE_DEPTH
        self.tip_y = prescribed_state(self.g, 0.0).vane_tip_m[1]

    def groove_centre(self, theta_deg: float) -> tuple[float, float]:
        return prescribed_state(self.g, np.radians(theta_deg)).cutout_center_m

    def _piece_low(self, x, px, py, side):
        """Lower boundary y of one bush piece in column x (nan where the piece is absent)."""

        lx = side * (x - px)
        out = np.full_like(x, np.nan)
        a = (lx >= self.cx) & (lx <= self.Rp)
        out[a] = py - np.sqrt(self.Rp**2 - lx[a] ** 2)
        f = (lx >= self.fo) & (lx < self.cx)
        out[f] = py - (self.cy + np.sqrt(np.maximum(self.fr**2 - (lx[f] - self.cx) ** 2, 0.0)))
        return out

    def volume(self, theta_deg: float) -> dict:
        """Slot oil (m3) split into the dug band (16.2 mm) and the groove bottom (21 mm)."""

        gx, gy = self.groove_centre(theta_deg)
        return self.volume_at(gx, gy, (gx + self.shift, gy), (gx - self.shift, gy))

    def volume_at(self, gx: float, gy: float, p_in, p_out) -> dict:
        """As ``volume``, for a given groove centre and IN / OUT piece centres (m), e.g. from a
        dynamic orbit. The pieces are taken unrotated (their attitude in the orbits is below
        2e-5 rad, about 0.2 um at the piece edge)."""

        x = np.arange(gx - self.r, gx + self.r, COLUMN) + 0.5 * COLUMN
        half = np.sqrt(np.maximum(self.r**2 - (x - gx) ** 2, 0.0))
        ybot, ytop = gy - half, gy + half
        slot = np.abs(x) <= self.w2
        top = np.where(slot, np.minimum(self.step_y, ytop), gy)
        for side, (px, py) in ((1.0, p_in), (-1.0, p_out)):
            low = self._piece_low(x, px, py, side)
            top = np.where(np.isnan(low), top, np.minimum(top, low))
        top = np.maximum(top, ybot)
        split = np.clip(self.tip_y, ybot, top)
        dug = float(((top - split) * self.H_dug * slot).sum() * COLUMN)
        bottom = float(((split - ybot) * self.H * slot).sum() * COLUMN)
        outside = float(((top - ybot) * self.H * ~slot).sum() * COLUMN)
        return {"dug": dug, "bottom": bottom, "total": dug + bottom, "outside_slot": outside}


def main() -> int:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    global COLUMN
    plt.rcParams["font.family"] = ["Times New Roman", "Malgun Gothic"]
    plt.rcParams["mathtext.fontset"] = "stix"
    plt.rcParams["axes.unicode_minus"] = False
    plt.rcParams["font.size"] = 13
    pk = Pocket()
    deg = np.arange(0.0, 360.0, 0.5)
    rows = [pk.volume(t) for t in deg]
    tot = np.array([r["total"] for r in rows]) * 1e6
    dug = np.array([r["dug"] for r in rows]) * 1e6
    bot = np.array([r["bottom"] for r in rows]) * 1e6
    outside = np.array([r["outside_slot"] for r in rows]) * 1e6
    i0, i1 = int(tot.argmin()), int(tot.argmax())
    keep = COLUMN
    COLUMN = 0.5 * keep  # pitch check at the two extremes
    half = {f"{deg[i]:g}": pk.volume(deg[i])["total"] * 1e6 for i in (i0, i1)}
    COLUMN = keep
    slope = np.gradient(np.concatenate([tot[-1:], tot, tot[:1]]), np.radians(0.5))[1:-1]
    summary = {
        "definition": "vane-width slot between the bush pieces, below the full-thickness vane; "
        "16.2 mm above the vane tip, 21 mm below; "
        "crank-side channels and outside-slot gaps not counted",
        "column_um": COLUMN * 1e6,
        "theta_step_deg": 0.5,
        "V_min_cm3": float(tot[i0]),
        "theta_V_min_deg": float(deg[i0]),
        "V_max_cm3": float(tot[i1]),
        "theta_V_max_deg": float(deg[i1]),
        "dV_cm3": float(tot[i1] - tot[i0]),
        "dug_band_cm3": {"at_min": float(dug[i0]), "at_max": float(dug[i1])},
        "groove_bottom_cm3": {"at_min": float(bot[i0]), "at_max": float(bot[i1])},
        "outside_slot_cm3_not_counted": {"min": float(outside.min()), "max": float(outside.max())},
        "half_pitch_check_cm3": half,
        "dVdtheta_max_cm3_per_rad": float(np.abs(slope).max()),
        "Q_max_cm3_s_at_rpm": float(np.abs(slope).max() * 2.0 * np.pi * RPM / 60.0),
    }
    (OUT / "volume_1um.json").write_text(json.dumps(summary, indent=1), encoding="utf-8")

    fig, ax = plt.subplots(figsize=(4.8, 3.0), dpi=200)
    ax.plot(deg, tot, "k-", lw=1.6, label="합계")
    ax.plot(deg, dug, "k--", lw=1.2, label="파인 구간 (16.2 mm)")
    ax.plot(deg, bot, "k:", lw=1.4, label="팁 아래 홈 바닥 (21 mm)")
    ax.set_xlim(0, 360)
    ax.set_xticks(range(0, 361, 90))
    ax.set_xlabel(r"크랭크각 $\theta$ (°)", fontfamily="Malgun Gothic")
    ax.set_ylabel(r"오일 공간 부피 $V_o$ (cm³)", fontfamily="Malgun Gothic")
    ax.grid(alpha=0.3)
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.01), ncol=3, frameon=False,
              prop={"family": "Malgun Gothic", "size": 9})
    fig.tight_layout()
    fig.savefig(OUT / "pocket_volume_1um.png")
    plt.close(fig)
    write_dat(
        OUT / "pocket_volume_1um.dat",
        ["theta_deg", "V_o_cm3", "V_dug_band_cm3", "V_groove_bottom_cm3",
         "V_outside_slot_not_counted_cm3"],
        [point_zone("pocket_volume_1um", [deg, tot, dug, bot, outside])],
        title="Oil pocket volume (vane-width slot), 1 um columns, prescribed motion, "
        "dug vane section 11 mm",
    )
    print(json.dumps(summary, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
