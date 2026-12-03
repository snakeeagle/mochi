"""Chamfer maps of the two bush pieces, from the flat-datum rebuild of all microscope photos.

    python scripts/chamfer_map_bush.py

Input: results/chamfer_profile/flat_datum/rebuild_<part>/<part>_rebuilt_contour.dat and
<part>_rebuild_summary.json (scripts/flat_datum_rebuild.py, 2026-11-16/17): every photo placed in
the drawing frame (flat datum), edge points projected on the drawing outline, 0.1 mm bins of the
outline arc length s, median over photos. s runs from the lower end of the flat: lower fillet ->
arc (bottom to top) -> upper fillet -> flat (top to bottom).
Outputs -> results/chamfer_profile/chamfer_map/bush/
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from mochi.film9.io import point_zone, write_dat  # noqa: E402

FD = ROOT / "results" / "chamfer_profile" / "flat_datum"
OUT = ROOT / "results" / "chamfer_profile" / "chamfer_map" / "bush"
LABEL = {"Bush_suc": "흡입 부시", "Bush_dis": "토출 부시"}


def read_dat(path):
    lines = path.read_text(encoding="utf-8").splitlines()
    names = lines[1].split("=", 1)[1].replace('"', " ").split()
    rows = [list(map(float, ln.split())) for ln in lines[3:] if ln.strip() and not ln.startswith(("ZONE", "TITLE", "VAR", "DATASET"))]
    a = np.array(rows)
    return {n: a[:, i] for i, n in enumerate(names)}


def main():
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    kr = "Malgun Gothic"
    plt.rcParams.update({"font.family": ["Times New Roman", kr], "mathtext.fontset": "stix",
                         "axes.unicode_minus": False, "font.size": 11, "axes.grid": True,
                         "grid.color": "#dddddd", "grid.linewidth": 0.6})
    OUT.mkdir(parents=True, exist_ok=True)
    zones, summary = [], {}
    for part in ("Bush_suc", "Bush_dis"):
        d = read_dat(FD / f"rebuild_{part}" / f"{part}_rebuilt_contour.dat")
        meta = json.loads((FD / f"rebuild_{part}" / f"{part}_rebuild_summary.json").read_text(encoding="utf-8"))
        mk = meta["marks"]
        s, w, n, sp = d["s_mm"], d["w_um"], d["n_photos"], d["w_spread_um"]
        fig, ax = plt.subplots(figsize=(7.6, 4.4))
        for a, b, c in ((0, mk["fillet_lo_end"], "#f3e8f7"), (mk["arc_end"], mk["fillet_hi_end"], "#f3e8f7")):
            ax.axvspan(a, b, color=c, zorder=0)
        ok = n >= 2
        ax.plot(s[~ok], w[~ok], ".", ms=3, color="#bbbbbb", label="사진 1장")
        ax.plot(s[ok], w[ok], ".", ms=3, color="#257de0", label="사진 2장 이상 (중앙값)")
        ax.text(0.5 * (mk["fillet_lo_end"] + mk["arc_end"]), 0.97, "원호", transform=ax.get_xaxis_transform(),
                ha="center", va="top", fontfamily=kr)
        ax.text(0.5 * (mk["fillet_hi_end"] + mk["L"]), 0.97, "평면", transform=ax.get_xaxis_transform(),
                ha="center", va="top", fontfamily=kr)
        ax.set_xlim(0, mk["L"])
        ax.set_ylim(0, max(380, np.nanmax(w) * 1.1))
        ax.set_xlabel("윤곽 길이 $s$ (mm, 아래 필렛 → 원호 → 위 필렛 → 평면)", fontfamily=kr)
        ax.set_ylabel("모따기 폭 $w$ (µm)", fontfamily=kr)
        ax.set_title(f"{LABEL[part]} 모따기 지도 (연보라: 필렛)", fontsize=11, fontfamily=kr)
        ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.16), ncol=2, frameon=False, prop={"family": kr, "size": 9.5})
        fig.savefig(OUT / f"{part}_w_of_s.png", dpi=200, bbox_inches="tight")
        plt.close(fig)
        zones.append(point_zone(part, [s, w, sp, n, d["x_wall_mm"], d["y_wall_mm"], d["x_edge_mm"], d["y_edge_mm"]]))
        seg = {"arc": (s > mk["fillet_lo_end"]) & (s < mk["arc_end"]), "flat": s > mk["fillet_hi_end"]}
        summary[part] = dict(
            marks=mk,
            coverage_any=meta["coverage_any"], coverage_2plus=meta["coverage_2plus"],
            photo_spread_med_um=meta["w_spread_med"], photo_spread_p90_um=meta["w_spread_p90"],
            **{f"w_{k}_med_um": float(np.nanmedian(w[v])) for k, v in seg.items()},
            **{f"w_{k}_p10_p90_um": [float(np.nanpercentile(w[v], 10)), float(np.nanpercentile(w[v], 90))] for k, v in seg.items()},
        )
    write_dat(OUT / "bush_chamfer_map.dat",
              ["s_mm", "w_um", "w_spread_um", "n_photos", "x_wall_mm", "y_wall_mm", "x_edge_mm", "y_edge_mm"], zones,
              title="Bush chamfer width along the drawing outline (flat-datum rebuild, 0.1 mm bins)")
    (OUT / "bush_summary.json").write_text(json.dumps(summary, indent=1), encoding="utf-8")
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
