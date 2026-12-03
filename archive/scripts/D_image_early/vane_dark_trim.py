"""Vane width of one frame from the dark-gap edges, leaving out the locally distorted parts.

    python scripts/vane_dark_trim.py ["field_kit/results/Pressure condition 2/2700 RPM"] [frame] [cut px] [q]

The dark-gap onset of every image row (scripts/vane_dark_frame.py, level q = 0.2) gets the
two-parallel-line fit (one slope); rows farther than CUT px (3) from their line are dropped and
the fit repeated until the kept set no longer changes. Writes a work folder (bench/runs.py
naming): the frame at its original size as BMP with the edge pixel of every row marked red (kept)
or white (dropped), the kept / dropped edges vs row (PNG), each with a Tecplot .dat.
"""

from __future__ import annotations

import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / "scripts"), str(ROOT / "src")]

import blue_contour_analysis as B  # noqa: E402
from vane_dark_frame import QS, run_blocks  # noqa: E402
from vane_edge_frame import two_lines  # noqa: E402
from vane_fit_frame import FLANKS, fit_frame  # noqa: E402

from bench import field as F  # noqa: E402
from bench import runs as R  # noqa: E402


def trim_fit(pts: dict, cut: float, max_iter: int = 50) -> tuple[dict, dict, int]:
    """pts: flank -> (col, row). Repeat the two-line fit without rows beyond ``cut`` px."""

    keep = {v: np.ones(len(p), bool) for v, p in pts.items()}
    for it in range(1, max_iter + 1):
        ft = two_lines({v: p[keep[v]] for v, p in pts.items()})
        h = np.hypot(1.0, ft["b"])
        new = {
            v: np.abs((p[:, 0] - ft["a"][v] - ft["b"] * p[:, 1]) / h) <= cut
            for v, p in pts.items()
        }
        if all((new[v] == keep[v]).all() for v in pts):
            return ft, keep, it
        keep = new
    return ft, keep, max_iter


def main(argv: list[str]) -> int:
    case = (
        Path(argv[0]).resolve()
        if argv
        else ROOT / "field_kit" / "results" / "Pressure condition 2" / "2700 RPM"
    )
    nr = int(argv[1]) if len(argv) > 1 else 1
    cut = float(argv[2]) if len(argv) > 2 else 3.0
    q = float(argv[3]) if len(argv) > 3 else 0.2
    t0 = time.time()
    bmp, rois, frames = B.load(case)
    f = frames[nr - 1]
    man = fit_frame(rois, f)
    cal = B.calibrate(rois, frames)
    s_stroke = B.stroke_check(rois, frames, cal)["scale_stroke_um"]
    s = F.load_settings(ROOT / "field_kit" / "settings.json", bmp)
    src = F.frame_files(bmp, s)[f]
    img = F.read_frame(src, s)
    res, _ = run_blocks(img.astype(float), man, 1)
    j = QS.index(q) + 1
    pts = {v: res[v][~np.isnan(res[v][:, j])][:, [j, 0]] for v in FLANKS}
    full = two_lines(pts)
    ft, keep, it = trim_fit(pts, cut)

    out = R.new_dir(case, R.name("vane_trim", 1, f"frame{nr}", f"cut{cut:g}", f"q{q:g}"))
    from PIL import Image

    rgb = np.repeat(img[:, :, None], 3, axis=2).copy()
    tab = []
    for v in FLANKS:
        p = pts[v]
        for (c, r), k in zip(p, keep[v], strict=True):
            rgb[int(r), int(round(c))] = (255, 0, 0) if k else (255, 255, 255)
            tab.append([0 if v == "Vane_D" else 1, float(r), float(c), int(k)])
    Image.fromarray(rgb).save(out / f"{src.stem}_vane_edges.bmp")
    F._write_table(
        out / "vane_edges",
        f"Frame {nr} ({src.name}): dark-gap onset per row (q = {q}), image px; flank 0 = discharge, "
        f"1 = suction; kept 1 = within {cut:g} px of the trimmed parallel-line fit",
        ["flank", "row_px", "col_px", "kept"],
        tab,
    )

    plt = F._pyplot()
    plt.rcParams["font.size"] = 11
    fig, ax = plt.subplots(figsize=(6.4, 3.8))
    h = np.hypot(1.0, ft["b"])
    tab = []
    for v, (lab, col) in FLANKS.items():
        p, k = pts[v], keep[v]
        e = (p[:, 0] - ft["a"][v] - ft["b"] * p[:, 1]) / h
        ax.plot(p[k, 1], e[k], ".", ms=2, color=col, label=f"{lab} 포함")
        ax.plot(p[~k, 1], e[~k], ".", ms=2, color="0.65", label="제외 (양쪽)" if v == "Vane_S" else None)
        tab += [[0 if v == "Vane_D" else 1, float(a), float(b), int(c)]
                for a, b, c in zip(p[:, 1], e, k, strict=True)]
    for y in (-cut, cut):
        ax.axhline(y, color="k", ls="--", lw=0.6)
    ax.set_xlabel("영상 세로 위치 (px)")
    ax.set_ylabel("맞춘 직선에서 벗어난 양 (px)")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=3, frameon=False, fontsize=9,
              markerscale=4)
    fig.tight_layout()
    fig.savefig(out / "trim_residual.png", dpi=170)
    plt.close(fig)
    F._write_table(
        out / "trim_residual",
        f"Frame {nr}: dark-gap onset minus the trimmed parallel-line fit (px), kept 1 / dropped 0",
        ["flank", "row_px", "resid_px", "kept"],
        tab,
    )

    print(f"frame {nr} ({src.name}), q {q}, cut {cut} px, {it} iterations")
    for v in FLANKS:
        k = keep[v]
        e = ft["resid"][v]
        print(f"  {v}: rows {len(k)}, kept {k.sum()} ({k.mean() * 100:.0f} %), kept RMS "
              f"{np.sqrt(np.mean(e**2)):.2f} px")
    print(f"  all rows : width {full['width_px']:.2f} px, slope {full['b']:.5f}")
    print(f"  trimmed  : width {ft['width_px']:.2f} px, slope {ft['b']:.5f} -> "
          f"{B.VANE_VISIBLE_MM / ft['width_px'] * 1e3:.3f} um/px for 7.798 mm; "
          f"{ft['width_px'] * s_stroke / 1e3:.3f} mm at the stroke scale")
    print(f"  manual   : width {man['width_px']:.2f} px")
    R.record(
        out,
        "vane_trim",
        t0,
        {"rpm": 2700},
        frames=1,
        scale_um=B.VANE_VISIBLE_MM / ft["width_px"] * 1e3,
        note=f"프레임 {nr}, 어두운 경계 q={q}, ±{cut:g} px 밖 제외 반복 맞춤: 폭 {ft['width_px']:.2f} px "
        f"(전체 {full['width_px']:.2f}, 수동 {man['width_px']:.2f}); 포함 "
        + ", ".join(f"{v[5:]} {keep[v].mean() * 100:.0f}%" for v in FLANKS),
    )
    print(f"wrote {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
