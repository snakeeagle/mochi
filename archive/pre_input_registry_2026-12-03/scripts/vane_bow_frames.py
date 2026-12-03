"""Is the bow of the vane flanks the same in every frame? Dark-gap edges of several frames.

    python scripts/vane_bow_frames.py ["field_kit/results/Pressure condition 2/2700 RPM"] [number of frames]

The vane does not move, so a bow fixed in the image (optics) repeats in every frame, while one made
by the lighting or by the bush next to the flank changes with the crank angle. For N frames spread
evenly over the marked cycle: the dark-gap onset (scripts/vane_dark_frame.py, q = 0.2, 9-row
blocks) of both flanks, the two-parallel-line fit of each frame, its residual per flank and the
local width per block. Compared with the mean over the frames: frame-to-frame scatter against the
size of the bow, and each frame's correlation with the mean. Writes a work folder (bench/runs.py
naming), each PNG with its Tecplot .dat.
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

Q = 0.2
NB = 9
GRID = np.arange(100, 1000, 10.0)  # common image rows for the comparison


def frame_bow(img, rois, f):
    man = fit_frame(rois, f)
    res, _ = run_blocks(img, man, NB)
    j = QS.index(Q) + 1
    pts = {v: res[v][~np.isnan(res[v][:, j])][:, [j, 0]] for v in FLANKS}
    ft = two_lines(pts)
    h = np.hypot(1.0, ft["b"])
    curve = {}
    for v in FLANKS:
        y, e = pts[v][:, 1], ft["resid"][v]
        curve[v] = np.interp(GRID, y, e, left=np.nan, right=np.nan)
    # local width: perpendicular distance between the two edge curves at the same row
    cd = np.interp(GRID, pts["Vane_D"][:, 1], pts["Vane_D"][:, 0], left=np.nan, right=np.nan)
    cs = np.interp(GRID, pts["Vane_S"][:, 1], pts["Vane_S"][:, 0], left=np.nan, right=np.nan)
    curve["width"] = (cs - cd) / h
    return ft, curve


def main(argv: list[str]) -> int:
    case = (
        Path(argv[0]).resolve()
        if argv
        else ROOT / "field_kit" / "results" / "Pressure condition 2" / "2700 RPM"
    )
    n = int(argv[1]) if len(argv) > 1 else 10
    t0 = time.time()
    bmp, rois, frames = B.load(case)
    pick = [frames[i] for i in np.linspace(0, len(frames) - 1, n).round().astype(int)]
    s = F.load_settings(ROOT / "field_kit" / "settings.json", bmp)
    files = F.frame_files(bmp, s)
    fits, curves = [], []
    for f in pick:
        img = F.read_frame(files[f], s).astype(float)
        ft, c = frame_bow(img, rois, f)
        fits.append(ft)
        curves.append(c)
        print(f"  frame {f + 1:2d}: width {ft['width_px']:.2f} px, slope {ft['b']:.5f}")

    out = R.new_dir(case, R.name("vane_bow", n, f"q{Q:g}"))
    plt = F._pyplot()
    plt.rcParams["font.size"] = 11
    import matplotlib as mpl

    cmap = mpl.colormaps["viridis"]
    summary = {}
    for key, lab, ylab in (
        ("Vane_D", "토출 쪽 측면", "직선에서 벗어난 양 (px)"),
        ("Vane_S", "흡입 쪽 측면", "직선에서 벗어난 양 (px)"),
        ("width", "베인 폭", "국소 폭 (px)"),
    ):
        a = np.array([c[key] for c in curves])
        mean = np.nanmean(a, 0)
        fig, ax = plt.subplots(figsize=(6.4, 3.8))
        for i, (f, row) in enumerate(zip(pick, a, strict=True)):
            ax.plot(GRID, row, "-", lw=0.8, color=cmap(i / max(1, n - 1)), label=f"프레임 {f + 1}")
        ax.plot(GRID, mean, "k-", lw=1.8, label="평균")
        ax.set_xlabel("영상 세로 위치 (px)")
        ax.set_ylabel(ylab)
        ax.set_title(lab, fontsize=11)
        ax.legend(loc="center left", bbox_to_anchor=(1.01, 0.5), frameon=False, fontsize=8)
        fig.tight_layout()
        fig.savefig(out / f"bow_{key}.png", dpi=170)
        plt.close(fig)
        F._write_table(
            out / f"bow_{key}",
            f"{lab}: dark-gap edge (q = {Q}, {NB}-row blocks) "
            + ("minus each frame's parallel-line fit" if key != "width" else "local width")
            + f" (px) at common rows; columns = frames {', '.join(str(f + 1) for f in pick)}, mean",
            ["row_px"] + [f"frame{f + 1}" for f in pick] + ["mean"],
            np.c_[GRID, a.T, mean].tolist(),
        )
        ok = ~np.isnan(a).any(0)
        scatter = np.sqrt(np.nanmean((a[:, ok] - mean[ok]) ** 2))
        corr = [float(np.corrcoef(r[ok], mean[ok])[0, 1]) for r in a]
        summary[key] = (np.ptp(mean[ok]), np.std(mean[ok]), scatter, corr, mean, a)

    print(f"{n} frames: {', '.join(str(f + 1) for f in pick)}")
    w = np.array([ft["width_px"] for ft in fits])
    print(f"  line-fit width {w.mean():.2f} +- {w.std():.2f} px (min {w.min():.2f}, max {w.max():.2f})")
    for key in ("Vane_D", "Vane_S", "width"):
        pp, sd, sc, corr, *_ = summary[key]
        print(f"  {key:6s}: mean bow p-p {pp:.2f} px (SD {sd:.2f}); frame-to-frame scatter about the "
              f"mean {sc:.2f} px; correlation with the mean {min(corr):.2f}..{max(corr):.2f}")
    mean_w, a_w = summary["width"][4], summary["width"][5]
    for lo in range(100, 1000, 100):
        m = (GRID >= lo) & (GRID < lo + 100)
        v = np.nanmean(a_w[:, m], 1)
        print(f"  rows {lo:4d}-{lo + 99:4d}: width {np.nanmean(mean_w[m]):.1f} px, frame SD {np.nanstd(v):.2f}")
    R.record(
        out,
        "vane_bow",
        t0,
        {"rpm": 2700},
        frames=n,
        note=f"베인 측면 휨 프레임 비교 (어두운 경계 q={Q}); 폭 휨 p-p {summary['width'][0]:.1f} px, "
        f"프레임 간 산포 {summary['width'][2]:.2f} px",
    )
    print(f"wrote {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
