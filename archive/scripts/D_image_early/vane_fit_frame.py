"""Manual vane points of one frame and the two parallel lines (one shared slope) fitted to them.

    python scripts/vane_fit_frame.py ["field_kit/results/Pressure condition 2/2700 RPM"] [frame, 1-based]

The calibration rests on the visible vane width (7.798 mm) between the two straight flanks, so
this shows, for a single frame, which marked points count as straight (bench/manual._straight),
the fitted lines, the width in px with its standard error, and the residual of every point.
Writes a work folder (bench/runs.py naming): image + points + lines, residuals vs image row, each
PNG with its Tecplot .dat.
"""

from __future__ import annotations

import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / "scripts"), str(ROOT / "src")]

import blue_contour_analysis as B  # noqa: E402

from bench import field as F  # noqa: E402
from bench import manual as M  # noqa: E402
from bench import runs as R  # noqa: E402

FLANKS = {"Vane_D": ("토출 쪽 측면", "#c0392b"), "Vane_S": ("흡입 쪽 측면", "#1f6fb4")}


def fit_frame(rois: dict, f: int) -> dict:
    """Two lines col = a_v + b row with one slope b, least squares on the straight points."""

    pts = {v: rois[v][f] for v in FLANKS}
    keep = {v: M._straight(p) for v, p in pts.items()}
    names = list(FLANKS)
    a = np.vstack(
        [
            np.c_[np.eye(len(names))[np.full(len(keep[v]), i)], keep[v][:, 1]]
            for i, v in enumerate(names)
        ]
    )
    y = np.concatenate([keep[v][:, 0] for v in names])
    sol, *_ = np.linalg.lstsq(a, y, rcond=None)
    e = y - a @ sol
    dof = len(y) - a.shape[1]
    cov = np.linalg.inv(a.T @ a) * (e @ e) / dof
    h = np.hypot(1.0, sol[-1])
    g = np.array([-1.0, 1.0, 0.0])  # width = a_S - a_D (perpendicular: / h)
    return {
        "pts": pts,
        "keep": keep,
        "a": dict(zip(names, sol[:-1], strict=True)),
        "b": float(sol[-1]),
        "width_px": float((sol[1] - sol[0]) / h),
        "width_se_px": float(np.sqrt(g @ cov @ g) / h),
        "rms_px": float(np.sqrt(e @ e / dof)),
        "resid": {v: (keep[v][:, 0] - sol[i] - sol[-1] * keep[v][:, 1]) / h for i, v in enumerate(names)},
    }


def main(argv: list[str]) -> int:
    case = (
        Path(argv[0]).resolve()
        if argv
        else ROOT / "field_kit" / "results" / "Pressure condition 2" / "2700 RPM"
    )
    nr = int(argv[1]) if len(argv) > 1 else 1
    t0 = time.time()
    bmp, rois, frames = B.load(case)
    f = frames[nr - 1]
    cal = B.calibrate(rois, frames)
    r = fit_frame(rois, f)
    s = F.load_settings(ROOT / "field_kit" / "settings.json", bmp)
    img = F.read_frame(F.frame_files(bmp, s)[f], s)
    out = R.new_dir(case, R.name("vane_fit", 1, f"frame{nr}", "manual"))
    plt = F._pyplot()
    plt.rcParams["font.size"] = 11

    allp = np.vstack(list(r["pts"].values()))
    c0, c1 = allp[:, 0].min() - 60, allp[:, 0].max() + 60
    r0, r1 = allp[:, 1].min() - 40, allp[:, 1].max() + 40
    rows = np.linspace(r0, r1, 50)
    fig, ax = plt.subplots(figsize=(6.0, 6.4))
    ax.imshow(img, cmap="gray", extent=(-0.5, img.shape[1] - 0.5, img.shape[0] - 0.5, -0.5))
    tab = []
    for v, (lab, col) in FLANKS.items():
        p, k = r["pts"][v], r["keep"][v]
        out_pts = p[~(p[:, None, :] == k[None]).all(2).any(1)]
        ax.plot(*k.T, "o", ms=4, mfc="none", mec=col, mew=1.2, label=f"{lab} 직선부 점")
        if len(out_pts):
            ax.plot(*out_pts.T, "x", ms=5, color=col, label=f"{lab} 제외 점")
        ax.plot(r["a"][v] + r["b"] * rows, rows, "-", lw=1.0, color=col, label=f"{lab} 맞춘 직선")
        tab += [[0 if v == "Vane_D" else 1, 1, *map(float, q)] for q in k]
        tab += [[0 if v == "Vane_D" else 1, 0, *map(float, q)] for q in out_pts]
    ax.set_xlim(c0, c1)
    ax.set_ylim(r1, r0)
    ax.set_aspect("equal")
    ax.set_xlabel("영상 가로 위치 (px)")
    ax.set_ylabel("영상 세로 위치 (px)")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.12), ncol=2, frameon=False, fontsize=9)
    fig.tight_layout()
    fig.savefig(out / "vane_points_lines.png", dpi=170)
    plt.close(fig)
    F._write_table(
        out / "vane_points_lines",
        f"Frame {nr}: manual vane points (px); flank 0 = discharge (Vane_D), 1 = suction (Vane_S); "
        f"straight 1 = used in the fit. Lines col = a + b row: a_D {r['a']['Vane_D']:.3f}, "
        f"a_S {r['a']['Vane_S']:.3f}, b {r['b']:.6f}",
        ["flank", "straight", "col_px", "row_px"],
        tab,
    )

    fig, ax = plt.subplots(figsize=(6.0, 3.6))
    tab = []
    for v, (lab, col) in FLANKS.items():
        k, e = r["keep"][v], r["resid"][v]
        ax.plot(k[:, 1], e, "o-", ms=4, lw=0.8, color=col, label=lab)
        tab += [[0 if v == "Vane_D" else 1, float(q), float(d)] for q, d in zip(k[:, 1], e, strict=True)]
    ax.axhline(0, color="k", lw=0.6)
    ax.set_xlabel("영상 세로 위치 (px)")
    ax.set_ylabel("직선에서 벗어난 양 (px)")
    ax.legend(loc="center left", bbox_to_anchor=(1.01, 0.5), frameon=False)
    fig.tight_layout()
    fig.savefig(out / "vane_residual.png", dpi=170)
    plt.close(fig)
    F._write_table(
        out / "vane_residual",
        f"Frame {nr}: perpendicular distance of each straight vane point from its fitted line (px)",
        ["flank", "row_px", "resid_px"],
        tab,
    )

    n = {v: (len(r["pts"][v]), len(r["keep"][v])) for v in FLANKS}
    print(f"frame {nr} (image {F.frame_files(bmp, s)[f].name})")
    print(f"  points (marked, straight): D {n['Vane_D']}, S {n['Vane_S']}")
    print(f"  slope b {r['b']:.5f} (44-frame {np.tan(cal.tilt):.5f})")
    print(f"  width {r['width_px']:.2f} +- {r['width_se_px']:.2f} px, point RMS {r['rms_px']:.2f} px")
    print(f"  44-frame pooled width {cal.width_px:.2f} px; this frame with the pooled slope "
          f"{cal.width_frame_px[nr - 1]:.2f} px")
    R.record(
        out,
        "vane_fit",
        t0,
        {"rpm": 2700},
        frames=1,
        scale_um=B.VANE_VISIBLE_MM / r["width_px"] * 1e3,
        note=f"프레임 {nr} 베인 폭 {r['width_px']:.2f} ± {r['width_se_px']:.2f} px (44장 {cal.width_px:.2f})",
    )
    print(f"wrote {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
