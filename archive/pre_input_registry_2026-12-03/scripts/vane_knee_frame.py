"""Vane flank edges of one frame as the knees of a plateau-ramp-plateau brightness profile.

    python scripts/vane_knee_frame.py ["field_kit/results/Pressure condition 2/2700 RPM"] [frame] [rows per block]

The visible vane width (7.798 mm = 7.998 - 2 x C0.1) is the flat face between the two chamfers,
so the edge wanted is where the bright face ends and the chamfer ramp begins (inner knee), not
the steepest point of the ramp. Around the manual flank lines (scripts/vane_fit_frame.py) the
brightness across the flank is averaged along the edge over blocks of N image rows (N = 9), then
fitted with bright plateau | linear ramp | dark plateau; the two knees come from a 0.05 px grid
search, the plateau levels from linear least squares. Inner knees, outer knees and the ramp
mid-points each get the two-parallel-line fit (one slope) and a width. Writes a work folder
(bench/runs.py naming), each PNG with its Tecplot .dat.
"""

from __future__ import annotations

import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / "scripts"), str(ROOT / "src")]

import blue_contour_analysis as B  # noqa: E402
from vane_edge_frame import SIGN, two_lines  # noqa: E402
from vane_fit_frame import FLANKS, fit_frame  # noqa: E402

from bench import field as F  # noqa: E402
from bench import runs as R  # noqa: E402

HALF = 14.0  # px either side of the manual line
STEP = 0.25  # px, profile sampling
GRID = 0.05  # px, knee search


def model(u, u_in, u_out):
    """Basis of the profile: columns (dark weight, bright weight); u > 0 into the vane."""

    w = np.clip((u - u_out) / (u_in - u_out), 0.0, 1.0)
    return np.c_[1.0 - w, w]


def knees(u: np.ndarray, p: np.ndarray) -> tuple[float, float, float, float, float]:
    """Best (u_in, u_out, I_bright, I_dark, rms) of the plateau-ramp-plateau profile."""

    best = (np.inf, 0, 0, 0, 0)
    grid = np.arange(u.min() + 1.0, u.max() - 1.0 + GRID / 2, GRID)
    # coarse 0.5 px pass, then the 0.05 px grid around the best pair
    for res, lo_hi in ((0.5, None), (GRID, 1.0)):
        if lo_hi is None:
            g_in = g_out = np.arange(grid[0], grid[-1], res)
        else:
            g_in = np.arange(best[1] - lo_hi, best[1] + lo_hi + res / 2, res)
            g_out = np.arange(best[2] - lo_hi, best[2] + lo_hi + res / 2, res)
        for ui in g_in:
            for uo in g_out[g_out < ui - 0.2]:
                a = model(u, ui, uo)
                c, *_ = np.linalg.lstsq(a, p, rcond=None)
                e = float(np.sum((p - a @ c) ** 2))
                if e < best[0]:
                    best = (e, ui, uo, c[1], c[0])
    e, ui, uo, ib, idk = best
    return ui, uo, ib, idk, float(np.sqrt(e / len(u)))


def main(argv: list[str]) -> int:
    case = (
        Path(argv[0]).resolve()
        if argv
        else ROOT / "field_kit" / "results" / "Pressure condition 2" / "2700 RPM"
    )
    nr = int(argv[1]) if len(argv) > 1 else 1
    nb = int(argv[2]) if len(argv) > 2 else 9
    t0 = time.time()
    bmp, rois, frames = B.load(case)
    f = frames[nr - 1]
    man = fit_frame(rois, f)
    s = F.load_settings(ROOT / "field_kit" / "settings.json", bmp)
    img = F.read_frame(F.frame_files(bmp, s)[f], s).astype(float)
    t = np.arange(-HALF, HALF + STEP / 2, STEP)
    cols = np.arange(img.shape[1])
    res, prof = {}, {}
    for v in FLANKS:
        k = man["keep"][v]
        rows = np.arange(int(np.ceil(k[:, 1].min())), int(np.floor(k[:, 1].max())) + 1)
        out = []
        for i in range(0, len(rows) - nb + 1, nb):
            blk = rows[i : i + nb]
            # sample along the manual line direction so the block average follows the edge
            p = np.mean(
                [np.interp(man["a"][v] + man["b"] * r + t, cols, img[r]) for r in blk], axis=0
            )
            u = SIGN[v] * t  # into the vane
            ui, uo, ib, idk, rms = knees(u, p)
            rc = float(blk.mean())
            line = man["a"][v] + man["b"] * rc
            out.append([rc, line + SIGN[v] * ui, line + SIGN[v] * uo, SIGN[v] * ui, SIGN[v] * uo,
                        ib, idk, rms])
            prof[(v, i // nb)] = (t, p, ui, uo, ib, idk)
        res[v] = np.array(out)

    fits = {}
    for name, j in (("inner", 1), ("outer", 2)):
        fits[name] = two_lines({v: res[v][:, [j, 0]] for v in FLANKS})
    fits["mid"] = two_lines(
        {v: np.c_[0.5 * (res[v][:, 1] + res[v][:, 2]), res[v][:, 0]] for v in FLANKS}
    )

    out = R.new_dir(case, R.name("vane_knee", 1, f"frame{nr}", f"avg{nb}"))
    plt = F._pyplot()
    plt.rcParams["font.size"] = 11

    # one middle block per flank: averaged profile and the fitted model
    for v, (lab, col) in FLANKS.items():
        mid = len(res[v]) // 2
        tt, p, ui, uo, ib, idk = prof[(v, mid)]
        u = SIGN[v] * tt
        fig, ax = plt.subplots(figsize=(5.6, 3.6))
        ax.plot(tt, p, "o", ms=2.5, color=col, label=f"{nb}줄 평균 밝기")
        ax.plot(tt, model(u, ui, uo) @ [idk, ib], "k-", lw=1.0, label="평면-램프-틈 모델")
        ax.axvline(SIGN[v] * ui, color="k", ls="--", lw=0.7)
        ax.axvline(SIGN[v] * uo, color="0.5", ls=":", lw=0.9)
        ax.set_xlabel("수동 직선에서 가로 거리 (px)")
        ax.set_ylabel("밝기 (0–255)")
        ax.set_title(f"{lab}, 세로 {res[v][mid, 0]:.0f} px", fontsize=11)
        ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=2, frameon=False, fontsize=9)
        fig.tight_layout()
        fig.savefig(out / f"profile_{v}.png", dpi=170)
        plt.close(fig)
        F._write_table(
            out / f"profile_{v}",
            f"Frame {nr}, {v}, rows around {res[v][mid, 0]:.0f}: {nb}-row mean brightness across the "
            f"flank vs column offset from the manual line (px), and the model; inner knee "
            f"{SIGN[v] * ui:+.2f}, outer knee {SIGN[v] * uo:+.2f} px",
            ["offset_px", "brightness", "model"],
            [[float(a), float(b), float(c)] for a, b, c in zip(tt, p, model(u, ui, uo) @ [idk, ib], strict=True)],
        )

    # knees along the flank, relative to the manual line
    fig, ax = plt.subplots(figsize=(6.4, 3.8))
    tab = []
    for v, (lab, col) in FLANKS.items():
        r = res[v]
        line = man["a"][v] + man["b"] * r[:, 0]
        ax.plot(r[:, 0], r[:, 1] - line, "-", color=col, lw=1.2, label=f"{lab} 안쪽 꺾임")
        ax.plot(r[:, 0], r[:, 2] - line, ":", color=col, lw=1.0, label=f"{lab} 바깥쪽 꺾임")
        tab += [[0 if v == "Vane_D" else 1, *map(float, q)] for q in r]
    ax.axhline(0, color="k", lw=0.6)
    ax.set_xlabel("영상 세로 위치 (px)")
    ax.set_ylabel("수동 직선에서 가로 거리 (px)")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=2, frameon=False, fontsize=9)
    fig.tight_layout()
    fig.savefig(out / "knees_vs_row.png", dpi=170)
    plt.close(fig)
    F._write_table(
        out / "knees_vs_row",
        f"Frame {nr}: knees of the plateau-ramp-plateau fit per {nb}-row block; flank 0 = discharge, "
        "1 = suction; columns in px (image), offsets relative to the manual line, + = into the vane "
        "for D, - for S as signed image columns",
        ["flank", "row_px", "col_inner_px", "col_outer_px", "off_inner_px", "off_outer_px",
         "I_bright", "I_dark", "fit_rms"],
        tab,
    )

    print(f"frame {nr}, {nb}-row blocks: D {len(res['Vane_D'])}, S {len(res['Vane_S'])}")
    for v in FLANKS:
        r = res[v]
        print(f"  {v}: ramp width median {np.median(np.abs(r[:, 3] - r[:, 4])):.2f} px, "
              f"inner knee offset median {np.median(r[:, 3]):+.2f}, outer {np.median(r[:, 4]):+.2f} px "
              f"(image columns), bright {np.median(r[:, 5]):.0f}, dark {np.median(r[:, 6]):.0f}")
    print(f"  manual points: width {man['width_px']:.2f} px")
    for name, ft in fits.items():
        print(f"  {name:5s}: width {ft['width_px']:.2f} px, slope {ft['b']:.5f}, block RMS "
              + ", ".join(f"{v} {np.sqrt(np.mean(ft['resid'][v] ** 2)):.2f}" for v in FLANKS))
    R.record(
        out,
        "vane_knee",
        t0,
        {"rpm": 2700},
        frames=1,
        scale_um=B.VANE_VISIBLE_MM / fits["inner"]["width_px"] * 1e3,
        note=f"프레임 {nr}, {nb}줄 평균 평면-램프-틈 맞춤; 안쪽 꺾임 폭 {fits['inner']['width_px']:.2f}, "
        f"바깥 {fits['outer']['width_px']:.2f}, 중간 {fits['mid']['width_px']:.2f} px "
        f"(수동 {man['width_px']:.2f})",
    )
    print(f"wrote {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
