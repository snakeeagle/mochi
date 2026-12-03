"""Vane flank edges of one frame as the onset of the dark gap.

    python scripts/vane_dark_frame.py ["field_kit/results/Pressure condition 2/2700 RPM"] [frame] [rows per block]

On the suction flank the bright face ends in steps that follow the lighting, while the boundary
where the dark gap begins is nearly straight (scripts/vane_zoom_frame.py). So the edge here is
found from the gap side: the brightness across the flank (+-HALF px about the manual line,
averaged along the edge over blocks of N rows) is scanned from its darkest point on the gap side
toward the vane, and the edge is the first sub-pixel crossing of I_dark + q (I_bright - I_dark),
q = 0.1, 0.2, 0.3. I_dark = 20th percentile of the gap side within GAP px of the line, I_bright =
median of the vane side BRIGHT px and deeper. Each q gets the two-parallel-line fit (one slope);
the width is also converted with the groove-stroke scale, which does not depend on how edges are
defined. Writes a work folder (bench/runs.py naming), each PNG with its Tecplot .dat.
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

HALF = 16.0  # px either side of the manual line
STEP = 0.25  # px, profile sampling
GAP = (1.0, 8.0)  # px from the line on the gap side: dark level
BRIGHT = 9.0  # px from the line on the vane side and deeper: bright level
QS = (0.1, 0.2, 0.3)


def onset(u: np.ndarray, p: np.ndarray, qs=QS) -> list[float]:
    """u > 0 into the vane. First crossing of each level, scanning from the gap side darkest point."""

    gap = (u <= -GAP[0]) & (u >= -GAP[1])
    dark = np.percentile(p[gap], 20)
    bright = np.median(p[u >= BRIGHT])
    o = np.argsort(u)
    u, p = u[o], p[o]
    i0 = int(np.argmin(np.where((u <= 0) & (u >= -GAP[1]), p, np.inf)))
    out = []
    for q in qs:
        lev = dark + q * (bright - dark)
        j = i0 + int(np.argmax(p[i0:] > lev)) if (p[i0:] > lev).any() else None
        if j is None or j == i0:
            out.append(np.nan)
            continue
        out.append(float(u[j - 1] + (lev - p[j - 1]) / (p[j] - p[j - 1]) * (u[j] - u[j - 1])))
    return out + [float(dark), float(bright)]


def run_blocks(img, man, nb):
    t = np.arange(-HALF, HALF + STEP / 2, STEP)
    cols = np.arange(img.shape[1])
    res, prof = {}, {}
    for v in FLANKS:
        k = man["keep"][v]
        rows = np.arange(int(np.ceil(k[:, 1].min())), int(np.floor(k[:, 1].max())) + 1)
        out = []
        for i in range(0, len(rows) - nb + 1, nb):
            blk = rows[i : i + nb]
            p = np.mean(
                [np.interp(man["a"][v] + man["b"] * r + t, cols, img[r]) for r in blk], axis=0
            )
            r = onset(SIGN[v] * t, p)
            rc = float(blk.mean())
            line = man["a"][v] + man["b"] * rc
            out.append([rc] + [line + SIGN[v] * x for x in r[: len(QS)]] + r[len(QS) :])
            prof[(v, i // nb)] = (t, p, r)
        res[v] = np.array(out)
    return res, prof


def stats(res, j):
    pts = {v: res[v][~np.isnan(res[v][:, j])][:, [j, 0]] for v in FLANKS}
    ft = two_lines(pts)
    out = {"width_px": ft["width_px"], "b": ft["b"], "fit": ft, "pts": pts}
    for v in FLANKS:
        y, r = pts[v][:, 1], ft["resid"][v]
        bow = np.polyval(np.polyfit(y, r, 2), y)
        out[v] = (np.sqrt(np.mean(r**2)), np.sqrt(np.mean((r - bow) ** 2)), np.ptp(bow), int(len(y)))
    return out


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
    cal = B.calibrate(rois, frames)
    s_stroke = B.stroke_check(rois, frames, cal)["scale_stroke_um"]
    s = F.load_settings(ROOT / "field_kit" / "settings.json", bmp)
    img = F.read_frame(F.frame_files(bmp, s)[f], s).astype(float)

    print(f"frame {nr}; manual width {man['width_px']:.2f} px; stroke scale {s_stroke:.3f} um/px")
    print("  rows/block  q    width px  (mm @stroke)  slope     | line RMS / after bow / bow p-p (px)")
    summ = {}
    for n in sorted({1, nb, 25}):
        res, prof = run_blocks(img, man, n)
        for j, q in enumerate(QS, start=1):
            st = stats(res, j)
            summ[(n, q)] = st
            print(f"  {n:4d}      {q:.1f}  {st['width_px']:8.2f}  ({st['width_px'] * s_stroke / 1e3:.3f})"
                  f"    {st['b']:.5f} | "
                  + "  ".join(f"{v[5:]} {st[v][0]:.2f}/{st[v][1]:.2f}/{st[v][2]:.2f}" for v in FLANKS))
        if n == nb:
            keep_res, keep_prof = res, prof

    out = R.new_dir(case, R.name("vane_dark", 1, f"frame{nr}", f"avg{nb}"))
    plt = F._pyplot()
    plt.rcParams["font.size"] = 11
    j = QS.index(0.2) + 1

    # edge (q = 0.2) relative to the manual line along the flank
    fig, ax = plt.subplots(figsize=(6.4, 3.8))
    tab = []
    for v, (lab, col) in FLANKS.items():
        r = keep_res[v]
        line = man["a"][v] + man["b"] * r[:, 0]
        ax.plot(r[:, 0], r[:, j] - line, "-", color=col, lw=1.0, label=lab)
        tab += [[0 if v == "Vane_D" else 1, float(q[0])] + [float(x - lq) for x in q[1 : 1 + len(QS)]]
                + [float(q[-2]), float(q[-1])] for q, lq in zip(r, line, strict=True)]
    ax.axhline(0, color="k", lw=0.6)
    ax.set_xlabel("영상 세로 위치 (px)")
    ax.set_ylabel("수동 직선에서 가로 거리 (px)")
    ax.legend(loc="center left", bbox_to_anchor=(1.01, 0.5), frameon=False)
    fig.tight_layout()
    fig.savefig(out / "dark_edge_vs_manual_line.png", dpi=170)
    plt.close(fig)
    F._write_table(
        out / "dark_edge_vs_manual_line",
        f"Frame {nr}, {nb}-row blocks: dark-gap onset (first crossing of I_dark + q (I_bright - "
        "I_dark) from the gap side) as image-column offset from the manual line (px); flank 0 = "
        "discharge, 1 = suction",
        ["flank", "row_px"] + [f"off_q{q:.1f}_px" for q in QS] + ["I_dark", "I_bright"],
        tab,
    )

    # residual of the q = 0.2 edge from its own two-line fit
    st = summ[(nb, 0.2)]
    fig, ax = plt.subplots(figsize=(6.4, 3.6))
    tab = []
    for v, (lab, col) in FLANKS.items():
        y, e = st["pts"][v][:, 1], st["fit"]["resid"][v]
        ax.plot(y, e, "-", color=col, lw=1.0, label=lab)
        tab += [[0 if v == "Vane_D" else 1, float(a), float(b)] for a, b in zip(y, e, strict=True)]
    ax.axhline(0, color="k", lw=0.6)
    ax.set_xlabel("영상 세로 위치 (px)")
    ax.set_ylabel("어두운 경계 직선에서 벗어난 양 (px)")
    ax.legend(loc="center left", bbox_to_anchor=(1.01, 0.5), frameon=False)
    fig.tight_layout()
    fig.savefig(out / "dark_edge_residual.png", dpi=170)
    plt.close(fig)
    F._write_table(
        out / "dark_edge_residual",
        f"Frame {nr}, {nb}-row blocks, q = 0.2: dark-gap onset minus its parallel-line fit (px)",
        ["flank", "row_px", "resid_px"],
        tab,
    )

    # one middle block per flank with the three levels
    for v, (lab, col) in FLANKS.items():
        mid = len(keep_res[v]) // 2
        tt, p, r = keep_prof[(v, mid)]
        fig, ax = plt.subplots(figsize=(5.6, 3.6))
        ax.plot(tt, p, "o", ms=2.5, color=col, label=f"{nb}줄 평균 밝기")
        for q, x, ls in zip(QS, r[: len(QS)], (":", "--", "-."), strict=True):
            ax.axvline(SIGN[v] * x, color="k", ls=ls, lw=0.8, label=f"q = {q:.1f}")
        ax.set_xlabel("수동 직선에서 가로 거리 (px)")
        ax.set_ylabel("밝기 (0–255)")
        ax.set_title(f"{lab}, 세로 {keep_res[v][mid, 0]:.0f} px", fontsize=11)
        ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=4, frameon=False, fontsize=9)
        fig.tight_layout()
        fig.savefig(out / f"profile_{v}.png", dpi=170)
        plt.close(fig)
        F._write_table(
            out / f"profile_{v}",
            f"Frame {nr}, {v}, rows around {keep_res[v][mid, 0]:.0f}: {nb}-row mean brightness vs "
            "offset from the manual line (px); onsets " + ", ".join(
                f"q{q:.1f} {SIGN[v] * x:+.2f}" for q, x in zip(QS, r[: len(QS)], strict=True)),
            ["offset_px", "brightness"],
            [[float(a), float(b)] for a, b in zip(tt, p, strict=True)],
        )

    R.record(
        out,
        "vane_dark",
        t0,
        {"rpm": 2700},
        frames=1,
        scale_um=B.VANE_VISIBLE_MM / st["width_px"] * 1e3,
        note=f"프레임 {nr}, 어두운 경계 q=0.2, {nb}줄 평균: 폭 {st['width_px']:.2f} px "
        f"(행정 배율로 {st['width_px'] * s_stroke / 1e3:.3f} mm), 수동 {man['width_px']:.2f}",
    )
    print(f"wrote {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
