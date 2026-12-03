"""Vane flank edges of one frame found in the image near the manual flank lines.

    python scripts/vane_edge_frame.py ["field_kit/results/Pressure condition 2/2700 RPM"] [frame, 1-based] [half window px]

The two parallel lines fitted to the manual points (scripts/vane_fit_frame.py) give the search
band: on every image row of the straight part, the brightness profile across the flank within
+-W px of the line (W = 3 by default) and the position of its steepest brightness change, the
sign fixed by which side the vane (bright) lies on, refined to sub-pixel by a parabola through
the peak and its two neighbours. Rows whose peak sits on the band edge are flagged (the true edge
may lie outside). The edge points get the same two-line fit (one slope) as the manual points.
Writes a work folder (bench/runs.py naming), each PNG with its Tecplot .dat.
"""

from __future__ import annotations

import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / "scripts"), str(ROOT / "src")]

import blue_contour_analysis as B  # noqa: E402
from vane_fit_frame import FLANKS, fit_frame  # noqa: E402

from bench import field as F  # noqa: E402
from bench import runs as R  # noqa: E402

SIGN = {"Vane_D": 1.0, "Vane_S": -1.0}  # brightness rises into the vane: D left flank, S right


def edges(img: np.ndarray, line: tuple[float, float], rows: np.ndarray, sign: float, w: int):
    """Per row: sub-pixel column of the steepest brightness change within +-w px of the line."""

    a, b = line
    im = img.astype(float)
    out = []
    for r in rows:
        c0 = a + b * r
        cols = np.arange(int(np.floor(c0)) - w - 1, int(np.ceil(c0)) + w + 2)
        prof = im[r, cols]
        g = sign * np.gradient(prof)  # gradient at the integer columns
        inside = np.abs(cols - c0) <= w
        k = np.flatnonzero(inside)[np.argmax(g[inside])]
        on_edge = not (inside[k - 1] and inside[k + 1])
        d = g[k - 1] - 2 * g[k] + g[k + 1]
        dk = 0.5 * (g[k - 1] - g[k + 1]) / d if d < 0 else 0.0
        out.append((r, cols[k] + dk, g[k], on_edge))
    return np.array(out)


def two_lines(pts: dict) -> dict:
    names = list(pts)
    a = np.vstack(
        [np.c_[np.eye(len(names))[np.full(len(pts[v]), i)], pts[v][:, 1]] for i, v in enumerate(names)]
    )
    y = np.concatenate([pts[v][:, 0] for v in names])
    sol, *_ = np.linalg.lstsq(a, y, rcond=None)
    e = y - a @ sol
    h = np.hypot(1.0, sol[-1])
    return {
        "a": dict(zip(names, sol[:-1], strict=True)),
        "b": float(sol[-1]),
        "width_px": float((sol[1] - sol[0]) / h),
        "rms_px": float(np.sqrt(np.mean(e**2))),
        "resid": {
            v: (pts[v][:, 0] - sol[i] - sol[-1] * pts[v][:, 1]) / h for i, v in enumerate(names)
        },
    }


def main(argv: list[str]) -> int:
    case = (
        Path(argv[0]).resolve()
        if argv
        else ROOT / "field_kit" / "results" / "Pressure condition 2" / "2700 RPM"
    )
    nr = int(argv[1]) if len(argv) > 1 else 1
    w = int(argv[2]) if len(argv) > 2 else 3
    t0 = time.time()
    bmp, rois, frames = B.load(case)
    f = frames[nr - 1]
    man = fit_frame(rois, f)
    s = F.load_settings(ROOT / "field_kit" / "settings.json", bmp)
    img = F.read_frame(F.frame_files(bmp, s)[f], s)
    ed = {}
    for v in FLANKS:
        k = man["keep"][v]
        rows = np.arange(int(np.ceil(k[:, 1].min())), int(np.floor(k[:, 1].max())) + 1)
        ed[v] = edges(img, (man["a"][v], man["b"]), rows, SIGN[v], w)
    good = {v: e[e[:, 3] == 0] for v, e in ed.items()}
    fit_all = two_lines({v: e[:, [1, 0]] for v, e in ed.items()})
    fit_in = two_lines({v: e[:, [1, 0]] for v, e in good.items()})

    out = R.new_dir(case, R.name("vane_edge", 1, f"frame{nr}", f"win{w}"))
    plt = F._pyplot()
    plt.rcParams["font.size"] = 11

    # detected edge relative to the manual line, with the manual points
    fig, ax = plt.subplots(figsize=(6.4, 3.8))
    tab = []
    for v, (lab, col) in FLANKS.items():
        e = ed[v]
        d = e[:, 1] - (man["a"][v] + man["b"] * e[:, 0])
        ax.plot(e[:, 0], d, "-", lw=0.6, color=col, label=f"{lab} 밝기 가장자리")
        m = e[:, 3] == 1
        ax.plot(e[m, 0], d[m], "x", ms=3, color=col)
        k = man["keep"][v]
        ax.plot(k[:, 1], k[:, 0] - (man["a"][v] + man["b"] * k[:, 1]), "o", ms=5, mfc="white",
                mec=col, mew=1.2, label=f"{lab} 수동 점")
        tab += [[0 if v == "Vane_D" else 1, float(r), float(dd), float(g), int(on)]
                for (r, _, g, on), dd in zip(e, d, strict=True)]
    for y in (-w, w):
        ax.axhline(y, color="0.5", lw=0.6, ls="--")
    ax.set_xlabel("영상 세로 위치 (px)")
    ax.set_ylabel("수동 직선에서 가로 거리 (px)")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=2, frameon=False, fontsize=9)
    fig.tight_layout()
    fig.savefig(out / "edge_vs_manual_line.png", dpi=170)
    plt.close(fig)
    F._write_table(
        out / "edge_vs_manual_line",
        f"Frame {nr}: steepest-brightness edge per row within +-{w} px of the manual flank line, "
        "column offset from that line (px); flank 0 = discharge, 1 = suction; on_band_edge 1 = "
        "peak on the band limit",
        ["flank", "row_px", "offset_px", "grad", "on_band_edge"],
        tab,
    )

    # residual of the detected edges from their own two-line fit (band-edge rows excluded)
    fig, ax = plt.subplots(figsize=(6.4, 3.6))
    tab = []
    for v, (lab, col) in FLANKS.items():
        e = good[v]
        ax.plot(e[:, 0], fit_in["resid"][v], "-", lw=0.6, color=col, label=lab)
        tab += [[0 if v == "Vane_D" else 1, float(r), float(d)]
                for r, d in zip(e[:, 0], fit_in["resid"][v], strict=True)]
    ax.axhline(0, color="k", lw=0.6)
    ax.set_xlabel("영상 세로 위치 (px)")
    ax.set_ylabel("가장자리 직선에서 벗어난 양 (px)")
    ax.legend(loc="center left", bbox_to_anchor=(1.01, 0.5), frameon=False)
    fig.tight_layout()
    fig.savefig(out / "edge_residual.png", dpi=170)
    plt.close(fig)
    F._write_table(
        out / "edge_residual",
        f"Frame {nr}: detected edge minus its own parallel-line fit (px), band-edge rows excluded",
        ["flank", "row_px", "resid_px"],
        tab,
    )

    print(f"frame {nr}, half window {w} px")
    for v in FLANKS:
        e = ed[v]
        print(f"  {v}: rows {len(e)}, on band edge {int(e[:, 3].sum())}, "
              f"median offset from manual line {np.median(e[:, 1] - man['a'][v] - man['b'] * e[:, 0]):+.2f} px")
    print(f"  manual: width {man['width_px']:.2f} px, slope {man['b']:.5f}, RMS {man['rms_px']:.2f}")
    print(f"  edges all rows: width {fit_all['width_px']:.2f}, slope {fit_all['b']:.5f}, RMS {fit_all['rms_px']:.2f}")
    print(f"  edges in band: width {fit_in['width_px']:.2f}, slope {fit_in['b']:.5f}, RMS {fit_in['rms_px']:.2f}")
    # width along the rows: 100-row blocks, per-flank medians of the residual-free positions
    for lo in range(0, 1100, 100):
        cs = []
        for v in FLANKS:
            e = good[v]
            m = (e[:, 0] >= lo) & (e[:, 0] < lo + 100)
            cs.append(np.median(e[m, 1] - fit_in["b"] * e[m, 0]) if m.sum() > 10 else np.nan)
        if not np.isnan(cs).any():
            print(f"  rows {lo:4d}-{lo + 99:4d}: width {(cs[1] - cs[0]) / np.hypot(1, fit_in['b']):.2f} px")
    R.record(
        out,
        "vane_edge",
        t0,
        {"rpm": 2700},
        frames=1,
        scale_um=B.VANE_VISIBLE_MM / fit_in["width_px"] * 1e3,
        note=f"프레임 {nr}, 수동 직선 ±{w} px 안 밝기 기울기 최대; 폭 {fit_in['width_px']:.2f} px "
        f"(수동 {man['width_px']:.2f})",
    )
    print(f"wrote {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
