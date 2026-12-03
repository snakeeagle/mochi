"""Frame-to-frame repeatability of two vane-edge definitions over several frames.

    python scripts/vane_method_repeat.py ["field_kit/results/Pressure condition 2/2700 RPM"] [frames] [methods]

methods: comma list of dark_q0.3, steepest (default both).

The vane does not move, so whatever changes between frames is the edge detection. Per frame (N
frames spread over the marked cycle), 9-row blocks about the manual flank lines:
* dark-gap onset, q = 0.3 (scripts/vane_dark_frame.py),
* steepest brightness change within +-14 px (sign by the side the bright vane lies on).
Each gets the two-parallel-line fit (one slope), once on all blocks and once with blocks beyond
3 px dropped and refitted until stable (scripts/vane_dark_trim.py). Compared: the line-fit width
(mean, SD, range over frames), the flank shape (each frame's residual about its own line, scatter
about the frame mean) and the local width curve. Writes a work folder (bench/runs.py naming):
width per frame (PNG + .dat) and the summary table (.dat).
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
from vane_dark_trim import trim_fit  # noqa: E402
from vane_edge_frame import SIGN, two_lines  # noqa: E402
from vane_fit_frame import FLANKS, fit_frame  # noqa: E402

from bench import field as F  # noqa: E402
from bench import runs as R  # noqa: E402

NB = 9
HALF = 14.0
STEP = 0.25
CUT = 3.0
GRID = np.arange(100, 1000, 10.0)
METHODS = {"dark_q0.3": "어두운 경계 q = 0.3", "steepest": "기울기 최대점 ±14 px"}


def steepest(img, man, nb=NB):
    t = np.arange(-HALF, HALF + STEP / 2, STEP)
    cols = np.arange(img.shape[1])
    out = {}
    for v in FLANKS:
        k = man["keep"][v]
        rows = np.arange(int(np.ceil(k[:, 1].min())), int(np.floor(k[:, 1].max())) + 1)
        o = []
        for i in range(0, len(rows) - nb + 1, nb):
            blk = rows[i : i + nb]
            p = np.mean(
                [np.interp(man["a"][v] + man["b"] * r + t, cols, img[r]) for r in blk], axis=0
            )
            g = SIGN[v] * np.gradient(p, t)
            j = int(np.argmax(g))
            dj = 0.0
            if 0 < j < len(g) - 1:
                d = g[j - 1] - 2 * g[j] + g[j + 1]
                dj = 0.5 * (g[j - 1] - g[j + 1]) / d if d < 0 else 0.0
            rc = float(blk.mean())
            o.append([man["a"][v] + man["b"] * rc + t[j] + dj * STEP, rc])
        out[v] = np.array(o)
    return out


def curves(pts, ft, keep=None):
    """Residual per flank and local width on GRID (dropped blocks left out)."""

    h = np.hypot(1.0, ft["b"])
    c = {}
    for v, p in pts.items():
        k = np.ones(len(p), bool) if keep is None else keep[v]
        e = (p[k, 0] - ft["a"][v] - ft["b"] * p[k, 1]) / h
        c[v] = np.interp(GRID, p[k, 1], e, left=np.nan, right=np.nan)
        c[v + "_col"] = np.interp(GRID, p[k, 1], p[k, 0], left=np.nan, right=np.nan)
    c["width"] = (c["Vane_S_col"] - c["Vane_D_col"]) / h
    return c


def scatter(a):
    a = np.array(a)
    ok = ~np.isnan(a).any(0)
    m = a[:, ok].mean(0)
    return float(np.sqrt(np.mean((a[:, ok] - m) ** 2)))


def main(argv: list[str]) -> int:
    case = (
        Path(argv[0]).resolve()
        if argv
        else ROOT / "field_kit" / "results" / "Pressure condition 2" / "2700 RPM"
    )
    n = int(argv[1]) if len(argv) > 1 else 10
    use = argv[2].split(",") if len(argv) > 2 else list(METHODS)
    methods = {m: METHODS[m] for m in use}
    t0 = time.time()
    bmp, rois, frames = B.load(case)
    pick = [frames[i] for i in np.linspace(0, len(frames) - 1, n).round().astype(int)]
    s = F.load_settings(ROOT / "field_kit" / "settings.json", bmp)
    files = F.frame_files(bmp, s)
    j = QS.index(0.3) + 1
    rec = {(m, mode): {"w": [], "c": [], "kept": []} for m in methods for mode in ("all", "trim")}
    for f in pick:
        img = F.read_frame(files[f], s).astype(float)
        man = fit_frame(rois, f)
        res, _ = run_blocks(img, man, NB)
        pts_all = {"dark_q0.3": {v: res[v][~np.isnan(res[v][:, j])][:, [j, 0]] for v in FLANKS}}
        if "steepest" in methods:
            pts_all["steepest"] = steepest(img, man)
        pts_all = {m: p for m, p in pts_all.items() if m in methods}
        for m, pts in pts_all.items():
            ft = two_lines(pts)
            r = rec[(m, "all")]
            r["w"].append(ft["width_px"])
            r["c"].append(curves(pts, ft))
            r["kept"].append(1.0)
            ft, keep, _ = trim_fit(pts, CUT)
            r = rec[(m, "trim")]
            r["w"].append(ft["width_px"])
            r["c"].append(curves(pts, ft, keep))
            r["kept"].append(np.mean(np.concatenate([keep[v] for v in FLANKS])))
        print(f"  frame {f + 1:2d}: " + ", ".join(
            f"{m}/{mode} {rec[(m, mode)]['w'][-1]:.2f}" for m in methods for mode in ("all", "trim")))

    out = R.new_dir(case, R.name("edge_repeat", n, *(m.replace("_q", "") for m in methods)))
    rows = []
    print(f"{n} frames: {', '.join(str(f + 1) for f in pick)}")
    print("method           fit      width mean   SD    range        | shape scatter D / S | "
          "local-width scatter | kept")
    for (m, mode), r in rec.items():
        w = np.array(r["w"])
        sd_d = scatter([c["Vane_D"] for c in r["c"]])
        sd_s = scatter([c["Vane_S"] for c in r["c"]])
        sd_w = scatter([c["width"] for c in r["c"]])
        kept = float(np.mean(r["kept"]) * 100)
        print(f"{m:15s}  {mode:5s}  {w.mean():8.2f}  {w.std():5.2f}  {w.min():.2f}-{w.max():.2f} | "
              f"{sd_d:.2f} / {sd_s:.2f}         | {sd_w:.2f}                | {kept:.0f} %")
        rows.append([list(METHODS).index(m), 0 if mode == "all" else 1, float(w.mean()),
                     float(w.std()), float(w.min()), float(w.max()), sd_d, sd_s, sd_w, kept])
    F._write_table(
        out / "repeatability",
        f"Frames {', '.join(str(f + 1) for f in pick)}: method 0 = dark-gap onset q 0.3, 1 = "
        f"steepest within +-{HALF:g} px; fit 0 = all {NB}-row blocks, 1 = beyond {CUT:g} px dropped. "
        "Line-fit width over frames (px), flank-shape and local-width scatter about the frame mean "
        "(px), blocks kept (%)",
        ["method", "fit", "width_mean_px", "width_sd_px", "width_min_px", "width_max_px",
         "shape_sd_D_px", "shape_sd_S_px", "local_width_sd_px", "kept_pct"],
        rows,
    )

    plt = F._pyplot()
    plt.rcParams["font.size"] = 11
    fig, ax = plt.subplots(figsize=(6.4, 3.8))
    tab = []
    x = np.array([f + 1 for f in pick])
    for i, (m, lab) in enumerate(methods.items()):
        for mode, ls in (("all", "--"), ("trim", "-")):
            w = np.array(rec[(m, mode)]["w"])
            ax.plot(x, w - w.mean(), ls, marker="o", ms=4, color=f"C{i}",
                    label=f"{lab}, " + ("전체" if mode == "all" else "3 px 밖 제외"))
            tab += [[i, 0 if mode == "all" else 1, int(a), float(b), float(b - w.mean())]
                    for a, b in zip(x, w, strict=True)]
    ax.axhline(0, color="k", lw=0.6)
    ax.set_xlabel("프레임 번호")
    ax.set_ylabel(f"폭 − {n}장 평균 (px)")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=2, frameon=False, fontsize=9)
    fig.tight_layout()
    fig.savefig(out / "width_per_frame.png", dpi=170)
    plt.close(fig)
    F._write_table(
        out / "width_per_frame",
        "Line-fit vane width per frame (px); method 0 = dark q 0.3, 1 = steepest; fit 0 = all, "
        "1 = trimmed",
        ["method", "fit", "frame", "width_px", "minus_mean_px"],
        tab,
    )
    best = {m: np.std(rec[(m, "trim")]["w"]) for m in methods}
    R.record(
        out,
        "edge_repeat",
        t0,
        {"rpm": 2700},
        frames=n,
        note="베인 폭 프레임 반복성 (3 px 밖 제외): "
        + ", ".join(f"{METHODS[m]} SD {v:.2f} px" for m, v in best.items()),
    )
    print(f"wrote {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
