"""Third fixed dimension for the scale check: the bush arc radius (7.972 mm, a body).

    python scripts/scale_third_bush.py ["field_kit/results/Pressure condition 2/2700 RPM"]

scripts/scale_vane_groove.py solves the scale s and the edge offset d from two dimensions (vane
width, groove diameter) measured at the same image rows; two equations, two unknowns, so they
always fit. The bush arc radius is the over-determining third: with the same edge definition
(dark-gap onset q = 0.3, scanning from the dark curved gap into the bush) a body radius looks d
smaller, so s R_px + d should give back 7.972 mm. Per frame: bush-arc edge points on radial
profiles about the manual arc circle (blocks of 9 px of arc), a free circle fitted with points
beyond 3 px dropped and refitted; s and d of the same frame from the vane width at the groove's
rows + the groove diameter (frames where the groove's horizontal extremes are seen). Also the
three-dimension least-squares s, d. Writes a work folder (bench/runs.py naming) with a .dat per
frame and a PNG of the implied true radius.
"""

from __future__ import annotations

import sys
import time
from pathlib import Path

import numpy as np
from scipy.ndimage import map_coordinates

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / "scripts"), str(ROOT / "src")]

import blue_contour_analysis as B  # noqa: E402
from make_blue_contour_decks import calibrate_dark  # noqa: E402
from scale_vane_groove import D_MM, HALF, NB, Q, STEP, W_MM, groove_edges, vertex  # noqa: E402
from vane_dark_frame import onset  # noqa: E402
from vane_method_repeat import GRID  # noqa: E402

from bench import field as F  # noqa: E402
from bench import manual as M  # noqa: E402
from bench import runs as R  # noqa: E402

RB_MM = 7.972
CUT = 3.0
BUSH = {"BS": ("B_S_arc", "흡입 부시"), "BD": ("B_D_arc", "토출 부시")}


def bush_edges(img, pts):
    """Edge points (col, row) of a bush arc: dark-gap onset scanning inward (into the bush)."""

    c, r0 = M._circle(pts)
    t = np.arange(-HALF, HALF + STEP / 2, STEP)
    phi = np.arctan2(pts[:, 1] - c[1], pts[:, 0] - c[0])
    if np.ptp(phi) > np.pi:
        phi = np.mod(phi, 2 * np.pi)
    grid = np.arange(phi.min(), phi.max(), 1.0 / r0)
    out = []
    for i in range(0, len(grid) - NB + 1, NB):
        a = grid[i : i + NB]
        rr = r0 + t[:, None]
        cols = c[0] + rr * np.cos(a)
        rows = c[1] + rr * np.sin(a)
        prof = map_coordinates(img, [rows.ravel(), cols.ravel()], order=1).reshape(rows.shape)
        e = onset(-t, prof.mean(1), qs=(Q,))[0]  # u = -t: into the bush (toward the centre)
        if np.isnan(e):
            continue
        am = float(a.mean())
        out.append(c + (r0 - e) * np.array([np.cos(am), np.sin(am)]))
    return np.array(out)


def circle_trim(p):
    keep = np.ones(len(p), bool)
    for _ in range(20):
        c, r = M._circle(p[keep])
        e = np.hypot(*(p - c).T) - r
        new = np.abs(e) <= CUT
        if (new == keep).all():
            break
        keep = new
    return c, r, float(np.sqrt(np.mean(e[keep] ** 2))), float(keep.mean())


def main(argv: list[str]) -> int:
    case = (
        Path(argv[0]).resolve()
        if argv
        else ROOT / "field_kit" / "results" / "Pressure condition 2" / "2700 RPM"
    )
    t0 = time.time()
    bmp, rois, frames = B.load(case)
    cal, local, _ = calibrate_dark(bmp, rois, frames)
    s = F.load_settings(ROOT / "field_kit" / "settings.json", bmp)
    files = F.frame_files(bmp, s)
    ct, st = np.cos(cal.tilt), np.sin(cal.tilt)

    def lev(p):
        return np.c_[ct * p[:, 0] - st * p[:, 1], st * p[:, 0] + ct * p[:, 1]]

    rows = []
    for k, f in enumerate(frames):
        img = F.read_frame(files[f], s).astype(float)
        e, c, _ = groove_edges(img, rois["R_curve"][f])
        q = lev(e)
        cq = lev(c[None])[0]
        left, right = q[q[:, 0] < cq[0]], q[q[:, 0] >= cq[0]]
        vl = vertex(left[:, 0], left[:, 1], -1) if len(left) > 6 else (np.nan,) * 3 + (False,)
        vr = vertex(right[:, 0], right[:, 1], 1) if len(right) > 6 else (np.nan,) * 3 + (False,)
        ok = vl[3] and vr[3]
        yv = 0.5 * (vl[1] + vr[1])
        wv = float(np.interp(yv, GRID, np.nanmean(np.array([c_["width"] for c_ in local]), 0)))
        row = [f + 1, int(ok), vr[0] - vl[0], wv]
        for key, (roi, _) in BUSH.items():
            be = bush_edges(img, rois[roi][f])
            _, r, rms, kept = circle_trim(be) if len(be) > 8 else (None, np.nan, np.nan, 0.0)
            row += [r, rms, kept]
        rows.append(row)
    a = np.array(rows, float)
    good = a[:, 1] == 1
    Dp, Wp = a[good, 2], a[good, 3]
    s_f = (W_MM + D_MM) / (Wp + Dp)  # mm/px
    d_f = (W_MM - s_f * Wp) / 2
    res = {}
    for j, key in ((4, "BS"), (7, "BD")):
        Rp = a[good, j]
        true = s_f * Rp + d_f
        res[key] = (Rp, true, a[good, j + 1], a[good, j + 2])
    # three dimensions together: least squares in (s, d)
    A = np.r_[np.c_[Wp, np.full_like(Wp, 2.0)], np.c_[Dp, np.full_like(Dp, -2.0)]]
    y = np.r_[np.full_like(Wp, W_MM), np.full_like(Dp, D_MM)]
    for key in BUSH:
        A = np.r_[A, np.c_[res[key][0], np.ones_like(res[key][0])]]
        y = np.r_[y, np.full_like(res[key][0], RB_MM)]
    (s3, d3), *_ = np.linalg.lstsq(A, y, rcond=None)

    out = R.new_dir(case, R.name("scale_check3", int(good.sum()), "vane_groove_bush", f"dark{Q:g}"))
    F._write_table(
        out / "bush_radius_per_frame",
        "Per frame: used 1 = groove extremes seen; groove width and vane width at the groove's "
        "rows (px); suction / discharge bush arc radius from the dark-gap onset (q = 0.3, free "
        "circle, beyond 3 px dropped), its RMS (px) and kept fraction",
        ["frame", "used", "groove_width_px", "vane_width_px", "R_BS_px", "rms_BS_px", "kept_BS",
         "R_BD_px", "rms_BD_px", "kept_BD"],
        a.tolist(),
    )
    plt = F._pyplot()
    plt.rcParams["font.size"] = 11
    fig, ax = plt.subplots(figsize=(6.4, 3.6))
    fr = a[good, 0]
    tab = []
    for (key, (_, lab)), col in zip(BUSH.items(), ("#1f6fb4", "#c0392b"), strict=True):
        ax.plot(fr, res[key][1], "o-", ms=3, lw=0.8, color=col, label=lab)
        tab += [[0 if key == "BS" else 1, int(f_), float(v)] for f_, v in zip(fr, res[key][1], strict=True)]
    ax.axhline(RB_MM, color="k", ls="--", lw=0.8, label="도면 7.972")
    ax.set_xlabel("프레임 번호")
    ax.set_ylabel("s R + d (mm)")
    ax.legend(loc="center left", bbox_to_anchor=(1.01, 0.5), frameon=False, fontsize=9)
    fig.tight_layout()
    fig.savefig(out / "bush_true_radius.png", dpi=170)
    plt.close(fig)
    F._write_table(
        out / "bush_true_radius",
        "Bush arc radius implied by the scale and edge offset of the same frame (vane + groove): "
        "s R_px + d (mm); bush 0 = suction, 1 = discharge",
        ["bush", "frame", "R_true_mm"],
        tab,
    )

    print(f"frames used {good.sum()}: s {s_f.mean() * 1e3:.3f} +- {s_f.std() * 1e3:.3f} um/px, "
          f"d {d_f.mean() * 1e3:.1f} +- {d_f.std() * 1e3:.1f} um")
    for key, (_, lab) in BUSH.items():
        Rp, true, rms, kept = res[key]
        pred_px = (RB_MM - d_f) / s_f
        print(f"  {key}: R_px {Rp.mean():.2f} +- {Rp.std():.2f} (fit RMS {np.nanmean(rms):.2f} px, "
              f"kept {np.nanmean(kept) * 100:.0f} %); predicted {pred_px.mean():.2f} px; "
              f"s R + d = {true.mean():.4f} +- {true.std():.4f} mm (drawing 7.972, "
              f"diff {(true.mean() - RB_MM) * 1e3:+.0f} um)")
    print(f"  3-dimension least squares: s {s3 * 1e3:.3f} um/px, d {d3 * 1e3:.1f} um")
    for name, Xp, true_mm, sign in (("vane", Wp, W_MM, -2), ("groove", Dp, D_MM, 2),
                                     ("BS", res["BS"][0], RB_MM, -1), ("BD", res["BD"][0], RB_MM, -1)):
        pred = s3 * Xp - sign * d3 if name in ("vane", "groove") else s3 * Xp + d3
        print(f"    {name:6s}: back-calculated {pred.mean():.4f} mm vs {true_mm:.4f} "
              f"({(pred.mean() - true_mm) * 1e3:+.0f} um)")
    R.record(
        out,
        "scale_check3",
        t0,
        {"rpm": 2700},
        frames=int(good.sum()),
        scale_um=float(s_f.mean() * 1e3),
        note="세 번째 고정 치수 부시 곡면 R 7.972: s R + d = "
        + ", ".join(f"{BUSH[k][1]} {res[k][1].mean():.3f}" for k in BUSH)
        + f" mm; 3치수 최소제곱 s {s3 * 1e3:.3f} um/px, d {d3 * 1e3:.0f} um",
    )
    print(f"wrote {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
