"""Scale check from two fixed dimensions whose edge bias cancels: vane width + groove diameter.

    python scripts/scale_vane_groove.py ["field_kit/results/Pressure condition 2/2700 RPM"]

Both edges are taken the same way, from the dark gap toward the part face (dark-gap onset,
q = 0.3, scripts/vane_dark_frame.py). If that edge lies a distance d inside the material from
the true corner, the vane (a body) looks 2 d narrower and the groove (a hole in the roller) 2 d
wider, so

    s = (W + D) / (W_px + D_px),   d = (W - s W_px) / 2

with W = 7.998 mm (vane), D = 2 x 7.998 mm (groove, user drawing; code 2 x 8.0005), whatever the
chamfer and the threshold do, as long as d is the same on both. The groove diameter is measured
like the vane width, across the image (levelled by the vane tilt): per frame, the groove edge on
radial profiles about the manual circle (blocks of 9 px of arc), then on each side a parabola
x(y) through the edge points within VERT px of the side's extreme and its vertex; D_px = right
vertex - left vertex. Frames whose sides are not seen on both sides of the vertex are skipped (the
groove low in the image). The groove centre moves up and down the image while the vane is fixed,
so the groove width against its row is also a direct check of the bow seen on the vane: optics
would bend both the same way. Writes a work folder (bench/runs.py naming), each PNG with its .dat.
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
from vane_dark_frame import onset  # noqa: E402

from bench import field as F  # noqa: E402
from bench import manual as M  # noqa: E402
from bench import runs as R  # noqa: E402

Q = 0.3
HALF = 16.0
STEP = 0.25
NB = 9  # px of arc per block
VERT = 150.0  # px either side of the vertex row used for the parabola
COVER = 60.0  # px the edge points must reach on both sides of the vertex
CUT = 3.0
W_MM = 7.998
D_MM = 2 * 7.998
D_CODE_MM = 2 * 8.0005


def groove_edges(img, pts):
    """Edge points (col, row) of the groove on radial profiles about the manual circle."""

    c, r0 = M._circle(pts)
    t = np.arange(-HALF, HALF + STEP / 2, STEP)
    phi = np.arctan2(pts[:, 1] - c[1], pts[:, 0] - c[0])
    out = []
    for side in (phi > np.pi / 2) | (phi < -np.pi / 2), np.abs(phi) <= np.pi / 2:
        if side.sum() < 4:
            continue
        ps = phi[side]
        if (ps.max() - ps.min()) > np.pi:  # left side straddles +-pi
            ps = np.mod(ps, 2 * np.pi)
        dphi = 1.0 / r0
        grid = np.arange(ps.min(), ps.max(), dphi)
        for i in range(0, len(grid) - NB + 1, NB):
            a = grid[i : i + NB]
            d = np.c_[np.cos(a), np.sin(a)]
            rr = r0 + t[:, None]  # (t, a)
            cols = c[0] + rr * d[:, 0]
            rows = c[1] + rr * d[:, 1]
            prof = map_coordinates(img, [rows.ravel(), cols.ravel()], order=1).reshape(rows.shape)
            e = onset(t, prof.mean(1), qs=(Q,))[0]
            if np.isnan(e):
                continue
            am = float(a.mean())
            out.append(c + (r0 + e) * np.array([np.cos(am), np.sin(am)]))
    return np.array(out), c, r0


def vertex(x, y, sign):
    """Extreme x (sign +1 max, -1 min) of a parabola x(y) fitted near the extreme, with the
    points beyond CUT px dropped and refitted. Returns (x_v, y_v, rms, ok)."""

    k = np.argmax(sign * x)
    keep = np.abs(y - y[k]) <= VERT
    for _ in range(10):
        if keep.sum() < 6:
            return np.nan, np.nan, np.nan, False
        cpar = np.polyfit(y[keep], x[keep], 2)
        yv = -cpar[1] / (2 * cpar[0])
        near = np.abs(y - yv) <= VERT
        e = x - np.polyval(cpar, y)
        new = near & (np.abs(e) <= CUT)
        if (new == keep).all():
            break
        keep = new
    xv = float(np.polyval(cpar, yv))
    ok = bool(sign * cpar[0] < 0) and (y[keep].min() <= yv - COVER) and (y[keep].max() >= yv + COVER)
    return xv, float(yv), float(np.sqrt(np.mean(e[keep] ** 2))), ok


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

    def lev(p):  # px, rotated so the vane is vertical (no scale)
        return np.c_[ct * p[:, 0] - st * p[:, 1], st * p[:, 0] + ct * p[:, 1]]

    rows_out, pts_first = [], None
    for k, f in enumerate(frames):
        img = F.read_frame(files[f], s).astype(float)
        e, c, r0 = groove_edges(img, rois["R_curve"][f])
        if pts_first is None:
            pts_first = (img, e)
        q = lev(e)
        cq = lev(c[None])[0]
        left, right = q[q[:, 0] < cq[0]], q[q[:, 0] >= cq[0]]
        vl = vertex(left[:, 0], left[:, 1], -1) if len(left) > 6 else (np.nan,) * 3 + (False,)
        vr = vertex(right[:, 0], right[:, 1], 1) if len(right) > 6 else (np.nan,) * 3 + (False,)
        ok = vl[3] and vr[3]
        rows_out.append([f + 1, cq[1], vl[0], vl[1], vr[0], vr[1], vr[0] - vl[0], vl[2], vr[2],
                         cal.width_frame_px[k], int(ok)])
    a = np.array(rows_out, float)
    good = a[:, -1] == 1
    D_px = a[good, 6]
    W_px = a[good, 9]
    sc = (W_MM + D_MM) / (W_px + D_px) * 1e3  # um/px per frame
    s_mean = (W_MM + D_MM) / (W_px.mean() + D_px.mean()) * 1e3
    d_um = (W_MM * 1e3 - s_mean * W_px.mean()) / 2
    s_code = (W_MM + D_CODE_MM) / (W_px.mean() + D_px.mean()) * 1e3

    out = R.new_dir(case, R.name("scale_check", int(good.sum()), "vane_groove", f"dark{Q:g}"))
    F._write_table(
        out / "groove_width_per_frame",
        "Per frame (px, levelled by the vane tilt): groove centre row, left / right vertex of the "
        "groove edge (dark-gap onset q = 0.3), groove width = right - left, parabola RMS, vane "
        "width of the same frame, used 1 = both vertices seen",
        ["frame", "centre_row_px", "xl_px", "yl_px", "xr_px", "yr_px", "groove_width_px",
         "rms_l_px", "rms_r_px", "vane_width_px", "used"],
        a.tolist(),
    )

    plt = F._pyplot()
    plt.rcParams["font.size"] = 11
    # groove width against its row, beside the vane's local width at the same rows (relative)
    from vane_method_repeat import GRID

    lw = np.nanmean(np.array([c["width"] for c in local]), 0)
    okg = ~np.isnan(lw)
    yrow = 0.5 * (a[good, 3] + a[good, 5])
    # back to image rows for the comparison with the vane curve (rotation is 0.8 deg: ~row)
    fig, ax = plt.subplots(figsize=(6.4, 3.8))
    ax.plot(yrow, (D_px / D_px.mean() - 1) * 100, "o", ms=4, color="#c0392b", label="그루브 가로 지름")
    ax.plot(GRID[okg], (lw[okg] / np.nanmean(lw[okg]) - 1) * 100, "-", color="#1f6fb4",
            label="베인 국소 폭 (44장 평균)")
    ax.axhline(0, color="k", lw=0.6)
    ax.set_xlabel("영상 세로 위치 (px)")
    ax.set_ylabel("평균에서 벗어난 양 (%)")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=2, frameon=False, fontsize=9)
    fig.tight_layout()
    fig.savefig(out / "width_vs_row.png", dpi=170)
    plt.close(fig)
    F._write_table(
        out / "width_vs_row",
        "Relative deviation from the mean (%): groove width per used frame at its vertex row, and "
        "the vane local width (44-frame mean) on a row grid; kind 0 = groove, 1 = vane",
        ["kind", "row_px", "dev_pct"],
        [[0, float(y), float(v)] for y, v in zip(yrow, (D_px / D_px.mean() - 1) * 100, strict=True)]
        + [[1, float(y), float(v)] for y, v in
           zip(GRID[okg], (lw[okg] / np.nanmean(lw[okg]) - 1) * 100, strict=True)],
    )

    img, e = pts_first
    c0, c1 = int(e[:, 0].min()) - 40, int(e[:, 0].max()) + 40
    r0_, r1_ = max(0, int(e[:, 1].min()) - 40), min(img.shape[0], int(e[:, 1].max()) + 40)
    fig, ax = plt.subplots(figsize=(6.4, 5.4))
    ax.imshow(img[r0_:r1_, c0:c1], cmap="gray", vmin=0, vmax=255,
              extent=(c0 - 0.5, c1 - 0.5, r1_ - 0.5, r0_ - 0.5))
    ax.plot(*e.T, ".", ms=2.5, color="#e74c3c")
    ax.set_aspect("equal")
    ax.set_xlabel("영상 가로 위치 (px)")
    ax.set_ylabel("영상 세로 위치 (px)")
    fig.tight_layout()
    fig.savefig(out / "groove_edges_frame1.png", dpi=170)
    plt.close(fig)
    F._write_table(out / "groove_edges_frame1", "Frame 1: groove edge points (px)",
                   ["col_px", "row_px"], e.tolist())

    print(f"frames used {good.sum()} / {len(frames)} (groove centre rows "
          f"{a[good, 1].min():.0f}-{a[good, 1].max():.0f})")
    print(f"  vane width  W_px {W_px.mean():.2f} +- {W_px.std():.2f}")
    print(f"  groove width D_px {D_px.mean():.2f} +- {D_px.std():.2f} (parabola RMS L "
          f"{np.nanmean(a[good, 7]):.2f}, R {np.nanmean(a[good, 8]):.2f})")
    print(f"  s = (7.998 + 15.996) / (W_px + D_px) = {s_mean:.3f} um/px (per frame "
          f"{sc.mean():.3f} +- {sc.std():.3f}); code groove 16.001: {s_code:.3f}")
    print(f"  edge offset d = {d_um:.1f} um into the material; vane-only scale (7.798) "
          f"{cal.s * 1e3:.3f}; groove-only with D + 2 x 0.1: {(D_MM + 0.2) / D_px.mean() * 1e3:.3f}")
    print(f"  visible at s: vane {W_px.mean() * s_mean / 1e3:.4f} mm, groove {D_px.mean() * s_mean / 1e3:.4f} mm")
    R.record(
        out,
        "scale_check",
        t0,
        {"rpm": 2700},
        frames=int(good.sum()),
        scale_um=s_mean,
        note=f"베인 폭 + 그루브 지름 (어두운 경계 q={Q}): {s_mean:.3f} um/px, 경계 치우침 "
        f"{d_um:.0f} um; 베인 7.798 기준 {cal.s * 1e3:.3f}",
    )
    print(f"wrote {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
