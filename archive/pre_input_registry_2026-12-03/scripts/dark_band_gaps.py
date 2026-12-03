"""Clearances from the dark bands, with the row-dependent edge offset d(y) taken off.

    python scripts/dark_band_gaps.py ["field_kit/results/Pressure condition 2/2700 RPM"]

Each film shows as a dark band between two part faces: the curved film between a bush arc and
the groove, the flat film between a bush flat and the vane flank. The band is placed by the manual
contours; both its edges are the dark-gap onset (q = 0.3, as in the calibration): from the band
centre outward until the brightness first exceeds I_dark + q (I_face - I_dark), I_dark inside the
band, I_face 4-12 px beyond each manual line; blocks with a face less than 10 grey levels above the
band are not used. Each edge lies d inside its part, so h = s w - 2 d, with w the band width (px)
and s the scale. d is not constant: the fixed vane gives it row by row, d(y) = (7.998 - s W(y)) / 2,
W(y) the vane's local width (calibration work folder, 44-frame mean). Per frame the minimum over
the band, once with d = 0.1 mm (the C0.1 assumption) and once with d(y). Curved: radial profiles
about the manual bush-arc circle, blocks of 9 px of arc; flat: profiles across the band in 9-row
blocks. The end 10 % of each face (fillet run-out) and blocks more than 3 px from the running
median of 7 (bright streaks) are dropped before the minimum. Writes a work folder (bench/runs.py
naming), each PNG with its .dat.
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
from vane_fit_frame import fit_frame  # noqa: E402

from bench import field as F  # noqa: E402
from bench import manual as M  # noqa: E402
from bench import runs as R  # noqa: E402

Q = 0.3
NB = 9
STEP = 0.25
W_MM = 7.998
S_UM = 17.938  # calibration (vane width 7.798 mm, dark edge q = 0.3)
GAPS = {
    "in_curved": ("BS", "curved", "흡입 곡면"),
    "in_flat": ("BS", "flat", "흡입 평면"),
    "out_curved": ("BD", "curved", "토출 곡면"),
    "out_flat": ("BD", "flat", "토출 평면"),
}
TAG = {"BS": ("B_S", "Vane_S"), "BD": ("B_D", "Vane_D")}
END_FRAC = 0.1  # blocks dropped at each end of the face (fillet run-out)
JUMP_PX = 3.0  # blocks this far from the running median (7 blocks) dropped


def clean(bw):
    """Drop the end blocks and isolated jumps (bright streaks, fillets) from (row, width) rows."""

    bw = bw[~np.isnan(bw[:, 1])]
    n = len(bw)
    k = int(np.ceil(END_FRAC * n))
    bw = bw[k : n - k]
    if len(bw) < 7:
        return bw
    pad = np.r_[np.full(3, np.nan), bw[:, 1], np.full(3, np.nan)]
    med = np.array([np.nanmedian(pad[i : i + 7]) for i in range(len(bw))])
    return bw[np.abs(bw[:, 1] - med) <= JUMP_PX]


def _cross(x, p, lev):
    above = p > lev
    if not above.any() or above[0]:
        return np.nan
    j = int(np.argmax(above))
    return float(x[j - 1] + (lev - p[j - 1]) / (p[j] - p[j - 1]) * (x[j] - x[j - 1]))


MIN_CONTRAST = 10.0  # grey levels between the band and a face; below it the edge is not used
FACE_WIN = (4.0, 12.0)  # px beyond the manual line: face brightness


def band(t, p, lo0, hi0):
    """Both onsets (t_low, t_high) of the dark band lying between the manual lines lo0 < hi0:
    dark level inside the band, face levels beyond each manual line, each edge scanned from the
    band centre outward. NaN when a face is too dim to give an edge."""

    inner = (t > lo0 + 1.0) & (t < hi0 - 1.0)
    if inner.sum() < 4:
        inner = np.abs(t - 0.5 * (lo0 + hi0)) <= 2.0
    dark = float(np.percentile(p[inner], 20))
    centre = float(t[inner][np.argmin(p[inner])]) if inner.any() else 0.5 * (lo0 + hi0)
    out = []
    for sgn, ref in ((-1, lo0), (1, hi0)):
        x = sgn * (t - centre)
        m = x >= 0
        o = np.argsort(x[m])
        xs, ps = x[m][o], p[m][o]
        xr = sgn * (ref - centre)  # the manual line, in x
        face = ps[(xs >= xr + FACE_WIN[0]) & (xs <= xr + FACE_WIN[1])]
        if not len(face) or np.median(face) - dark < MIN_CONTRAST:
            return np.nan, np.nan
        e = _cross(xs, ps, dark + Q * (np.median(face) - dark))
        if np.isnan(e):
            return np.nan, np.nan
        out.append(centre + sgn * e)
    return out[0], out[1]


def curved(img, arc_pts, groove_pts):
    """Per arc block: (row, band width px) across the curved film, outward from the bush arc."""

    c, r0 = M._circle(arc_pts)
    cg, rg = M._circle(groove_pts)
    phi = np.arctan2(arc_pts[:, 1] - c[1], arc_pts[:, 0] - c[0])
    if np.ptp(phi) > np.pi:
        phi = np.mod(phi, 2 * np.pi)
    t = np.arange(-24.0, 40.0 + STEP / 2, STEP)  # + outward: bush -> film -> groove
    grid = np.arange(phi.min(), phi.max(), 1.0 / r0)
    out = []
    for i in range(0, len(grid) - NB + 1, NB):
        a = grid[i : i + NB]
        am = float(a.mean())
        u = np.array([np.cos(am), np.sin(am)])
        # manual groove circle along this radial line: |c + (r0 + tg) u - cg| = rg
        w = c + r0 * u - cg
        disc = (w @ u) ** 2 - (w @ w - rg**2)
        if disc < 0:
            continue
        tg = float(-(w @ u) + np.sqrt(disc))
        rr = r0 + t[:, None]
        prof = map_coordinates(
            img, [(c[1] + rr * np.sin(a)).ravel(), (c[0] + rr * np.cos(a)).ravel()], order=1
        ).reshape(rr.shape[0], len(a)).mean(1)
        lo, hi = band(t, prof, 0.0, tg)
        out.append([c[1] + (r0 + 0.5 * tg) * np.sin(am), hi - lo])
    return np.array(out) if out else np.zeros((0, 2))


def flat(img, flat_pts, vane_line):
    """Per 9-row block: (row, band width px) between a bush flat and the vane flank."""

    cf = np.polyfit(flat_pts[:, 1], flat_pts[:, 0], 1)
    a_v, b_v = vane_line
    rows = np.arange(int(np.ceil(flat_pts[:, 1].min())), int(np.floor(flat_pts[:, 1].max())) + 1)
    t = np.arange(-34.0, 34.0 + STEP / 2, STEP)
    cols = np.arange(img.shape[1])
    out = []
    for i in range(0, len(rows) - NB + 1, NB):
        blk = rows[i : i + NB]
        rc = float(blk.mean())
        xf, xv = np.polyval(cf, rc), a_v + b_v * rc
        mid = 0.5 * (xf + xv)
        prof = np.mean([np.interp(mid + t, cols, img[r]) for r in blk], axis=0)
        lo, hi = band(t, prof, min(xf, xv) - mid, max(xf, xv) - mid)
        out.append([rc, (hi - lo) / np.hypot(1.0, b_v)])
    return np.array(out)


def main(argv: list[str]) -> int:
    case = (
        Path(argv[0]).resolve()
        if argv
        else ROOT / "field_kit" / "results" / "Pressure condition 2" / "2700 RPM"
    )
    t0 = time.time()
    bmp, rois, frames = B.load(case)
    v = np.genfromtxt(
        case / "calibration_44f_dark0.3" / "vane_local_width.csv",
        delimiter=",",
        names=True,
        encoding="utf-8-sig",
    )
    s = S_UM * 1e-3

    def d_of(y):
        return (W_MM - s * np.interp(y, v["row_px"], v["width_mean_px"])) / 2  # mm, ends held

    theta = np.degrees(M.fit(rois, 2700, dict(M.DEFAULT_INSET_MM)).theta) % 360
    st = F.load_settings(ROOT / "field_kit" / "settings.json", bmp)
    files = F.frame_files(bmp, st)
    res = {k: [] for k in GAPS}  # per frame: (h_min const, h_min d(y), row at min, band min px)
    for f in frames:
        img = F.read_frame(files[f], st).astype(float)
        man = fit_frame(rois, f)
        for key, (bush, kind, _) in GAPS.items():
            tag, vane = TAG[bush]
            if kind == "curved":
                bw = curved(img, rois[f"{tag}_arc"][f], rois["R_curve"][f])
            else:
                bw = flat(img, rois[f"{tag}_flat"][f], (man["a"][vane], man["b"]))
            bw = clean(bw)
            y, w = bw[:, 0], bw[:, 1]
            h0 = (s * w - 2 * 0.1) * 1e3
            h1 = (s * w - 2 * d_of(y)) * 1e3
            j = int(np.argmin(h1))
            res[key].append([float(h0.min()), float(h1.min()), float(y[j]), float(w.min())])
    out = R.new_dir(case, R.name("dark_band_gap", len(frames), f"dark{Q:g}", "dy"))
    plt = F._pyplot()
    plt.rcParams["font.size"] = 11

    yy = np.linspace(v["row_px"].min(), v["row_px"].max(), 200)
    fig, ax = plt.subplots(figsize=(6.2, 3.4))
    ax.plot(yy, d_of(yy) * 1e3, "-", color="#2c3e50", lw=1.6)
    ax.axhline(100, color="#c0392b", ls="--", lw=1)
    ax.set_xlabel("영상 세로 위치 (px)")
    ax.set_ylabel("경계 치우침 d (µm)")
    fig.tight_layout()
    fig.savefig(out / "edge_offset_d_vs_row.png", dpi=170)
    plt.close(fig)
    F._write_table(
        out / "edge_offset_d_vs_row",
        f"Edge offset d(y) = (7.998 - s W(y)) / 2 from the vane's local width, s = {S_UM} um/px (um)",
        ["row_px", "d_um"],
        [[float(a), float(b)] for a, b in zip(yy, d_of(yy) * 1e3, strict=True)],
    )

    th = np.array([theta[k] for k in range(len(frames))])
    o = np.argsort(th)
    cols = {"in_curved": "#1f6fb4", "in_flat": "#7fb3e0", "out_curved": "#c0392b", "out_flat": "#e6a29a"}
    fig, ax = plt.subplots(figsize=(6.6, 3.8))
    tab = []
    for key, (_, _, lab) in GAPS.items():
        a = np.array(res[key])
        ax.plot(th[o], a[o, 1], "o-", ms=2.5, lw=1.0, color=cols[key], label=lab)
        tab += [[list(GAPS).index(key), k + 1, float(th[k]), *map(float, a[k])] for k in range(len(frames))]
    ax.axhline(0, color="k", lw=0.6)
    ax.set_xlim(0, 360)
    ax.set_xlabel("크랭크각 θ (°)")
    ax.set_ylabel("최소 간극 (µm)")
    ax.legend(loc="center left", bbox_to_anchor=(1.01, 0.5), frameon=False, fontsize=9)
    fig.tight_layout()
    fig.savefig(out / "h_min_vs_crank.png", dpi=170)
    plt.close(fig)
    F._write_table(
        out / "h_min_vs_crank",
        "Minimum clearance per frame from the dark band (q = 0.3 edges): film 0-3 = in_curved, "
        "in_flat, out_curved, out_flat; h with d = 0.1 mm and with d(y) (um), row of the d(y) "
        "minimum (px), narrowest band (px)",
        ["film", "frame", "theta_deg", "h_min_d0.1_um", "h_min_dy_um", "row_px", "band_min_px"],
        tab,
    )
    print(f"{len(frames)} frames, s {S_UM} um/px; d(y) {d_of(yy).min() * 1e3:.0f}-{d_of(yy).max() * 1e3:.0f} um")
    print("film          h_min median (range), d = 0.1     |  d(y)                 | row of min")
    med = {}
    for key, (_, _, lab) in GAPS.items():
        a = np.array(res[key])
        med[key] = float(np.median(a[:, 1]))
        print(f"  {key:11s} {np.median(a[:, 0]):6.1f} ({a[:, 0].min():6.1f} .. {a[:, 0].max():6.1f}) | "
              f"{np.median(a[:, 1]):6.1f} ({a[:, 1].min():6.1f} .. {a[:, 1].max():6.1f}) | "
              f"{np.median(a[:, 2]):.0f} (d there {d_of(np.median(a[:, 2])) * 1e3:.0f} um)")
    R.record(
        out,
        "dark_band_gap",
        t0,
        {"rpm": 2700},
        frames=len(frames),
        inset="d(y) (베인 국소 폭)",
        scale_um=S_UM,
        gaps=med,
        note="어두운 띠 경계 q=0.3, h = s w - 2 d(y)",
    )
    print(f"wrote {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
