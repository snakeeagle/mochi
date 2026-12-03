"""Dot-grid target (250 um dots, 500 um pitch) taken with the same camera set-up: scale, distortion
and blur over the field, compared with the vane's row-dependent width.

    python scripts/grid_dots_calibration.py ["field_kit/results/Pressure condition 2/2700 RPM"] [grid bmp]

Dot centres are intensity-weighted centroids, so they do not depend on where an edge is placed
(no edge offset d). The dots are put on lattice indices (i, j) from the nearest-neighbour vectors;
the mapping image -> target (0.5 mm x (i, j)) is fitted as similarity, affine, homography and
homography + radial distortion, and the residuals show what each leaves. Local scale: the length
of each lattice step (500 um) in px, horizontally and vertically, binned over the image rows in
the columns where the vane lies (430-880 px) and set against the vane's local width (calibration
work folder). Blur: each dot's radial brightness profile fitted with an erf edge (radius R at
half depth, edge width sigma); the dark-onset radius at q = 0.3 (from the dark centre outward, the
edge definition of the vane calibration) shows how much the edge position moves with blur.
Writes a work folder (bench/runs.py naming), each PNG with its Tecplot .dat.
"""

from __future__ import annotations

import sys
import time
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi
from scipy.optimize import least_squares
from scipy.spatial import cKDTree
from scipy.special import erfc

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / "scripts"), str(ROOT / "src")]

from bench import field as F  # noqa: E402
from bench import runs as R  # noqa: E402

PITCH_UM = 500.0
DOT_UM = 250.0
Q = 0.3
VANE_COLS = (430, 880)
S_CAL_UM = 17.938  # vane-width calibration (dark edge q = 0.3)


def detect(img):
    bg = ndi.median_filter(img, size=41)
    norm = img / np.maximum(bg, 1.0)
    lab, _ = ndi.label(norm < 0.65)
    keep = []
    for k, sl in enumerate(ndi.find_objects(lab), start=1):
        rr, cc = np.nonzero(lab[sl] == k)
        if not 40 <= len(rr) <= 400:
            continue
        rr, cc = rr + sl[0].start, cc + sl[1].start
        cov = np.cov(np.c_[cc, rr].T)
        ev = np.linalg.eigvalsh(cov)
        if ev[1] / max(ev[0], 1e-6) > 1.6:
            continue
        keep.append((float(cc.mean()), float(rr.mean())))
    pts = np.array(keep)
    # intensity-weighted centroid in a window about each blob
    out = []
    for cx, cy in pts:
        x0, y0 = int(round(cx)) - 10, int(round(cy)) - 10
        if x0 < 0 or y0 < 0 or x0 + 21 > img.shape[1] or y0 + 21 > img.shape[0]:
            continue
        win = img[y0 : y0 + 21, x0 : x0 + 21]
        b = bg[y0 : y0 + 21, x0 : x0 + 21]
        w = np.clip(b - win, 0, None)
        w[w < 0.3 * w.max()] = 0
        yy, xx = np.mgrid[0:21, 0:21]
        out.append((x0 + (w * xx).sum() / w.sum(), y0 + (w * yy).sum() / w.sum()))
    return np.array(out), bg


def lattice(p):
    """Integer lattice indices (i, j) for the dot centres, from the nearest-neighbour steps."""

    tree = cKDTree(p)
    _, nn = tree.query(p, k=5)
    v = (p[nn[:, 1:]] - p[:, None, :]).reshape(-1, 2)
    ang = np.degrees(np.arctan2(v[:, 1], v[:, 0]))
    a1 = np.median(v[np.abs(ang) < 45], axis=0)  # toward +col
    a2 = np.median(v[np.abs(ang - 90) < 45], axis=0)  # toward +row
    c = np.array([640.0, 512.0])
    p0 = p[np.argmin(np.hypot(*(p - c).T))]
    A = np.c_[a1, a2]
    for _ in range(5):
        ij = np.round(np.linalg.solve(A, (p - p0).T).T)
        X = np.c_[np.ones(len(p)), ij]
        sol, *_ = np.linalg.lstsq(X, p, rcond=None)
        p0, A = sol[0], sol[1:].T
    resid = p - (p0 + ij @ A.T)
    good = np.hypot(*resid.T) < 0.3 * np.hypot(*a1)
    return ij.astype(int), good, A


def apply_h(h, p):
    q = np.c_[p, np.ones(len(p))] @ h.reshape(3, 3).T
    return q[:, :2] / q[:, 2:]


def fit_models(p, ij):
    """Residual RMS (um) of image -> target mappings of increasing freedom."""

    X = ij * PITCH_UM  # um
    c0 = np.array([640.0, 512.0])
    out = {}
    # similarity: X = s R p + t
    def sim(q):
        s, th, tx, ty = q
        cr, sr = np.cos(th), np.sin(th)
        return np.c_[s * (cr * p[:, 0] - sr * p[:, 1]) + tx, s * (sr * p[:, 0] + cr * p[:, 1]) + ty]

    q = least_squares(lambda q: (sim(q) - X).ravel(), [S_CAL_UM, 0, 0, 0]).x
    out["similarity"] = (sim(q) - X, abs(q[0]))
    # affine
    M_ = np.c_[p, np.ones(len(p))]
    A, *_ = np.linalg.lstsq(M_, X, rcond=None)
    out["affine"] = (M_ @ A - X, None)
    # homography (DLT, then refine)
    h0 = np.array([A[0, 0], A[1, 0], A[2, 0], A[0, 1], A[1, 1], A[2, 1], 0, 0, 1.0])
    hfit = least_squares(lambda h: (apply_h(np.r_[h, 1.0], p) - X).ravel(), h0[:8], x_scale="jac").x
    out["homography"] = (apply_h(np.r_[hfit, 1.0], p) - X, None)

    # homography + radial distortion (k1, k2, centre)
    def und(q, pp):
        cx, cy, k1, k2 = q
        d = pp - (cx, cy)
        r2 = (d**2).sum(1, keepdims=True) * 1e-6
        return (cx, cy) + d * (1 + k1 * r2 + k2 * r2**2)

    def res(q):
        return (apply_h(np.r_[q[4:], 1.0], und(q[:4], p)) - X).ravel()

    qr = least_squares(res, np.r_[c0, 0.0, 0.0, hfit], x_scale="jac").x
    out["homography+radial"] = (res(qr).reshape(-1, 2), qr[:4])
    return out, hfit, qr


def dot_profile(img, bg, c):
    """Erf fit of a dot's radial profile: (R at half depth px, sigma px, R at q = 0.3 px)."""

    x0, y0 = int(round(c[0])) - 14, int(round(c[1])) - 14
    if x0 < 0 or y0 < 0 or x0 + 29 > img.shape[1] or y0 + 29 > img.shape[0]:
        return np.nan, np.nan, np.nan
    win = img[y0 : y0 + 29, x0 : x0 + 29]
    yy, xx = np.mgrid[0:29, 0:29]
    r = np.hypot(xx + x0 - c[0], yy + y0 - c[1]).ravel()
    v = win.ravel()
    m = r <= 14

    def f(q):
        bgl, dk, rr, sg = q
        return bgl - (bgl - dk) * 0.5 * erfc((r[m] - rr) / (np.sqrt(2) * abs(sg)))

    q0 = [np.percentile(v[m], 90), np.percentile(v[m], 5), 7.0, 1.0]
    q = least_squares(lambda q: f(q) - v[m], q0).x
    rr, sg = q[2], abs(q[3])
    # dark-onset radius: from the dark centre outward, where the profile reaches dark + Q (bg - dark)
    # (the erf model: 0.5 erfc(z) = 1 - Q)
    rq = rr + np.sqrt(2) * sg * _erfcinv(2 * (1 - Q))
    return float(rr), float(sg), float(rq)


def _erfcinv(y):
    from scipy.special import erfcinv

    return float(erfcinv(y))


def main(argv: list[str]) -> int:
    case = (
        Path(argv[0]).resolve()
        if argv
        else ROOT / "field_kit" / "results" / "Pressure condition 2" / "2700 RPM"
    )
    src = Path(argv[1]) if len(argv) > 1 else next(case.glob("192*.bmp"))
    t0 = time.time()
    img = F.read_frame(src, dict(F.DEFAULTS)).astype(float)
    p, bg = detect(img)
    ij, good, A = lattice(p)
    p, ij = p[good], ij[good]
    models, hfit, qr = fit_models(p, ij)
    prof = np.array([dot_profile(img, bg, c) for c in p])

    out = R.new_dir(case, R.name("grid_cal", 1, "dots500um"))
    plt = F._pyplot()
    plt.rcParams["font.size"] = 11

    # local lattice steps (um per px) horizontally and vertically
    key = {tuple(k): n for n, k in enumerate(ij)}
    steps = []
    for n, (i, j) in enumerate(ij):
        for di, dj, kind in ((1, 0, 0), (0, 1, 1)):
            m = key.get((i + di, j + dj))
            if m is not None:
                d = p[m] - p[n]
                steps.append([kind, *(0.5 * (p[m] + p[n])), PITCH_UM / np.hypot(*d)])
    steps = np.array(steps)
    F._write_table(
        out / "dots",
        f"{src.name}: dot centres (px, intensity-weighted), lattice indices, erf radius R and edge "
        "width sigma (px), dark-onset radius at q = 0.3 (px)",
        ["col_px", "row_px", "i", "j", "R_px", "sigma_px", "Rq_px"],
        np.c_[p, ij, prof].tolist(),
    )
    F._write_table(
        out / "local_scale",
        "Local lattice step (500 um) as scale um/px at the step midpoint; kind 0 = horizontal, "
        "1 = vertical",
        ["kind", "col_px", "row_px", "scale_um_per_px"],
        steps.tolist(),
    )

    # local horizontal scale vs row in the vane columns, against the vane's local width
    v = np.genfromtxt(case / "calibration_44f_dark0.3" / "vane_local_width.csv", delimiter=",",
                      names=True, encoding="utf-8-sig")
    inv = (steps[:, 1] >= VANE_COLS[0]) & (steps[:, 1] <= VANE_COLS[1])
    edges_r = np.arange(0, 1025, 50)
    rows_b, sx_b, sy_b = [], [], []
    for lo, hi in zip(edges_r[:-1], edges_r[1:], strict=True):
        m = inv & (steps[:, 2] >= lo) & (steps[:, 2] < hi)
        mx, my = m & (steps[:, 0] == 0), m & (steps[:, 0] == 1)
        if mx.sum() >= 3 and my.sum() >= 3:
            rows_b.append(0.5 * (lo + hi))
            sx_b.append(np.median(steps[mx, 3]))
            sy_b.append(np.median(steps[my, 3]))
    rows_b, sx_b, sy_b = map(np.array, (rows_b, sx_b, sy_b))
    vw = v["width_mean_px"]
    fig, ax = plt.subplots(figsize=(6.4, 3.8))
    ax.plot(rows_b, (sx_b / sx_b.mean() - 1) * 100, "o-", color="#c0392b", ms=4,
            label="격자 가로 배율 (베인 열)")
    ax.plot(v["row_px"], -(vw / vw.mean() - 1) * 100, "-", color="#1f6fb4",
            label="베인 폭에서 본 배율 (= −폭 변화)")
    ax.axhline(0, color="k", lw=0.6)
    ax.set_xlabel("영상 세로 위치 (px)")
    ax.set_ylabel("평균에서 벗어난 양 (%)")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=2, frameon=False, fontsize=9)
    fig.tight_layout()
    fig.savefig(out / "scale_vs_row.png", dpi=170)
    plt.close(fig)
    F._write_table(
        out / "scale_vs_row",
        f"Median lattice-step scale (um/px) in 50-row bins, columns {VANE_COLS[0]}-{VANE_COLS[1]} px",
        ["row_px", "scale_x_um_per_px", "scale_y_um_per_px"],
        np.c_[rows_b, sx_b, sy_b].tolist(),
    )

    # distortion left after a homography (arrows x50)
    e = models["homography"][0]
    fig, ax = plt.subplots(figsize=(6.4, 5.2))
    ax.quiver(p[:, 0], p[:, 1], e[:, 0], -e[:, 1], np.hypot(*e.T), angles="xy", scale_units="xy",
              scale=1 / 20.0, cmap="viridis", width=0.002)
    ax.set_xlim(0, img.shape[1])
    ax.set_ylim(img.shape[0], 0)
    ax.set_aspect("equal")
    ax.set_xlabel("영상 가로 위치 (px)")
    ax.set_ylabel("영상 세로 위치 (px)")
    ax.set_title("투영 변환 후 남은 위치 오차 (화살표 20배, µm → px)", fontsize=10)
    fig.tight_layout()
    fig.savefig(out / "residual_after_homography.png", dpi=170)
    plt.close(fig)
    F._write_table(
        out / "residual_after_homography",
        "Dot position error left after the image -> target homography (um, target frame)",
        ["col_px", "row_px", "ex_um", "ey_um"],
        np.c_[p, e].tolist(),
    )

    # blur (erf sigma) and the dark-onset radius over the field
    for name, col, lab in (("sigma", 1, "가장자리 흐림 σ (px)"), ("Rq", 2, "q = 0.3 겉보기 반지름 (px)")):
        ok = ~np.isnan(prof[:, col])
        vals = prof[ok, col]
        lo, hi = np.percentile(vals, [2, 98])
        fig, ax = plt.subplots(figsize=(6.4, 5.2))
        sc = ax.scatter(p[ok, 0], p[ok, 1], c=vals, s=10, cmap="viridis", vmin=lo, vmax=hi)
        ax.set_xlim(0, img.shape[1])
        ax.set_ylim(img.shape[0], 0)
        ax.set_aspect("equal")
        ax.set_xlabel("영상 가로 위치 (px)")
        ax.set_ylabel("영상 세로 위치 (px)")
        fig.colorbar(sc, ax=ax, label=lab, shrink=0.8)
        fig.tight_layout()
        fig.savefig(out / f"map_{name}.png", dpi=170)
        plt.close(fig)

    # report
    print(f"{src.name}: {len(p)} dots on the lattice; step vectors {A[:, 0].round(3)}, {A[:, 1].round(3)} px")
    for k, (e_, extra) in models.items():
        print(f"  {k:18s} RMS {np.sqrt(np.mean(e_**2)):6.2f} um, max {np.hypot(*e_.T).max():6.1f} um"
              + (f"  (scale {extra:.4f} um/px)" if k == "similarity" else "")
              + (f"  (centre {extra[0]:.0f},{extra[1]:.0f}, k1 {extra[2]:.3e}, k2 {extra[3]:.3e})"
                 if k == "homography+radial" else ""))
    hx = steps[steps[:, 0] == 0, 3]
    hy = steps[steps[:, 0] == 1, 3]
    print(f"  lattice step scale: horizontal {np.median(hx):.4f} (IQR {np.subtract(*np.percentile(hx, [75, 25])):.4f}), "
          f"vertical {np.median(hy):.4f} um/px; vane calibration {S_CAL_UM}")
    print(f"  vane columns, 50-row bins: horizontal scale {sx_b.min():.4f}-{sx_b.max():.4f} "
          f"(+-{(sx_b.max() - sx_b.min()) / 2 / sx_b.mean() * 100:.2f} %)")
    vin = (p[:, 0] >= VANE_COLS[0]) & (p[:, 0] <= VANE_COLS[1])
    for name, col in (("R (half depth)", 0), ("sigma", 1), ("Rq (q=0.3)", 2)):
        x = prof[vin, col]
        print(f"  {name:15s} vane columns: median {np.nanmedian(x):.2f} px, 5-95 % "
              f"{np.nanpercentile(x, 5):.2f}-{np.nanpercentile(x, 95):.2f}; corr with row "
              f"{np.corrcoef(p[vin, 1][~np.isnan(x)], x[~np.isnan(x)])[0, 1]:+.2f}")
    print(f"  expected dot radius {DOT_UM / 2 / np.median(hx):.2f} px at the grid scale")
    R.record(
        out,
        "grid_cal",
        t0,
        {"rpm": 2700},
        frames=1,
        scale_um=float(np.median(hx)),
        note=f"{src.name}: 점 격자 500 um, 점 {len(p)}개; 가로 배율 {np.median(hx):.4f}, 세로 "
        f"{np.median(hy):.4f} um/px",
    )
    print(f"wrote {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
