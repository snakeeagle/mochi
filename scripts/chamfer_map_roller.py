"""Chamfer map of the roller groove (hole) from the USB-microscope photos, by merging photos.

    python scripts/chamfer_map_roller.py

Photos: Component_profile/Roller/ (2026-11-13), two series, one per land (taken in time order):
  series A  19_40_29 .. 19_40_35 (2)   groove centre to the RIGHT of the photos
  series B  19_42_50 .. 19_43_53       groove centre to the LEFT of the photos

Photo orientation (2026-11-27, user): only the vane photos were all taken cylinder side up. The
roller was not always square to the camera: the suction-side series (B) is turned. Each photo's
turn is read from the end-face machining lay (straight parallel grinding marks: within one photo
and across series A they agree to about 1.5 deg). Series A is the reference (its two land ends
sit within about 3 deg of the drawing with the chamber-side opening straight up), and every photo is
turned so
that its lay matches A's. With the turn known, the groove circle alone fixes where a photo sits,
so photo groups no longer slide along the circle.

Method (one series at a time):
 0. lay direction per photo -> turn theta_k (image axes); photos of one texture-linked group get
    the group's mean turn; two groups that see the same land end (END_LINKS) get their relative
    turn from registering that end shape (edge structure, turn + shift), keeping their mean lay turn;
 1. groove edge points per photo: gradient points, RANSAC circle (R 640-800 px), turned by theta_k;
 2. photo-to-photo translation from the end-face texture (high-pass NCC on the bright face of the
    turned photos, full-resolution refinement); pairs with a clear peak become constraints;
 3. joint least squares: one circle (centre at the origin, radius R) and one translation per
    photo, so that all edge points of all photos lie on the circle and the NCC pairs hold;
 4. radial intensity profiles every 0.25 deg on each photo: E_wall = band->hole step (inner,
    the true hole wall), E_edge = face->band step (outer, the visible boundary); w = r_edge - r_wall;
 5. where the wall leaves the circle by more than 4 px the land has ended (an opening): the two
    land ends give the series' angular position against the drawing (chamber-side opening 48.5 deg,
    channel 45 deg from the groove axis; land 86.5 deg).

Outputs -> results/chamfer_profile/chamfer_map/roller/
"""
from __future__ import annotations

import json
from pathlib import Path

import cv2
import numpy as np
from scipy.ndimage import gaussian_filter, map_coordinates
from scipy.optimize import least_squares

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "Component_profile" / "Roller"
OUT = ROOT / "results" / "chamfer_profile" / "chamfer_map" / "roller"
SERIES = {
    "A": ["19_40_29_Pro", "19_40_30_Pro", "19_40_33_Pro", "19_40_35_Pro", "19_40_35_Pro (2)"],
    "B": ["19_42_50_Pro", "19_42_56_Pro", "19_42_59_Pro", "19_43_23_Pro", "19_43_24_Pro",
          "19_43_46_Pro", "19_43_47_Pro", "19_43_49_Pro", "19_43_52_Pro", "19_43_53_Pro"],
}
R_TRUE_MM = 8.0005  # drawing, groove dia 16.001
LAND_DEG = 86.5
MOUTH_DEG, CHANNEL_DEG = 48.5, 45.0  # land ends from the groove axis (drawing): chamber side, channel side
# drawing land ends in the photo frame with the chamber-side opening straight up (beta = 90 deg)
LAND_ENDS = {"A": (90.0 + MOUTH_DEG, 270.0 - CHANNEL_DEG), "B": (-90.0 + CHANNEL_DEG, 90.0 - MOUTH_DEG)}
SIDE = {"A": "토출 쪽", "B": "흡입 쪽"}
C0 = np.array([319.5, 239.5])  # photo centre (640 x 480), the turn is applied about it
# Photos of different texture groups that show the same land end (2026-11-27, user: the two
# suction-side chamber-side opening photos must overlap). Registered by their edge structure (turn +
# shift), which
# fixes the two groups' relative turn better than the lay (one lay reading is good to ~1.5 deg).
END_LINKS = {"B": [("19_42_56_Pro", "19_43_46_Pro")]}


def load(name):
    return cv2.imread(str(SRC / f"WIN_20261113_{name}.jpg"), cv2.IMREAD_GRAYSCALE).astype(float)


def wrap90(a):
    return (a + 90.0) % 180.0 - 90.0


def face_mask(img):
    m = gaussian_filter(img, 5) > 150
    return cv2.erode(m.astype(np.uint8), np.ones((15, 15), np.uint8)).astype(bool)


def lay_deg(img):
    """End-face lay direction (deg, image axes with y down, in [-90, 90)) and its coherence (0-1).

    Structure tensor of the high-passed bright face, summed over the face: the dominant gradient
    direction is across the marks, the lay is 90 deg from it."""
    hp = gaussian_filter(img, 1.0) - gaussian_filter(img, 8)
    m = face_mask(img)
    gy, gx = np.gradient(hp)
    a, b, c = (gx * gx)[m].sum(), (gy * gy)[m].sum(), (gx * gy)[m].sum()
    return float(wrap90(0.5 * np.degrees(np.arctan2(2 * c, a - b)) + 90.0)), float(np.hypot(a - b, 2 * c) / (a + b))


def rmat(th_deg):
    t = np.radians(th_deg)
    return np.array([[np.cos(t), -np.sin(t)], [np.sin(t), np.cos(t)]])


def turn_pts(P, th_deg):
    """Photo pixel -> turned-photo pixel (turn about the photo centre, image axes)."""
    return (P - C0) @ rmat(th_deg).T + C0


def unturn_pts(Q, th_deg):
    return (Q - C0) @ rmat(th_deg) + C0


def turn_img(img, th_deg, interp=cv2.INTER_LINEAR):
    Rm = rmat(th_deg)
    return cv2.warpAffine(img, np.c_[Rm, C0 - Rm @ C0], (img.shape[1], img.shape[0]), flags=interp, borderValue=0)


def ransac_circle(P, rmin=640, rmax=800, it=5000, tol=2.0, seed=0):
    rng = np.random.default_rng(seed)
    best = (0, None)
    for _ in range(it):
        a, b, c = P[rng.choice(len(P), 3, replace=False)]
        A = np.array([2 * (b - a), 2 * (c - a)])
        y = np.array([b @ b - a @ a, c @ c - a @ a])
        try:
            cen = np.linalg.solve(A, y)
        except np.linalg.LinAlgError:
            continue
        R = np.linalg.norm(a - cen)
        if not rmin < R < rmax:
            continue
        n = np.sum(np.abs(np.linalg.norm(P - cen, axis=1) - R) < tol)
        if n > best[0]:
            best = (n, (cen, R))
    cen, R = best[1]
    inl = np.abs(np.linalg.norm(P - cen, axis=1) - R) < tol
    return cen, R, P[inl]


def edge_points(img):
    g = gaussian_filter(img, 2.0)
    gy, gx = np.gradient(g)
    mag = np.hypot(gx, gy)
    ys, xs = np.nonzero(mag > np.percentile(mag, 97))
    P = np.c_[xs, ys].astype(float)
    if len(P) > 6000:
        P = P[np.random.default_rng(1).choice(len(P), 6000, replace=False)]
    return P


def prep_tex(img, th_deg=0.0):
    hp = gaussian_filter(img, 1.0) - gaussian_filter(img, 10)
    m = face_mask(img)
    return turn_img(hp, th_deg), turn_img(m.astype(np.uint8), th_deg, cv2.INTER_NEAREST).astype(bool)


def _edge_feat(img):
    """Blurred gradient magnitude: the hole edge and land-end shape, lay texture suppressed."""
    gy, gx = np.gradient(gaussian_filter(img, 3.0))
    return np.hypot(gx, gy)


def _mncc_fft(f, mf, g, mg, minov):
    """Masked NCC for all shifts (Padfield 2012). Returns (ncc, dy, dx) of the best shift, with
    content at (r, c) of g = (r + dy, c + dx) of f (the ncc_pair convention)."""
    from scipy.signal import fftconvolve

    def corr(a, b):
        return fftconvolve(a, b[::-1, ::-1], mode="full")

    ov = np.maximum(corr(mf, mg), 1e-6)
    sf, sg = corr(f * mf, mg), corr(mf, g * mg)
    num = corr(f * mf, g * mg) - sf * sg / ov
    den = np.sqrt(np.maximum((corr(f * f * mf, mg) - sf**2 / ov) * (corr(mf, g * g * mg) - sg**2 / ov), 1e-9))
    c = np.where(ov >= minov, num / den, -np.inf)
    iy, ix = np.unravel_index(int(np.argmax(c)), c.shape)
    H, W = f.shape
    return float(c[iy, ix]), int(iy - (H - 1)), int(ix - (W - 1))


def edge_register(a, b, rot_a=0.0, rot_b=None, ths=None):
    """Shift (and, if rot_b is None, the relative turn) of photo b onto photo a from the edge
    structure. Returns (turn of b minus turn of a in image axes, ncc, dy, dx); dy, dx between the
    turned photos."""
    fa = turn_img(_edge_feat(a), rot_a)
    ma = turn_img(np.ones_like(a), rot_a, cv2.INTER_NEAREST)
    fb0, ones = _edge_feat(b), np.ones_like(b)
    if rot_b is not None:
        cands = [rot_b]
    else:
        # coarse 0.5 deg at half size, then 0.1 deg at full size
        h = lambda x: cv2.resize(x, None, fx=0.5, fy=0.5, interpolation=cv2.INTER_AREA)
        best = max((_mncc_fft(h(fa), (h(ma) > 0.99).astype(float), h(turn_img(fb0, rot_a + t)),
                              (h(turn_img(ones, rot_a + t, cv2.INTER_NEAREST)) > 0.99).astype(float), 5000)[0], t)
                   for t in (ths if ths is not None else np.arange(-20.0, 20.01, 0.5)))
        cands = rot_a + best[1] + np.arange(-0.5, 0.51, 0.1)
    res = []
    for tb in cands:
        r = _mncc_fft(fa, ma, turn_img(fb0, tb), turn_img(ones, tb, cv2.INTER_NEAREST), 20000)
        res.append((r[0], tb, r[1], r[2]))
    c, tb, dy, dx = max(res)
    return float(tb - rot_a), c, dy, dx


def ncc_at(a, ma, b, mb, dy, dx):
    H, W = a.shape
    r0, r1, c0, c1 = max(0, dy), min(H, H + dy), max(0, dx), min(W, W + dx)
    if r1 - r0 < 40 or c1 - c0 < 40:
        return np.nan, 0
    m = ma[r0:r1, c0:c1] & mb[r0 - dy:r1 - dy, c0 - dx:c1 - dx]
    if m.sum() < 8000:
        return np.nan, int(m.sum())
    x = a[r0:r1, c0:c1][m]
    y = b[r0 - dy:r1 - dy, c0 - dx:c1 - dx][m]
    x, y = x - x.mean(), y - y.mean()
    return float((x * y).sum() / np.sqrt((x * x).sum() * (y * y).sum())), int(m.sum())


def ncc_pair(A, B, R=320):
    """(dy, dx) with content at (r, c) of B = (r + dy, c + dx) of A; coarse 4 px then 1 px."""
    a, ma = A
    b, mb = B
    a2, ma2, b2, mb2 = a[::4, ::4], ma[::4, ::4], b[::4, ::4], mb[::4, ::4]
    res = []
    for dy in range(-R // 4, R // 4 + 1):
        for dx in range(-R // 4, R // 4 + 1):
            H, W = a2.shape
            r0, r1, c0, c1 = max(0, dy), min(H, H + dy), max(0, dx), min(W, W + dx)
            if r1 - r0 < 10 or c1 - c0 < 10:
                continue
            m = ma2[r0:r1, c0:c1] & mb2[r0 - dy:r1 - dy, c0 - dx:c1 - dx]
            if m.sum() < 500:
                continue
            x = a2[r0:r1, c0:c1][m]
            y = b2[r0 - dy:r1 - dy, c0 - dx:c1 - dx][m]
            x, y = x - x.mean(), y - y.mean()
            res.append(((x * y).sum() / np.sqrt((x * x).sum() * (y * y).sum()), dy * 4, dx * 4))
    if not res:
        return None
    res.sort(reverse=True)
    c0_, dy0, dx0 = res[0]
    other = [r for r in res if abs(r[1] - dy0) > 24 or abs(r[2] - dx0) > 24]
    best = (-1, dy0, dx0)
    for dy in range(dy0 - 5, dy0 + 6):
        for dx in range(dx0 - 5, dx0 + 6):
            c, _ = ncc_at(a, ma, b, mb, dy, dx)
            if np.isfinite(c) and c > best[0]:
                best = (c, dy, dx)
    return dict(ncc=best[0], dy=best[1], dx=best[2], next=other[0][0] if other else np.nan)


def radial_profiles(img, cen, R, step_deg=0.25, half=28.0):
    """E_wall (hole->band, inner) and E_edge (band->face, outer) along radial lines."""
    g = gaussian_filter(img, 1.0)
    H, W = img.shape
    t = np.arange(-half, half + 1e-9, 0.25)
    out = []
    for b in np.radians(np.arange(-180, 180, step_deg)):
        u = np.array([np.cos(b), np.sin(b)])
        xy = cen[:, None] + u[:, None] * (R + t)
        if (xy[0] < 2).any() or (xy[0] > W - 3).any() or (xy[1] < 2).any() or (xy[1] > H - 3).any():
            continue
        p = map_coordinates(g, [xy[1], xy[0]], order=1)
        jm = int(np.argmin(np.where(np.abs(t) < 16, p, np.inf)))
        inner, outer = p[t < t[jm] - 6], p[t > t[jm] + 6]
        if len(inner) < 8 or len(outer) < 8:
            continue
        Iface, Ihole, Imin = np.percentile(outer, 70), np.median(inner), p[jm]
        if Iface < 140 or Iface - Imin < 70 or Ihole - Imin < 10:
            continue
        d = np.gradient(gaussian_filter(p, 2.0), 0.25)
        s1 = (t < t[jm]) & (t > t[jm] - 20)  # hole -> band: falling
        s2 = (t > t[jm]) & (t < t[jm] + 20)  # band -> face: rising
        if not s1.any() or not s2.any():
            continue
        j1 = np.where(s1)[0][np.argmin(d[s1])]
        j2 = np.where(s2)[0][np.argmax(d[s2])]

        def peak(j):
            if 0 < j < len(d) - 1:
                a, bb, c = d[j - 1], d[j], d[j + 1]
                den = a - 2 * bb + c
                if den != 0:
                    return t[j] + 0.25 * 0.5 * (a - c) / den
            return t[j]

        r_wall, r_edge = R + peak(j1), R + peak(j2)
        if r_edge - r_wall < 1.5:
            continue
        out.append((b, r_wall, r_edge))
    return np.array(out)


def _groups(names, ok_pairs):
    parent = {n: n for n in names}

    def find(n):
        while parent[n] != n:
            n = parent[n]
        return n

    for p in ok_pairs:
        parent[find(p["a"])] = find(p["b"])
    out = {}
    for n in names:
        out.setdefault(find(n), []).append(n)
    return sorted(out.values(), key=len, reverse=True)


def _contour(img, th, t, R, band=60.0):
    """Canny edge points of a photo in the series frame (turned by th, then shifted by t)."""
    g = cv2.GaussianBlur(img.astype(np.uint8), (5, 5), 0)
    ys, xs = np.nonzero(cv2.Canny(g, 30, 90))
    P = turn_pts(np.c_[xs, ys].astype(float), th) + t
    d = np.linalg.norm(P, axis=1) - R
    m = np.abs(d) < band
    return P[m], d[m]


def _rot(P, th):
    c, s = np.cos(th), np.sin(th)
    return P @ np.array([[c, -s], [s, c]]).T


def _feature_check(imgs, names, rot, T, R, groups):
    """Check only (not applied): the extra turn about the groove centre that best lays each
    group's off-circle edges (land end, chamber-side corner) on the first group's. About 0 when the
    lay
    turns are right; |value| up to a few degrees means the lay turn is off by that much."""
    from scipy.spatial import cKDTree

    idx = {n: k for k, n in enumerate(names)}
    ref = groups[0]
    tree = cKDTree(np.vstack([_contour(imgs[n], rot[n], T[idx[n]], R)[0] for n in ref]))
    out = [dict(status="reference")]
    for g in groups[1:]:
        P, d = map(np.concatenate, zip(*[_contour(imgs[n], rot[n], T[idx[n]], R) for n in g]))
        off = np.abs(d) > 6.0
        ths = np.arange(-10.0, 10.01, 0.25)
        sc = np.array([np.mean(tree.query(_rot(P[off], np.radians(t)))[0] < 2.0) for t in ths])
        i = int(np.argmax(sc))
        out.append(dict(status="check only", extra_turn_best_deg=float(ths[i]), match_best=float(sc[i]),
                        match_at_0=float(sc[np.argmin(np.abs(ths))])))
    return out


def _place(imgs, names, circ, rot, links=()):
    """Texture pairs (+ edge-structure pairs for `links`) + joint circle LS for photos turned by
    rot[n]. Returns T, R, pairs."""
    tex = {n: prep_tex(imgs[n], rot[n]) for n in names}
    pairs = []
    for a, b in links:
        _, c, dy, dx = edge_register(imgs[a], imgs[b], rot[a], rot[b])
        pairs.append(dict(a=a, b=b, ncc=c, dy=dy, dx=dx, next=float("nan"), ok=True, end_link=True, weight=10.0))
    for i in range(len(names)):
        for j in range(i + 1, min(i + 3, len(names))):
            r = ncc_pair(tex[names[i]], tex[names[j]])
            if r is None:
                continue
            r.update(a=names[i], b=names[j])
            r["ok"] = bool(r["ncc"] > 0.25 and r["ncc"] - r["next"] > 0.06)
            pairs.append(r)
    # joint LS in the turned-photo frames: a turned-photo point q of photo k sits at q + T_k in the
    # series frame (circle centre at the origin). Translation of B relative to A from NCC:
    # content at (r,c) of B = (r+dy, c+dx) of A  ->  T_B = T_A + (dx, dy).
    idx = {n: k for k, n in enumerate(names)}
    x0 = []
    for n in names:
        x0 += list(-turn_pts(circ[n][0][None], rot[n])[0])
    R0 = float(np.median([circ[n][1] for n in names]))
    x0 = np.array(x0 + [R0])
    pts = [(idx[n], turn_pts(circ[n][2][:: max(1, len(circ[n][2]) // 400)], rot[n])) for n in names]
    good = [p for p in pairs if p["ok"]]

    def resid(x):
        R = x[-1]
        T = x[:-1].reshape(-1, 2)
        r = []
        for k, P in pts:
            r.append(np.linalg.norm(P + T[k], axis=1) - R)
        for p in good:
            d = T[idx[p["b"]]] - T[idx[p["a"]]] - np.array([p["dx"], p["dy"]])
            r.append(d * p.get("weight", 3.0))  # one NCC pair ~ weight of a few edge points
        return np.concatenate(r)

    sol = least_squares(resid, x0, loss="soft_l1", f_scale=2.0)
    # drop NCC pairs the circle geometry clearly contradicts (> 60 px), solve again
    for _ in range(3):
        T = sol.x[:-1].reshape(-1, 2)
        bad = [p for p in good
               if np.hypot(*(T[idx[p["b"]]] - T[idx[p["a"]]] - np.array([p["dx"], p["dy"]]))) > 60.0]
        if not bad:
            break
        worst = max(bad, key=lambda p: np.hypot(*(T[idx[p["b"]]] - T[idx[p["a"]]] - np.array([p["dx"], p["dy"]]))))
        worst["ok"] = False
        worst["dropped"] = True
        good = [p for p in good if p["ok"]]
        sol = least_squares(resid, sol.x, loss="soft_l1", f_scale=2.0)
    T = sol.x[:-1].reshape(-1, 2)
    for p in pairs:
        pred = T[idx[p["b"]]] - T[idx[p["a"]]]
        p["pred_dx"], p["pred_dy"] = float(pred[0]), float(pred[1])
    return T, float(sol.x[-1]), pairs


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    report = {}
    lays = {n: lay_deg(load(n)) for ns in SERIES.values() for n in ns}
    lay_ref = float(np.median([lays[n][0] for n in SERIES["A"]]))  # series A = reference orientation
    for sname, names in SERIES.items():
        imgs = {n: load(n) for n in names}
        circ = {}
        for n in names:
            cen, R, inl = ransac_circle(edge_points(imgs[n]))
            circ[n] = (cen, R, inl)
        # pass 1, no turn: photos linked by texture at zero relative turn were shot without turning
        # the part in between, so they share one turn = their mean lay turn (one photo's lay is
        # good to about 1.5 deg, which alone breaks texture links). Pass 2 places the turned photos.
        rot = {n: 0.0 for n in names}
        _, _, pairs0 = _place(imgs, names, circ, rot)
        groups0 = _groups(names, [p for p in pairs0 if p["ok"]])
        for g in groups0:
            mean = float(np.mean([wrap90(lay_ref - lays[n][0]) for n in g]))
            for n in g:
                rot[n] = mean
        # same land end seen by two groups: their relative turn from the end shape; the
        # photo-count-weighted mean of their lay turns is kept (the lay still sets the absolute turn)
        links = END_LINKS.get(sname, [])
        end_links = []
        for a, b in links:
            ga = next(g for g in groups0 if a in g)
            gb = next(g for g in groups0 if b in g)
            dth, c, _, _ = edge_register(imgs[a], imgs[b])
            lay_dth = rot[b] - rot[a]
            na, nb = len(ga), len(gb)
            mean = (na * rot[a] + nb * rot[b]) / (na + nb)
            ra = mean - nb * dth / (na + nb)
            for n in ga:
                rot[n] = ra
            for n in gb:
                rot[n] = ra + dth
            end_links.append(dict(a=a, b=b, turn_b_minus_a_deg=dth, ncc=c, lay_turn_b_minus_a_deg=lay_dth,
                                  group_a=ga, group_b=gb))
            print(f"   end link {a} -> {b}: relative turn {dth:+.2f} deg (lay said {lay_dth:+.2f}), ncc {c:.3f}")
        T, R, pairs = _place(imgs, names, circ, rot, links)
        groups = _groups(names, [p for p in pairs if p["ok"]])
        check = _feature_check(imgs, names, rot, T, R, groups)
        idx = {n: k for k, n in enumerate(names)}
        # profiles on the original photo about the circle centre seen in that photo; a radial line
        # at image angle b in the photo lies at b + rot in the series frame (image axes)
        rows = []
        for n in names:
            cen = unturn_pts(-T[idx[n]][None], rot[n])[0]
            for b, rw, re in radial_profiles(imgs[n], cen, R):
                rows.append((idx[n], b, rw, re))
        rows = np.array(rows)
        report[sname] = dict(
            lay_reference_deg=lay_ref,
            end_links=end_links,
            groups=[dict(photos=g, **check[i]) for i, g in enumerate(groups)],
            R_px=R,
            photos={n: dict(T=[float(v) for v in T[idx[n]]], R_own=float(circ[n][1]), lay_deg=lays[n][0],
                            lay_coherence=lays[n][1], own_turn_deg=float(wrap90(lay_ref - lays[n][0])),
                            rot_deg=rot[n]) for n in names},
            pairs=pairs,
            n_profiles=int(len(rows)),
        )
        np.savez(OUT / f"series_{sname}.npz", rows=rows, names=np.array(names), T=T, R=R,
                 rot=np.array([rot[n] for n in names]))
        print(sname, f"R {R:.1f} px", "turns:", {n[:8]: round(rot[n], 2) for n in names})
        for p in pairs:
            print(f"   {p['a']} -> {p['b']}: ncc {p['ncc']:.3f} (next {p['next']:.3f}) {'OK ' if p['ok'] else 'no '}"
                  f" ncc (dx,dy)=({p['dx']},{p['dy']})  solved ({p['pred_dx']:.0f},{p['pred_dy']:.0f})")
        for g in report[sname]["groups"]:
            print("   group", [n[:8] for n in g["photos"]], {k: v for k, v in g.items() if k != "photos"})
    (OUT / "placement.json").write_text(json.dumps(report, indent=1, default=float), encoding="utf-8")



# --------------------------------------------------------------------------------------------
# Maps from the placed photos
# --------------------------------------------------------------------------------------------
def both_lands_mosaic(place, summary):
    """All photos of both series on one groove circle (roller frame, chamber-side opening up).

    Each series is placed about its own fitted circle centre with the same turn reference (A's lay),
    so the two share the centre and the orientation; B is scaled to A's um/px. Overlaps are averaged.
    Red: fitted wall circle; grey ticks inside the hole: drawing land ends."""
    s_ref = summary["A"]["um_px"]
    mats, imgs = [], []
    for sname in SERIES:
        z = np.load(OUT / f"series_{sname}.npz", allow_pickle=True)
        k = summary[sname]["um_px"] / s_ref
        for n, t in zip(list(z["names"]), z["T"]):
            Rm = rmat(place[sname]["photos"][n]["rot_deg"])
            mats.append(k * np.c_[Rm, C0 - Rm @ C0 + t])
            imgs.append(load(n))
    corners = np.array([[0, 0], [639, 0], [639, 479], [0, 479]], float)
    allc = np.vstack([corners @ m[:, :2].T + m[:, 2] for m in mats])
    x0, y0 = np.floor(allc.min(0) - 20)
    x1, y1 = np.ceil(allc.max(0) + 20)
    Wc, Hc = int(x1 - x0), int(y1 - y0)
    acc, wgt = np.zeros((Hc, Wc)), np.zeros((Hc, Wc))
    for img, m in zip(imgs, mats):
        mm = m.copy()
        mm[:, 2] -= (x0, y0)
        acc += cv2.warpAffine(img, mm, (Wc, Hc), flags=cv2.INTER_LINEAR, borderValue=0)
        wgt += cv2.warpAffine(np.ones_like(img), mm, (Wc, Hc), flags=cv2.INTER_LINEAR, borderValue=0)
    mos = np.where(wgt > 0.5, acc / np.maximum(wgt, 1e-9), 255).clip(0, 255).astype(np.uint8)
    mos = cv2.cvtColor(mos, cv2.COLOR_GRAY2BGR)
    c = np.array([-x0, -y0])
    R = summary["A"]["R_wall_px"]
    cv2.circle(mos, tuple(int(round(v)) for v in c), int(round(R)), (60, 60, 255), 1, cv2.LINE_AA)
    for sname in SERIES:
        for e in LAND_ENDS[sname]:
            u = np.array([np.cos(np.radians(e)), -np.sin(np.radians(e))])  # beta y-up -> image y-down
            p0, p1 = c + u * (R - 90), c + u * (R - 15)
            cv2.line(mos, tuple(int(round(v)) for v in p0), tuple(int(round(v)) for v in p1), (120, 120, 120), 2, cv2.LINE_AA)
    cv2.imwrite(str(OUT / "roller_both_lands_mosaic.png"), mos)
    cv2.imwrite(str(OUT / "roller_both_lands_mosaic_half.png"), cv2.resize(mos, None, fx=0.5, fy=0.5, interpolation=cv2.INTER_AREA))

def build_maps():
    import sys as _s

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    _s.path.insert(0, str(ROOT / "src"))
    from mochi.film9.io import point_zone, write_dat

    kr = "Malgun Gothic"
    plt.rcParams.update({"font.family": ["Times New Roman", kr], "mathtext.fontset": "stix",
                         "axes.unicode_minus": False, "font.size": 11, "axes.grid": True,
                         "grid.color": "#dddddd", "grid.linewidth": 0.6})
    place = json.loads((OUT / "placement.json").read_text(encoding="utf-8"))
    zones, summary, series_data = [], {}, {}
    for sname in SERIES:
        z = np.load(OUT / f"series_{sname}.npz", allow_pickle=True)
        rows, names, T = z["rows"], list(z["names"]), z["T"]
        k, b, rw, re = rows[:, 0].astype(int), rows[:, 1], rows[:, 2], rows[:, 3]
        grp = place[sname]["groups"]
        rot_of = {n: place[sname]["photos"][n]["rot_deg"] for n in names}
        rot_k = np.array([rot_of[n] for n in names])[k]
        # image y down -> angle with y up about the groove centre; a photo turned by +th in image
        # axes moves its content to beta - th. Window [-90, 270): chamber-side opening at 90,
        # channel at 270.
        beta = np.degrees(-b) - rot_k
        beta = (beta + 90.0) % 360.0 - 90.0
        R_wall = float(np.median(rw))
        on = np.abs(rw - R_wall) < 4.0  # on the hole circle = on the land
        um_px = R_TRUE_MM * 1e3 / R_wall
        w = (re - rw) * um_px
        # bins of 0.25 deg: median over the photos that see the bin (median per photo first)
        bins = np.arange(np.floor(beta[on].min()), np.ceil(beta[on].max()) + 0.25, 0.25)
        bc, wm, nph, spread = [], [], [], []
        for lo in bins[:-1]:
            m = on & (beta >= lo) & (beta < lo + 0.25)
            if not m.any():
                continue
            per = [np.median(w[m & (k == j)]) for j in np.unique(k[m])]
            bc.append(lo + 0.125)
            wm.append(float(np.median(per)))
            nph.append(len(per))
            spread.append(float(np.ptp(per)) if len(per) > 1 else np.nan)
        bc, wm, nph, spread = map(np.array, (bc, wm, nph, spread))
        land = (float(bc.min()), float(bc.max()))
        # land ends seen? an end = profiles that leave the circle just beyond the covered range
        off_lo = np.sum((~on) & (beta < land[0]) & (beta > land[0] - 6))
        off_hi = np.sum((~on) & (beta > land[1]) & (beta < land[1] + 6))
        series_data[sname] = (bc, wm, nph)
        fig, ax = plt.subplots(figsize=(7.6, 4.4))
        ok = nph >= 2
        ax.plot(bc[~ok], wm[~ok], ".", ms=3, color="#bbbbbb", label="사진 1장")
        ax.plot(bc[ok], wm[ok], ".", ms=3, color="#257de0", label="사진 2장 이상 (사진별 중앙값의 중앙값)")
        for e in LAND_ENDS[sname]:
            ax.axvline(e, color="#888888", ls="--", lw=0.9)
        ax.plot([], [], color="#888888", ls="--", lw=0.9, label="도면 랜드 끝")
        ax.set_xlabel(r"그루브 중심 둘레 각 $\beta$ (°, 챔버 쪽 90°, 반시계 +)", fontfamily=kr)
        ax.set_ylabel("모따기 폭 $w$ (µm)", fontfamily=kr)
        ax.set_ylim(0, max(150, np.nanmax(wm) * 1.15))
        ax.set_title(f"롤러 그루브 모따기 지도, {SIDE[sname]} 랜드 (사진 묶음 {sname}, 덮인 각 {land[1] - land[0]:.1f}°)",
                     fontsize=11, fontfamily=kr)
        ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.16), ncol=3, frameon=False, prop={"family": kr, "size": 9.5})
        fig.savefig(OUT / f"roller_series_{sname}_w_of_beta.png", dpi=200, bbox_inches="tight")
        plt.close(fig)
        zones.append(point_zone(f"series {sname}", [bc, wm, nph, spread]))
        # mosaic with the fitted wall circle; each photo turned with its group about the centre
        imgs = [load(n) for n in names]
        mats = []
        for n, t in zip(names, T):
            Rm = rmat(rot_of[n])
            mats.append(np.c_[Rm, C0 - Rm @ C0 + t])  # photo pixel -> turned -> series frame
        corners = np.array([[0, 0], [639, 0], [0, 479], [639, 479]], float)
        allc = np.vstack([c @ m[:, :2].T + m[:, 2] for m in mats for c in [corners]])
        x0, y0 = np.floor(allc.min(0) - 5)
        x1, y1 = np.ceil(allc.max(0) + 5)
        x0 = min(x0, -R_wall * 0.0)
        Wc, Hc = int(x1 - x0), int(y1 - y0)
        acc = np.zeros((Hc, Wc))
        wgt = np.zeros_like(acc)
        for img, m, n in zip(imgs, mats, names):
            mm = m.copy()
            mm[:, 2] -= (x0, y0)
            acc += cv2.warpAffine(img, mm, (Wc, Hc), flags=cv2.INTER_LINEAR, borderValue=0)
            wgt += cv2.warpAffine(np.ones_like(img), mm, (Wc, Hc), flags=cv2.INTER_NEAREST, borderValue=0)
        mos = np.where(wgt > 0.5, acc / np.maximum(wgt, 1), 255).astype(np.uint8)
        mos = cv2.cvtColor(mos, cv2.COLOR_GRAY2BGR)
        cv2.circle(mos, (int(round(-x0)), int(round(-y0))), int(round(R_wall)), (60, 60, 255), 1)
        for m, n in zip(mats, names):
            c = (corners[[0, 1, 3, 2]] @ m[:, :2].T + m[:, 2] - (x0, y0)).astype(np.int32)
            col = (255, 160, 40)
            cv2.polylines(mos, [c], True, col, 1)
            cv2.putText(mos, f"{n[:8]} ({rot_of[n]:+.1f} deg)", tuple(int(v) for v in c[0] + (6, 18)),
                        cv2.FONT_HERSHEY_SIMPLEX, 0.5, col, 1)
        cv2.imwrite(str(OUT / f"roller_series_{sname}_mosaic.png"), mos[::2, ::2])
        summary[sname] = dict(
            groups=grp,
            side=SIDE[sname], turns_deg={n: rot_of[n] for n in names},
            R_wall_px=R_wall, um_px=um_px, covered_beta_deg=land, covered_span_deg=land[1] - land[0],
            land_drawing_deg=LAND_DEG, land_ends_drawing_deg=LAND_ENDS[sname], off_circle_profiles_beyond_lo=int(off_lo), off_circle_profiles_beyond_hi=int(off_hi),
            w_med_um=float(np.median(wm)), w_p10_p90_um=[float(np.percentile(wm, 10)), float(np.percentile(wm, 90))],
            bins_2plus=float(np.mean(nph >= 2)), photo_spread_med_um=float(np.nanmedian(spread)),
            pairs_used=[(p["a"], p["b"], round(p["ncc"], 3)) for p in place[sname]["pairs"] if p["ok"]],
        )
    both_lands_mosaic(place, summary)
    # both lands on one axis (one plot): one roller frame now that every photo is turned to A's lay
    fig, ax = plt.subplots(figsize=(8.6, 4.4))
    for sname, col in (("A", "#257de0"), ("B", "#d9480f")):
        bc, wm, nph = series_data[sname]
        ax.plot(bc, wm, ".", ms=3, color=col, label=f"{SIDE[sname]} (묶음 {sname})")
        for e in LAND_ENDS[sname]:
            ax.axvline(e, color="#888888", ls="--", lw=0.9)
    ax.plot([], [], color="#888888", ls="--", lw=0.9, label="도면 랜드 끝")
    ax.set_xlim(-90, 270)
    ax.set_xticks(np.arange(-90, 271, 45))
    ax.set_xlabel(r"그루브 중심 둘레 각 $\beta$ (°, 챔버 쪽 90°, 채널 쪽 270°, 반시계 +)", fontfamily=kr)
    ax.set_ylabel("모따기 폭 $w$ (µm)", fontfamily=kr)
    ax.set_ylim(0, 150)
    ax.set_title("롤러 그루브 모따기 지도, 두 랜드", fontsize=11, fontfamily=kr)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.16), ncol=3, frameon=False, prop={"family": kr, "size": 9.5})
    fig.savefig(OUT / "roller_both_lands_w_of_beta.png", dpi=200, bbox_inches="tight")
    plt.close(fig)
    write_dat(OUT / "roller_chamfer_map.dat", ["beta_deg", "w_um", "n_photos", "w_spread_um"], zones,
              title="Roller groove chamfer width around the groove (roller frame: chamber-side opening at 90 deg; A discharge, B suction)")
    (OUT / "roller_summary.json").write_text(json.dumps(summary, indent=1), encoding="utf-8")
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    import sys as _sys
    if "--map" not in _sys.argv:
        main()
    build_maps()
