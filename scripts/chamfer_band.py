"""Chamfer band (dark line between a part's bright end face and the background) in the USB
microscope photos of Component_profile/ -- v2, band-based (2026-11-13).

1. band pixels: black top-hat (closing 31 px minus image) above a threshold, skeletonised;
2. per skeleton point the band normal (PCA of the skeleton within 7 px) and an intensity profile
   (+-30 px, 0.25 px): the face side is the brighter plateau; E_edge = steepest face->band step,
   E_wall = steepest band->background step (sub-pixel parabola), w = |E_wall - E_edge|;
3. acceptance: face plateau >= 150 DN, face - band >= 80 DN, background - band >= 15 DN,
   band minimum between the two steps;
4. points are chained along each skeleton branch; each branch is split into runs where a
   circle fit gives the label 'fillet' (R < 160 px), 'arc_convex' / 'arc_concave' (centre on the
   face / background side, 350 < R < 5000 px) or 'flat'.
"""
from __future__ import annotations
import numpy as np, cv2
from scipy.ndimage import gaussian_filter, map_coordinates
from pathlib import Path

R_PROF = np.arange(-30, 30.01, 0.25)


def circfit(p):
    A = np.c_[2 * p, np.ones(len(p))]
    s = np.linalg.lstsq(A, (p ** 2).sum(1), rcond=None)[0]
    R = np.sqrt(max(s[2] + s[0] ** 2 + s[1] ** 2, 0.0))
    return s[:2], R, np.hypot(*(p - s[:2]).T) - R


def skeleton(mask):
    sk = np.zeros_like(mask)
    img = mask.copy()
    el = cv2.getStructuringElement(cv2.MORPH_CROSS, (3, 3))
    while True:
        er = cv2.erode(img, el)
        op = cv2.dilate(er, el)
        sk |= cv2.subtract(img, op)
        img = er
        if cv2.countNonZero(img) == 0:
            return sk


def _peak(d, j, step=0.25):
    if 0 < j < len(d) - 1:
        a, b, c = d[j - 1], d[j], d[j + 1]
        den = a - 2 * b + c
        if den != 0:
            return R_PROF[j] + step * 0.5 * (a - c) / den
    return R_PROF[j]


def analyse(path, every=3, min_len=40):
    g0 = cv2.imread(str(path), 0).astype(np.float32)
    h, w = g0.shape
    gs = gaussian_filter(g0, 1.0)
    clo = cv2.morphologyEx(gs, cv2.MORPH_CLOSE, cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (41, 41)))
    bth = clo - gs
    band = (bth > 60).astype(np.uint8)
    band = cv2.morphologyEx(band, cv2.MORPH_OPEN, np.ones((2, 2), np.uint8))
    k, lab, st, _ = cv2.connectedComponentsWithStats(band)
    keepm = np.zeros_like(band)
    for i in range(1, k):
        if max(st[i, 2], st[i, 3]) >= min_len:
            keepm[lab == i] = 1
    sk = skeleton(keepm)
    ys, xs = np.nonzero(sk)
    pts = np.c_[xs, ys].astype(float)
    if len(pts) < 10:
        return []
    from scipy.spatial import cKDTree
    tree = cKDTree(pts)
    out = []
    order = np.lexsort((pts[:, 1], pts[:, 0]))
    used = np.zeros(len(pts), bool)
    for i0 in order:
        if used[i0]:
            continue
        nb = tree.query_ball_point(pts[i0], every - 0.5)
        used[nb] = True
        p0 = pts[i0]
        loc = pts[tree.query_ball_point(p0, 7)]
        if len(loc) < 5:
            continue
        c = loc - loc.mean(0)
        evals, evecs = np.linalg.eigh(c.T @ c)
        t = evecs[:, 1]; n = np.array([-t[1], t[0]])
        xy = p0[:, None] + n[:, None] * R_PROF
        if (xy[0] < 1).any() or (xy[0] > w - 2).any() or (xy[1] < 1).any() or (xy[1] > h - 2).any():
            continue
        prof = map_coordinates(gs, [xy[1], xy[0]], order=1)
        jm = np.argmin(prof[(np.abs(R_PROF) < 8)]) + np.where(np.abs(R_PROF) < 8)[0][0]
        rmin = R_PROF[jm]; Imin = prof[jm]
        left = prof[(R_PROF < rmin - 6)]; right = prof[(R_PROF > rmin + 6)]
        if len(left) < 10 or len(right) < 10:
            continue
        Il, Ir = np.percentile(left, 80), np.percentile(right, 80)
        if Il < Ir:  # make +n point from face (left) to background (right)
            n = -n; prof = prof[::-1]; jm = len(R_PROF) - 1 - jm; rmin = R_PROF[jm]; Il, Ir = Ir, Il
        d = np.gradient(gaussian_filter(prof, 2.0), 0.25)
        sel1 = (R_PROF > rmin - 25) & (R_PROF <= rmin)
        j1 = np.where(sel1)[0][np.argmin(d[sel1])]
        sel2 = (R_PROF >= rmin) & (R_PROF < rmin + 25)
        j2 = np.where(sel2)[0][np.argmax(d[sel2])]
        r1, r2 = _peak(d, j1), _peak(d, j2)
        sf = prof[(R_PROF > r1 - 12) & (R_PROF < r1 - 2)]; sb = prof[(R_PROF > r2 + 2) & (R_PROF < r2 + 10)]
        Iface = np.percentile(sf, 70) if (R_PROF < r1 - 12).any() and sf.size else np.nan   # guard: empty window at the profile end
        Ibg = np.median(sb) if (R_PROF > r2 + 10).any() and sb.size else np.nan
        band_min = prof[(R_PROF >= r1) & (R_PROF <= r2)].min() if r2 > r1 else np.nan
        ok = (np.isfinite(Iface) and np.isfinite(Ibg) and Iface >= 150 and Iface - band_min >= 80
              and Ibg - band_min >= 15 and r2 - r1 > 1.0)
        e = p0 + n * r1; wl = p0 + n * r2
        out.append(dict(x=p0[0], y=p0[1], ex=e[0], ey=e[1], wx=wl[0], wy=wl[1], nx=n[0], ny=n[1],
                        w_px=r2 - r1, Iface=Iface, Imin=band_min, Ibg=Ibg, ok=bool(ok)))
    return out


def chain(points, gap=6.0):
    """Order accepted points into chains (greedy nearest neighbour)."""
    P = [p for p in points if p["ok"]]
    if not P:
        return []
    xy = np.array([[p["ex"], p["ey"]] for p in P])
    left = set(range(len(P)))
    chains = []
    while left:
        i = left.pop(); ch = [i]
        for direction in (0, 1):
            cur = i
            while True:
                cand = [j for j in left if np.hypot(*(xy[j] - xy[cur])) < gap]
                if not cand:
                    break
                j = min(cand, key=lambda j: np.hypot(*(xy[j] - xy[cur])))
                left.discard(j)
                (ch.append if direction == 0 else (lambda v: ch.insert(0, v)))(j)
                cur = j
            cur = ch[0] if direction == 0 else cur
            if direction == 0:
                cur = ch[0]
        if len(ch) >= 12:
            chains.append([P[k] for k in ch])
    return chains


def label(chain_pts, win=10):
    e = np.array([[p["ex"], p["ey"]] for p in chain_pts])
    n = np.array([[p["nx"], p["ny"]] for p in chain_pts])
    N = len(e)
    locR = np.full(N, np.inf)
    for i in range(N):
        a, b = max(0, i - win), min(N, i + win + 1)
        if b - a >= 9:
            _, R, _ = circfit(e[a:b]); locR[i] = R
    lab = np.where(locR < 160, "fillet", "line").astype(object)
    runs, cur = [], []
    for i in range(N):
        if lab[i] == "fillet":
            if cur: runs.append(cur); cur = []
        else:
            cur.append(i)
    if cur: runs.append(cur)
    fits = []
    for r in runs:
        if len(r) < 15:
            lab[r] = "short"; continue
        o, R, res = circfit(e[r])
        chord = np.hypot(*(e[r][-1] - e[r][0]))
        sag = R - np.sqrt(max(R ** 2 - (chord / 2) ** 2, 0.0)) if R > chord / 2 else np.inf
        if 350 < R < 5000 and sag > 3:
            side = (o - e[r].mean(0)) @ n[r].mean(0)  # n points face->background
            kind = "arc_convex" if side < 0 else "arc_concave"
        else:
            kind = "flat"
        lab[r] = kind
        fits.append(dict(kind=kind, R_edge_px=float(R), rms_px=float(res.std()), n=len(r), chord_px=float(chord),
                         sag_px=float(sag), idx=r))
    return lab, fits
