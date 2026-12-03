"""Camera registration and crank-angle seed from the vane and the moving outlines -- for rig
footage where the open space is not dark and the observation window is larger than the frame
(first rig record, 4800 rpm, 2500 frame/s, 2026-10-23), so neither the window rim
(bench.field.find_window) nor the dark-silhouette seed (crank.py) works.

1. **Vane -> scale and x.** The vane is fixed (integral with the cylinder, body ``F``) and
   crosses the whole frame. Its two flanks show as dark lines (the vane / bush-flat interface)
   in the temporal median image. Their distance is the vane width w_v = 7.998 mm, so
   s = w_v / (col_right - col_left) mm/px, and their midline is world x = 0. A tilt of the
   midline is reported: the camera model has no image rotation.
2. **Moving outlines -> y, crank angle.** The rotor and the two bush pieces (CAD outlines at
   the model state of the case speed) are drawn into each frame's gradient magnitude. The
   frame rate f_s and the case speed n fix the step, dtheta = 6 n / f_s deg/frame, so the whole
   record is one line theta_k = theta_0 + sigma k (1 + delta) dtheta with the start angle
   theta_0, the direction sigma = +-1, a speed correction delta (motor slip, |delta| <= 6 %)
   and the image row of world y = 0 as the only unknowns: a coarse table search over every
   frame subset, a joint refinement, then each frame alone within +-3 deg of the line (speed
   ripple). sigma = -1 means the image is the mirror of the CAD view (flip_left_right).
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.ndimage import gaussian_filter, gaussian_filter1d, map_coordinates
from scipy.optimize import minimize

from bench.truth import GEOMETRY, MM, OUTLINES, frame_from_dof, model_dof

VANE_MM = GEOMETRY.vane_width_m * MM
MOVING = ("C", "BS", "BD")
NEAR_VANE_MM = 0.4  # outline points this close to the vane flanks are left out (static edge)
SPEED_TOL = 0.06  # |delta| searched
COARSE_STEP_DEG = 2.0
COARSE_FRAMES = 40
LOCAL_HALF_DEG = 3.0


@dataclass
class VaneEdges:
    left_px: float  # flank columns at the middle row
    right_px: float
    centre_px: float
    scale_mm: float  # mm per pixel
    tilt_deg: float  # midline tilt (+: top to the right)
    rows: int  # row bands that gave both flanks


@dataclass
class OutlineFit:
    theta_deg: np.ndarray  # per frame, unwrapped (deg)
    theta0_deg: float
    direction: int  # +1 as the CAD view, -1 mirrored
    speed_factor: float  # 1 + delta
    row_y0_px: float  # image row of world y = 0
    score: float  # mean normalised gradient on the outlines (1 = image median)
    score_mirror: float  # best score with the other direction


def _sub(p: np.ndarray, k: int) -> float:
    a, b, c = p[k - 1], p[k], p[k + 1]
    den = a - 2 * b + c
    return k + (0.5 * (a - c) / den if den > 0 else 0.0)


def vane_edges(median: np.ndarray, scale_guess_mm: float, bands: int = 8) -> VaneEdges:
    """The two vane flanks in the temporal median image: per row band the pair of dark lines
    whose distance is the vane width within +-35 % of the data-sheet scale; a straight line
    through each flank's band positions."""

    h, w = median.shape
    lo, hi = VANE_MM / scale_guess_mm * 0.65, VANE_MM / scale_guess_mm * 1.35
    edges = np.linspace(int(0.05 * h), int(0.95 * h), bands + 1).astype(int)
    rows, left, right = [], [], []
    for a, b in zip(edges[:-1], edges[1:], strict=True):
        p = gaussian_filter1d(median[a:b].mean(0), 1.0)
        depth = gaussian_filter1d(p, 15.0) - p
        cand = [i for i in range(4, w - 4) if p[i] == p[i - 4 : i + 5].min() and depth[i] > 2.0]
        best = None
        for i in cand:
            for j in cand:
                if lo < j - i < hi:
                    inner = p[i + 4 : j - 3].mean()  # the vane is brighter than its flank lines
                    sc = min(depth[i], depth[j]) + 0.1 * (inner - max(p[i], p[j]))
                    if best is None or sc > best[0]:
                        best = (sc, i, j)
        if best is not None:
            rows.append(0.5 * (a + b))
            left.append(_sub(p, best[1]))
            right.append(_sub(p, best[2]))
    if len(rows) < 3:
        raise ValueError("vane flanks not found in the median image")
    rows, left, right = np.array(rows), np.array(left), np.array(right)
    # robust: drop bands whose width is off the median by more than 2 %
    width = right - left
    ok = np.abs(width / np.median(width) - 1) < 0.02
    rows, left, right = rows[ok], left[ok], right[ok]
    mid = 0.5 * (h - 1)
    bl = np.polyfit(rows, left, 1)
    br = np.polyfit(rows, right, 1)
    cl, cr = np.polyval(bl, mid), np.polyval(br, mid)
    tilt = np.degrees(np.arctan(-(bl[0] + br[0]) / 2))  # rows grow downwards
    return VaneEdges(cl, cr, 0.5 * (cl + cr), VANE_MM / (cr - cl), float(tilt), int(ok.sum()))


def _resample(p: np.ndarray, ds: float) -> np.ndarray:
    seg = np.diff(p, axis=0)
    s = np.r_[0.0, np.cumsum(np.hypot(*seg.T))]
    keep = np.r_[True, np.diff(s) > 0]
    t = np.arange(0.0, s[keep][-1], ds)
    return np.c_[np.interp(t, s[keep], p[keep, 0]), np.interp(t, s[keep], p[keep, 1])]


_BODY = {b: _resample(OUTLINES[b], 0.06) for b in MOVING}


def outline_points(theta_rad: float) -> np.ndarray:
    """World points (mm) on the rotor and bush outlines at the model state, off the vane."""

    fr = frame_from_dof(theta_rad, model_dof(theta_rad))
    pts = np.vstack([fr.poses[b].to_world(_BODY[b]) for b in MOVING])
    return pts[np.abs(pts[:, 0]) > VANE_MM / 2 + NEAR_VANE_MM]


def gradient(img: np.ndarray) -> np.ndarray:
    """Gradient magnitude at half resolution, normalised by its median."""

    g = np.hypot(*np.gradient(gaussian_filter(img[::2, ::2].astype(np.float32), 1.0)))
    return g / max(float(np.median(g)), 1e-6)


def _score(g: np.ndarray, pts: np.ndarray, col_x0: float, row_y0: float, s: float) -> float:
    col = (pts[:, 0] / s + col_x0) / 2
    row = (row_y0 - pts[:, 1] / s) / 2
    h, w = g.shape
    ok = (row > 1) & (row < h - 2) & (col > 1) & (col < w - 2)
    if ok.sum() < 30:
        return 0.0
    return float(map_coordinates(g, np.vstack([row[ok], col[ok]]), order=1).mean())


def fit_outlines(
    images: list[np.ndarray], vane: VaneEdges, step_deg: float, row_guess_px: float
) -> OutlineFit:
    """theta_0, direction, speed factor and the row of world y = 0 (see the module doc)."""

    n = len(images)
    s, cx = vane.scale_mm, vane.centre_px
    ks = np.unique(np.linspace(0, n - 1, min(COARSE_FRAMES, n)).round().astype(int))
    grads = {int(k): gradient(images[k]) for k in ks}
    angles = np.arange(0.0, 360.0, COARSE_STEP_DEG)
    lib = [outline_points(np.radians(a)) for a in angles]
    h = images[0].shape[0]
    span = 0.5 * (h + 2 * GEOMETRY.eccentricity_m * MM / s)
    rows = np.arange(row_guess_px - span, row_guess_px + span, 4.0)
    tab = np.zeros((len(ks), len(angles), len(rows)), np.float32)
    for a, pts in enumerate(lib):
        for r, ry in enumerate(rows):
            for i, k in enumerate(ks):
                tab[i, a, r] = _score(grads[int(k)], pts, cx, ry, s)
    best = {+1: (-1.0,), -1: (-1.0,)}
    for d in (+1, -1):
        for f in np.arange(1 - SPEED_TOL, 1 + SPEED_TOL + 1e-9, 0.005):
            for a0 in angles:
                idx = np.round((a0 + d * f * step_deg * ks) / COARSE_STEP_DEG).astype(int)
                tot = tab[np.arange(len(ks)), idx % len(angles), :].mean(0)
                r = int(np.argmax(tot))
                if tot[r] > best[d][0]:
                    best[d] = (float(tot[r]), a0, f, rows[r])
    d = +1 if best[+1][0] >= best[-1][0] else -1
    _, a0, f, ry = best[d]

    def cost(p):
        th0, ff, rr = p
        return -np.mean(
            [
                _score(
                    grads[int(k)],
                    outline_points(np.radians(th0 + d * ff * step_deg * k)),
                    cx,
                    rr,
                    s,
                )
                for k in ks
            ]
        )

    res = minimize(
        cost,
        [a0, f, ry],
        method="Nelder-Mead",
        options={
            "xatol": 1e-4,
            "fatol": 1e-5,
            "initial_simplex": [
                [a0, f, ry],
                [a0 + 1.0, f, ry],
                [a0, f + 0.002, ry],
                [a0, f, ry + 3.0],
            ],
        },
    )
    a0, f, ry = (float(v) for v in res.x)
    # each frame alone near the line (speed ripple), 0.1 deg grid then a parabola
    line = a0 + d * f * step_deg * np.arange(n)
    local = np.arange(-LOCAL_HALF_DEG, LOCAL_HALF_DEG + 1e-9, 0.1)
    theta = np.empty(n)
    scores = np.empty(n)
    for k in range(n):
        g = grads[k] if k in grads else gradient(images[k])
        sc = np.array(
            [_score(g, outline_points(np.radians(line[k] + o)), cx, ry, s) for o in local]
        )
        j = int(np.argmax(sc))
        off = local[j]
        if 0 < j < len(local) - 1:
            off += (_sub(sc * -1.0, j) - j) * 0.1
        theta[k], scores[k] = line[k] + off, sc[j]
    return OutlineFit(theta, a0 % 360.0, d, f, ry, float(scores.mean()), best[-d][0])


# --- 3. per-frame poses of the rotor and the two bush pieces from their outlines -------------
#
# On the rig footage every body boundary shows as a dark line a few pixels wide (the film
# itself is sub-pixel; the line is the edge rounding / chamfer of the two faces). Each moving
# body is placed so that its CAD outline runs along the bottom of those valleys: the valley
# response V = G_s2 * I - G_s1 * I (difference of Gaussians, s1 = 1.2 px, s2 = 5 px) is largest
# on a dark line narrower than s2, and its maximum sits on the line centre (the gradient
# magnitude would lock onto either flank). Body by body, the pose (x, y, phi) starts from the
# model state at the measured crank angle: a +-3 px grid in x and y, then Nelder-Mead to
# 0.01 px. The poses are absolute (CAD against image), not anchored to a frame-0 model state.
#
# NOT USED FOR THE CLEARANCES (tried 2026-10-23 on the 4800 rpm record): both faces of every film
# lie on ONE dark line (curved c_c = 28.5 um = 1.6 px, flat c_f = 13 um = 0.7 px), so fitting the
# bush and the groove to it cannot separate them -- the clearance comes back as the design value
# plus fit error (measured -136 ... +162 um). The rotor fit is also ill-conditioned (its visible
# outline is mostly arcs of a body whose centre is far away: rotation ~ translation, ~0.7 mm
# off, repeatably). Used for what it is good at: bench/pipeline/dense.py checks each piece's
# texture pose against it and restarts the texture fit from it when they disagree by > 3 px.

VALLEY_SIGMAS = (1.2, 5.0)
POSE_GRID_PX = 3
FIT_DS_MM = 0.03


def valley(img: np.ndarray) -> np.ndarray:
    f = img.astype(np.float32)
    return gaussian_filter(f, VALLEY_SIGMAS[1]) - gaussian_filter(f, VALLEY_SIGMAS[0])


_FIT_BODY = {b: _resample(OUTLINES[b], FIT_DS_MM) for b in MOVING}


def _visible(b: str, world: np.ndarray, px: np.ndarray, shape: tuple[int, int]) -> np.ndarray:
    h, w = shape
    ok = (px[:, 0] > 4) & (px[:, 0] < w - 5) & (px[:, 1] > 4) & (px[:, 1] < h - 5)
    if b == "C":  # the rotor outline crossing the vane is not seen (the vane is in front)
        ok &= np.abs(world[:, 0]) > VANE_MM / 2 + 0.15
    return ok


def fit_pose(v: np.ndarray, cam, b: str, start) -> tuple[object, float, int]:
    """(pose, mean valley response on the outline, points used) of body ``b`` in one frame."""

    from bench.truth import Pose

    body = _FIT_BODY[b]
    w0 = start.to_world(body)
    vis = _visible(b, w0, cam.to_pixel(w0), v.shape)
    if vis.sum() < 30:
        return start, float("nan"), int(vis.sum())
    q = body[vis]
    centre = q.mean(axis=0)
    lever = float(np.sqrt(np.mean(np.sum((q - centre) ** 2, axis=1))))
    s = cam.scale_mm

    def pose_of(p):
        # translation in px; rotation in px of arc at the lever arm, about the visible centroid
        da = p[2] * s / lever
        c0 = start.to_world(centre[None])[0]
        rot = np.array([[np.cos(da), -np.sin(da)], [np.sin(da), np.cos(da)]])
        t = np.array([start.tx, start.ty]) - c0
        t = rot @ t + c0 + np.array([p[0], p[1]]) * s
        return Pose(start.angle + da, float(t[0]), float(t[1]))

    def score(p):
        px = cam.to_pixel(pose_of(p).to_world(q))
        return float(map_coordinates(v, [px[:, 1], px[:, 0]], order=1).mean())

    grid = [
        (dx, dy)
        for dx in range(-POSE_GRID_PX, POSE_GRID_PX + 1)
        for dy in range(-POSE_GRID_PX, POSE_GRID_PX + 1)
    ]
    dx, dy = max(grid, key=lambda g: score([g[0], g[1], 0.0]))
    res = minimize(
        lambda p: -score(p),
        [dx, dy, 0.0],
        method="Nelder-Mead",
        options={
            "xatol": 0.01,
            "fatol": 1e-6,
            "initial_simplex": [
                [dx, dy, 0.0],
                [dx + 0.5, dy, 0.0],
                [dx, dy + 0.5, 0.0],
                [dx, dy, 0.5],
            ],
        },
    )
    return pose_of(res.x), -float(res.fun), int(vis.sum())


def fit_poses(images: list[np.ndarray], cam, theta_rad: np.ndarray, on_frame=None):
    """Poses (true-scale world, mm) of every body per frame and the fit statistics."""

    from bench.truth import Pose

    poses, stats = [], []
    for k, (img, th) in enumerate(zip(images, theta_rad, strict=True)):
        v = valley(img)
        start = frame_from_dof(float(th), model_dof(float(th))).poses
        pk = {"H": Pose(0.0, 0.0, 0.0), "F": Pose(0.0, 0.0, 0.0)}
        sk = {}
        for b in MOVING:
            pk[b], sc, npts = fit_pose(v, cam, b, start[b])
            sk[b] = {"score": sc, "points": npts}
        poses.append(pk)
        stats.append(sk)
        if on_frame is not None:
            on_frame(k)
    return poses, stats
