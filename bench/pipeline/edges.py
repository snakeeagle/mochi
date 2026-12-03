"""Automatic contours the way they are marked by hand -- setting ``tracker: "edges"``.

The manual contours of the 2700 rpm product-pressure record (bench/manual.py, 2026-10-25) showed
what an edge on the rig footage is: the boundary of a body's bright end face, 0.10 - 0.17 mm
inside the true contour (edge chamfer; the dark band between two bodies is ~0.3 mm wide where
the film is 13 - 28 um). This module finds those boundaries automatically and fits the CAD
outlines to them, each outline inset by the chamfer: the drawing gives every edge as C0.1
(45 deg), i.e. the true contour lies 0.1 mm outside the detected boundary along its normal:

1. vane, every frame (the camera moves: on the 2700 rpm record the vane shifts by 0.26 px SD,
   1 px range, and turns by 0.04 deg SD over 44 frames): both flanks as the dark-gap onset (from
   the dark line beside the flank toward the bright vane, the first crossing of I_dark + 0.3
   (I_face - I_dark); 9-row blocks), two parallel lines with one slope, blocks beyond 3 px
   dropped and refitted. Each frame is rotated by its own vane tilt and gets its own camera x so
   that the vane stays at the same place: the bodies are measured relative to the vane (the
   camera model has no rotation; 0.7 deg tilt is 6 px across the frame). The vertical camera
   motion is not seen by the flanks (y still comes from step 3);
2. scale: the mean visible vane width over the frames and the vane inset, s = (w_v - 2 delta_v)
   / w_visible. The q = 0.3 dark-gap edge sits at the chamfer's inner end: with delta_v = 0.1 mm
   it gave 17.938 um/px on the 2700 rpm record, the same as vane width + groove diameter measured
   at the same image rows (17.939, edge offset cancelled; scripts/scale_vane_groove.py). The
   steepest step used before was ill-defined on the suction flank (two-step brightness);
3. crank angle: each frame's angle within +-15 deg of the constant-speed seed, by the edge
   response of all moving outlines at the model state, then a linear + 3-harmonic fit (the rig
   runs ~15 % slower through compression than through suction; the constant-speed seed was up
   to 16 deg off);
4. poses: per frame and body, the inset CAD outline placed on the edges -- the groove circle
   (rotor, radius R_g + delta_g, centre only; the rotor attitude is the model's) and each bush
   (x, y, phi): a +-6 px grid, then Nelder-Mead.

Crank mode "nominal" (setting ``crank_mode``; for validating the model, nothing from it): the
first frame is crank angle 0 and the angle grows at the nominal speed, theta_k = k 6 rpm / fps
(rpm from the case folder name, fps from the settings); step 3 is replaced by a search of the
groove circle over the whole image (no model position), the bushes start at the measured groove
centre with angle 0 (a bush piece's frame origin), y = 0 is set by putting the midpoint of the
measured groove-centre stroke on the CAD stroke midpoint (phase-free, needs ~ one revolution),
the rotor attitude is the prescribed one and e_c = measured - prescribed groove centre (so e_c
also carries the crank-angle error of the constant-speed assumption; the clearances do not:
groove circle, bushes and vane are all measured).

Edge response D = grad(G_sigma * I) . n, n the outline normal pointing INTO the body: every body
end face is brighter than the dark band around it. Insets are settings (``edge_inset_mm``,
default the drawing's C0.1 = 0.1 mm for every body; the manual best fit was 0.10 / 0.14 / 0.15 /
0.17 mm for vane / groove / suction / discharge bush).

Measured against the manual contours (RMS distance of the hand-marked points from the fitted
outline, median over 44 frames; the manual fit itself is the floor): see R22_CONDITIONS.md §9.4.
"""

from __future__ import annotations

from dataclasses import dataclass, replace

import numpy as np
from scipy.ndimage import gaussian_filter, map_coordinates, rotate
from scipy.optimize import minimize

from bench.truth import GEOMETRY, MM, OUTLINES, Pose, frame_from_dof, groove_centre_mm, model_dof

VANE_MM = GEOMETRY.vane_width_m * MM
R_GROOVE = GEOMETRY.cutout_radius_m * MM
EDGE_SIGMA_PX = 2.0
DEFAULT_INSET_MM = {"vane": 0.10, "groove": 0.10, "suction_bush": 0.10, "discharge_bush": 0.10}
CRANK_HALF_DEG = 15.0
CRANK_STEP_DEG = 0.5
HARMONICS = 3
GRID_PX = 6
LEVEL_MIN_DEG = 0.05
VANE_Q = 0.3  # dark-gap onset level of the vane flanks
VANE_BLOCK = 9  # rows averaged along a flank
VANE_CUT_PX = 3.0  # flank blocks this far from the parallel lines are dropped
VANE_HALF_PX = 16.0  # profile half-length about the guide
VANE_GUIDE_PX = 6.0  # guide = the dark-line column moved this far toward the vane
BUSH_KEY = {"BS": "suction_bush", "BD": "discharge_bush"}
GROOVE_WEAK = 0.5  # groove side arc weaker than this x the record's strong-side median: not seen
GROOVE_SIDE_MIN_FRAMES = 10  # frames with a seen side arc needed to place it for the record


def level(images: list[np.ndarray], tilt_deg) -> list[np.ndarray]:
    """Rotate every frame so the vane is vertical (``tilt_deg``: +: top to the right; one value
    for all frames or one per frame)."""

    tilts = np.broadcast_to(np.asarray(tilt_deg, float), (len(images),))
    return [
        im
        if abs(a) < LEVEL_MIN_DEG
        else np.clip(
            rotate(im.astype(np.float32), a, reshape=False, order=3, mode="nearest"), 0, 255
        ).astype(np.uint8)
        for im, a in zip(images, tilts, strict=True)
    ]


def rotate_points(px: np.ndarray, shape: tuple[int, int], tilt_deg: float) -> np.ndarray:
    """Original-image pixel coordinates -> the levelled image's (for overlays, manual points)."""

    if abs(tilt_deg) < LEVEL_MIN_DEG:
        return px
    h, w = shape
    c = np.array([(w - 1) / 2, (h - 1) / 2])
    a = np.radians(tilt_deg)
    # scipy.ndimage.rotate(img, a) moves the pixel (col, row) to c + R (p - c) with this R
    rot = np.array([[np.cos(a), np.sin(a)], [-np.sin(a), np.cos(a)]])
    return (px - c) @ rot.T + c


@dataclass
class VaneVisible:
    left_px: float
    right_px: float
    width_px: float
    scale_mm: float


@dataclass
class VaneFrame:
    """One frame's vane (original image): visible flank columns at the centre row, tilt."""

    left_px: float
    right_px: float
    width_px: float  # perpendicular to the flanks
    tilt_deg: float  # +: top to the right
    rms_px: float
    kept: float


def _onset(u: np.ndarray, p: np.ndarray, q: float = VANE_Q) -> float:
    """u > 0 into the vane: from the darkest point on the gap side (u in [-8, 0]) toward the
    vane, the first sub-pixel crossing of I_dark + q (I_face - I_dark); I_dark = 20th
    percentile of u in [-8, -1], I_face = median of u >= 9. NaN if none."""

    o = np.argsort(u)
    u, p = u[o], p[o]
    gap = (u <= -1.0) & (u >= -8.0)
    face = u >= 9.0
    if not gap.any() or not face.any():
        return float("nan")
    dark = np.percentile(p[gap], 20)
    lev = dark + q * (np.median(p[face]) - dark)
    i0 = int(np.argmin(np.where((u <= 0) & (u >= -8.0), p, np.inf)))
    above = p[i0:] > lev
    if not above.any() or above[0]:
        return float("nan")
    j = i0 + int(np.argmax(above))
    return float(u[j - 1] + (lev - p[j - 1]) / (p[j] - p[j - 1]) * (u[j] - u[j - 1]))


def vane_frame(img: np.ndarray, dark: tuple[float, float], slope: float) -> VaneFrame:
    """The vane flanks of one frame: dark-gap onset per 9-row block about guides next to the
    dark lines (``dark``: their columns at the centre row, ``slope``: d col / d row), two
    parallel lines (one slope) with blocks beyond 3 px dropped and refitted."""

    h, w = img.shape
    mid = 0.5 * (h - 1)
    rows = np.arange(int(0.05 * h), int(0.95 * h))
    t = np.arange(-VANE_HALF_PX, VANE_HALF_PX + 1e-9, 0.25)
    cols = np.arange(w)
    im = img.astype(float)
    pts = []
    for d0, sgn in ((dark[0], 1.0), (dark[1], -1.0)):  # left flank: vane to the right
        out = []
        for i in range(0, len(rows) - VANE_BLOCK + 1, VANE_BLOCK):
            blk = rows[i : i + VANE_BLOCK]
            rc = float(blk.mean())
            g = d0 + slope * (rc - mid) + sgn * VANE_GUIDE_PX
            p = np.mean([np.interp(g + t, cols, im[r]) for r in blk], axis=0)
            e = _onset(sgn * t, p)
            if np.isfinite(e):
                out.append((g + sgn * e, rc))
        pts.append(np.array(out).reshape(-1, 2))
    keep = [np.ones(len(p), bool) for p in pts]
    for _ in range(50):
        a = np.vstack(
            [
                np.c_[np.full(k.sum(), i == 0), np.full(k.sum(), i == 1), p[k, 1] - mid]
                for i, (p, k) in enumerate(zip(pts, keep, strict=True))
            ]
        ).astype(float)
        y = np.concatenate([p[k, 0] for p, k in zip(pts, keep, strict=True)])
        (al, ar, b), *_ = np.linalg.lstsq(a, y, rcond=None)
        hyp = np.hypot(1.0, b)
        res = [
            (p[:, 0] - c - b * (p[:, 1] - mid)) / hyp for p, c in zip(pts, (al, ar), strict=True)
        ]
        new = [np.abs(r) <= VANE_CUT_PX for r in res]
        if all((n == k).all() for n, k in zip(new, keep, strict=True)):
            break
        keep = new
    rk = np.concatenate([r[k] for r, k in zip(res, keep, strict=True)])
    kept = float(np.concatenate(keep).mean())
    return VaneFrame(
        float(al),
        float(ar),
        float((ar - al) / hyp),
        float(np.degrees(np.arctan(-b))),
        float(np.sqrt(np.mean(rk**2))),
        kept,
    )


def _peak(p: np.ndarray, k: int) -> float:
    if 0 < k < len(p) - 1:
        a, b, c = p[k - 1], p[k], p[k + 1]
        den = a - 2 * b + c
        if den < 0:
            return k + 0.5 * (a - c) / den
    return float(k)


class EdgeImage:
    """Smoothed image gradient; edge response of world points with body-inward normals."""

    def __init__(self, img: np.ndarray, cam):
        f = gaussian_filter(img.astype(np.float32), EDGE_SIGMA_PX)
        self.gy, self.gx = np.gradient(f)
        self.cam = cam
        self.shape = img.shape

    def response(
        self, pts: np.ndarray, normals: np.ndarray, mask_vane: bool = False
    ) -> tuple[float, int]:
        px = self.cam.to_pixel(pts)
        h, w = self.shape
        ok = (px[:, 0] > 3) & (px[:, 0] < w - 4) & (px[:, 1] > 3) & (px[:, 1] < h - 4)
        if mask_vane:  # rotor edge behind the vane is not seen
            ok &= np.abs(pts[:, 0]) > VANE_MM / 2 + 0.15
        if ok.sum() < 20:
            return float("nan"), int(ok.sum())
        c = [px[ok, 1], px[ok, 0]]
        gx = map_coordinates(self.gx, c, order=1)
        gy = map_coordinates(self.gy, c, order=1)
        # world normal (nx, ny) -> image (col, row) direction (nx, -ny)
        d = gx * normals[ok, 0] - gy * normals[ok, 1]
        return float(d.mean()), int(ok.sum())


class EdgeFrames:
    """The frames' EdgeImages, built on access: a gradient pair is 10 MB per 1280 x 1024 frame,
    so a 440-frame record held at once would need ~5 GB. ``cams``: one camera, or one per frame
    (each frame registered on its own vane)."""

    def __init__(self, imgs: list[np.ndarray], cams):
        self.imgs = imgs
        self.cams = cams if isinstance(cams, (list, tuple)) else [cams] * len(imgs)

    def __len__(self) -> int:
        return len(self.imgs)

    def __getitem__(self, k: int) -> EdgeImage:
        return EdgeImage(self.imgs[k], self.cams[k])

    def __iter__(self):
        return (self[k] for k in range(len(self)))


def boundary(
    e: EdgeImage, pts: np.ndarray, normals: np.ndarray, half_px: float = 8.0, min_resp: float = 1.0
) -> np.ndarray:
    """Image-only edge position near each world point: the steepest dark -> bright step along
    the body-inward normal within +-``half_px``. Returns the shift along the normal (mm, +
    inward) per point, NaN where the step is weaker than ``min_resp`` (grey levels / px) or
    sits at the window end (no edge seen)."""

    s = e.cam.scale_mm
    t = np.arange(-half_px, half_px + 1e-9, 0.25)
    q = pts[:, None, :] + t[None, :, None] * s * normals[:, None, :]
    px = e.cam.to_pixel(q.reshape(-1, 2))
    h, w = e.shape
    c = [np.clip(px[:, 1], 0, h - 1), np.clip(px[:, 0], 0, w - 1)]
    gx = map_coordinates(e.gx, c, order=1).reshape(q.shape[:2])
    gy = map_coordinates(e.gy, c, order=1).reshape(q.shape[:2])
    d = gx * normals[:, None, 0] - gy * normals[:, None, 1]
    j = np.argmax(d, axis=1)
    out = np.full(len(pts), np.nan)
    inside = (px[:, 0].reshape(q.shape[:2]).min(1) > 3) & (
        px[:, 0].reshape(q.shape[:2]).max(1) < w - 4
    )
    inside &= (px[:, 1].reshape(q.shape[:2]).min(1) > 3) & (
        px[:, 1].reshape(q.shape[:2]).max(1) < h - 4
    )
    for i in np.flatnonzero(inside & (j > 0) & (j < len(t) - 1)):
        if d[i, j[i]] >= min_resp:
            out[i] = (t[0] + (_peak(d[i], int(j[i]))) * 0.25) * s
    return out


def _outline(poly: np.ndarray, step: float, inset: float) -> tuple[np.ndarray, np.ndarray]:
    seg = []
    for a, b in zip(poly, np.roll(poly, -1, 0), strict=True):
        m = max(1, int(np.hypot(*(b - a)) / step))
        seg.append(a + (b - a) * np.linspace(0, 1, m, endpoint=False)[:, None])
    p = np.vstack(seg)
    t = np.gradient(p, axis=0)
    n = np.c_[t[:, 1], -t[:, 0]]
    n /= np.linalg.norm(n, axis=1, keepdims=True)
    n *= np.sign(np.sum((poly.mean(0) - p) * n, axis=1).mean())
    return p + inset * n, n


def _rot(a: float) -> np.ndarray:
    return np.array([[np.cos(a), -np.sin(a)], [np.sin(a), np.cos(a)]])


class Bodies:
    """Inset outlines (body frame) of the two bushes and the groove circle (rotor material).
    ``shapes`` (bench/pipeline/shapes.py): the measured contours instead of the CAD ones."""

    def __init__(self, inset: dict[str, float], step: float = 0.03, shapes=None):
        if shapes is None:
            polys = {b: OUTLINES[b] for b in ("BS", "BD")}
        else:
            from bench.pipeline import shapes as SH

            polys = {b: SH.bush_outline(shapes, b) for b in ("BS", "BD")}
        self.bush = {b: _outline(polys[b], step, inset[BUSH_KEY[b]]) for b in ("BS", "BD")}
        if shapes is None:
            a = np.arange(0.0, 2 * np.pi, step / R_GROOVE)
            u = np.c_[np.cos(a), np.sin(a)]
            # rotor material is OUTSIDE the groove circle: inward normal = +radial
            self.groove = ((R_GROOVE + inset["groove"]) * u, u)
        else:
            self.groove = SH.groove_points(shapes, inset["groove"], step)
        # the suction side arc faces +x (the suction bush), the discharge one -x
        n = self.groove[1][:, 0]
        self.groove_side = {"BS": n > 0, "BD": n < 0}

    def bush_world(self, b: str, pose: Pose) -> tuple[np.ndarray, np.ndarray]:
        p, n = self.bush[b]
        return pose.to_world(p), n @ _rot(pose.angle).T

    def groove_world(self, centre: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        p, n = self.groove
        return p + centre, n

    def groove_side_world(self, side: str, centre: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        m = self.groove_side[side]
        p, n = self.groove
        return p[m] + centre, n[m]

    def total(self, e: EdgeImage, theta: float) -> float:
        md = model_dof(theta)
        poses = frame_from_dof(theta, md).poses
        vals = [e.response(*self.groove_world(groove_centre_mm(theta, md)), mask_vane=True)[0]]
        vals += [e.response(*self.bush_world(b, poses[b]))[0] for b in ("BS", "BD")]
        vals = [v for v in vals if np.isfinite(v)]
        return float(np.mean(vals)) if vals else 0.0


def crank(edges: EdgeFrames, bodies: Bodies, seed_rad: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Per-frame best angle near the seed, then linear + harmonic smoothing; (theta, raw)."""

    n = len(edges)
    offs = np.arange(-CRANK_HALF_DEG, CRANK_HALF_DEG + 1e-9, CRANK_STEP_DEG)
    raw, weight = np.empty(n), np.empty(n)
    for k, e in enumerate(edges):
        sc = np.array([bodies.total(e, seed_rad[k] + np.radians(o)) for o in offs])
        j = int(np.argmax(sc))
        o = offs[j]
        if 0 < j < len(offs) - 1:
            o += (_peak(sc, j) - j) * CRANK_STEP_DEG
        raw[k] = seed_rad[k] + np.radians(o)
        # sharpness: peak over the median of the scan (flat near the dead centres)
        weight[k] = max(sc[j] - np.median(sc), 1e-6)
    k = np.arange(n, dtype=float)
    phase = np.polyval(np.polyfit(k, np.unwrap(seed_rad), 1), k)
    cols = [np.ones(n), k]
    for h in range(1, HARMONICS + 1):
        cols += [np.sin(h * phase), np.cos(h * phase)]
    basis = np.array(cols).T
    y = np.unwrap(raw)
    keep = np.ones(n, bool)
    for _ in range(4):
        sw = np.sqrt(weight[keep])
        c = np.linalg.lstsq(basis[keep] * sw[:, None], y[keep] * sw, rcond=None)[0]
        r = y - basis @ c
        sd = np.sqrt(np.average(r[keep] ** 2, weights=weight[keep]))
        keep = np.abs(r) < max(3 * sd, np.radians(1.0))
    return basis @ c, raw


def _fit(score, start_px: np.ndarray) -> np.ndarray:
    grid = [
        (dx, dy) for dx in range(-GRID_PX, GRID_PX + 1, 2) for dy in range(-GRID_PX, GRID_PX + 1, 2)
    ]
    best = max(grid, key=lambda g: score(np.r_[g, start_px[2:]]))
    x0 = np.r_[best, start_px[2:]]
    simplex = [x0] + [x0 + np.eye(len(x0))[i] * 0.7 for i in range(len(x0))]
    res = minimize(
        lambda p: -score(p),
        x0,
        method="Nelder-Mead",
        options={"xatol": 0.01, "fatol": 1e-5, "initial_simplex": simplex},
    )
    return res.x


def fit_groove(e: EdgeImage, bodies: Bodies, theta: float) -> np.ndarray:
    """Groove centre (world mm) in one frame, from the model position at ``theta``."""

    s = e.cam.scale_mm
    og0 = groove_centre_mm(theta, model_dof(theta))

    def g_score(p):
        v = e.response(*bodies.groove_world(og0 + p[:2] * np.array([s, -s])), mask_vane=True)[0]
        return v if np.isfinite(v) else -1e9

    return og0 + _fit(g_score, np.zeros(2))[:2] * np.array([s, -s])


def find_groove(e: EdgeImage, bodies: Bodies, x_mm: float, step_px: float = 6.0) -> np.ndarray:
    """Groove centre (world mm) searched over the whole image height near the vane line (no
    model position): coarse grid, then the +-6 px grid and Nelder-Mead of ``_fit``."""

    s = e.cam.scale_mm
    h = e.shape[0]
    y_top = e.cam.y0 + (h / 2 + 100) * s
    ys = np.arange(y_top, y_top - (h + 200) * s, -step_px * s)
    xs = x_mm + np.arange(-18.0, 18.1, 6.0) * s

    def score(c):
        v = e.response(*bodies.groove_world(np.asarray(c, float)), mask_vane=True)[0]
        return v if np.isfinite(v) else -1e9

    best = max(((x, y) for x in xs for y in ys), key=score)
    og0 = np.array(best, float)
    p = _fit(lambda q: score(og0 + q[:2] * np.array([s, -s])), np.zeros(2))
    return og0 + p[:2] * np.array([s, -s])


def _side_score(e: EdgeImage, bodies: Bodies, side: str, centre: np.ndarray) -> float:
    v = e.response(*bodies.groove_side_world(side, centre), mask_vane=True)[0]
    return v if np.isfinite(v) else -1e9


def groove_sides(edges: EdgeFrames, bodies: Bodies, og: np.ndarray) -> tuple[dict, dict]:
    """Per frame and side: each groove side arc placed alone on the edges, started from the
    groove centre ``og`` (world mm) the two arcs together gave. Returns the shift of that arc
    from its place in ``bodies`` (mm, world) and its edge response there."""

    shift = {b: np.zeros((len(og), 2)) for b in ("BS", "BD")}
    resp = {b: np.zeros(len(og)) for b in ("BS", "BD")}
    for k, e in enumerate(edges):
        s = np.array([e.cam.scale_mm, -e.cam.scale_mm])
        for b in ("BS", "BD"):

            def score(q, b=b, e=e, c=og[k], s=s):
                return _side_score(e, bodies, b, c + q[:2] * s)

            p = _fit(score, np.zeros(2))
            shift[b][k] = p[:2] * s
            resp[b][k] = _side_score(e, bodies, b, og[k] + shift[b][k])
    return shift, resp


def side_seen(resp: dict) -> dict:
    """A groove side arc counts as seen in a frame when its response is at least GROOVE_WEAK x
    the record median of the stronger side (brightness-free: a ratio within the record)."""

    ref = float(np.median(np.maximum(resp["BS"], resp["BD"])))
    return {b: resp[b] >= GROOVE_WEAK * ref for b in ("BS", "BD")}


def stroke_mid_y(og: np.ndarray) -> float:
    """World y shift that puts the midpoint of the measured groove-centre stroke on the CAD
    one (prescribed kinematics over a revolution): independent of the crank phase."""

    tg = np.radians(np.arange(0.0, 360.0, 0.5))
    py = np.array([groove_centre_mm(t, np.zeros(9))[1] for t in tg])
    return 0.5 * (py.max() + py.min()) - 0.5 * (og[:, 1].max() + og[:, 1].min())


def groove_crank(og: np.ndarray, theta: np.ndarray) -> tuple[float, np.ndarray]:
    """World y shift of the camera and the crank angle (linear + harmonics) that put the
    measured groove centres on the model path O_h(theta)."""

    from scipy.optimize import least_squares

    tg = np.radians(np.arange(0.0, 360.0001, 0.1))
    tab = np.array([groove_centre_mm(t, model_dof(t)) for t in tg])
    n = len(theta)
    k = np.arange(n, dtype=float)
    phase = np.polyval(np.polyfit(k, np.unwrap(theta), 1), k)
    cols = [np.ones(n), k]
    for h in range(1, HARMONICS + 1):
        cols += [np.sin(h * phase), np.cos(h * phase)]
    basis = np.array(cols).T
    c0 = np.linalg.lstsq(basis, np.unwrap(theta), rcond=None)[0]

    def resid(q):
        t = np.mod(basis @ q[1:], 2 * np.pi)
        return og[:, 1] + q[0] - np.interp(t, tg, tab[:, 1])

    q = least_squares(resid, np.r_[0.0, c0], loss="soft_l1", f_scale=0.03).x
    return float(q[0]), basis @ q[1:]


def fit_frame(
    e: EdgeImage,
    bodies: Bodies,
    theta: float,
    og_start: np.ndarray | None = None,
    sides: tuple[str, ...] = ("BS", "BD"),
) -> tuple[np.ndarray, dict]:
    """9 DOF of one frame (mm, rad) and the edge responses. Default: started from the model
    state (rotor attitude = model). ``og_start`` (crank mode "nominal"): the groove from this
    measured centre, each bush started at the groove centre with angle 0 (a bush piece's frame
    origin is the groove centre; the model's bushes sit within 0.06 mm of it), rotor attitude
    = prescribed; nothing from the model. ``sides``: the groove side arcs the centre is fitted
    to (both by default; an arc not seen in the frame would be pulled onto another edge)."""

    s = e.cam.scale_mm
    md = model_dof(theta) if og_start is None else np.zeros(9)
    poses = frame_from_dof(theta, md).poses
    og_p = groove_centre_mm(theta, md)
    og0 = og_p if og_start is None else np.asarray(og_start, float)

    def g_score(p):
        c = og0 + p[:2] * np.array([s, -s])
        if len(sides) == 1:
            return _side_score(e, bodies, sides[0], c)
        v = e.response(*bodies.groove_world(c), mask_vane=True)[0]
        return v if np.isfinite(v) else -1e9

    pg = _fit(g_score, np.zeros(2))
    og = og0 + pg[:2] * np.array([s, -s])
    stats = {"groove": g_score(pg), "groove_sides": sides}
    for b in ("BS", "BD"):
        stats[f"groove_{b}"] = _side_score(e, bodies, b, og)
    out = {}
    for b in ("BS", "BD"):
        st = poses[b]
        if og_start is not None:  # the bushes ride in the groove
            st = Pose(0.0, float(og[0]), float(og[1]))
        q = bodies.bush[b][0]
        centre = q.mean(0)
        lever = float(np.sqrt(np.mean(np.sum((q - centre) ** 2, axis=1))))
        c0 = st.to_world(centre[None])[0]

        def pose_of(p, st=st, c0=c0, lever=lever):
            da = p[2] * s / lever  # rotation in px of arc at the lever
            t = _rot(da) @ (np.array([st.tx, st.ty]) - c0) + c0 + np.array([p[0], -p[1]]) * s
            return Pose(st.angle + da, float(t[0]), float(t[1]))

        def b_score(p, b=b, pose_of=pose_of):
            v = e.response(*bodies.bush_world(b, pose_of(p)))[0]
            return v if np.isfinite(v) else -1e9

        pb = _fit(b_score, np.zeros(3))
        out[b] = pose_of(pb)
        stats[b] = b_score(pb)
    e_c = md[:2] + (og - og_p)
    dof = np.r_[
        e_c,
        md[2],
        out["BS"].tx,
        out["BS"].ty,
        out["BS"].angle,
        out["BD"].tx,
        out["BD"].ty,
        out["BD"].angle,
    ]
    return dof, stats


@dataclass
class EdgeResult:
    theta: np.ndarray
    theta_raw: np.ndarray
    dof: np.ndarray
    stats: list[dict]
    cam: object  # the mean camera (scale; x at the mean vane position)
    tilt_deg: float  # mean vane tilt
    vane: VaneVisible
    stroke_scale_mm: float | None
    tilts: np.ndarray = None  # per frame (deg)
    side_fit: dict = None  # groove side arcs placed on this record (run(side_fit=True))
    cams: list = None  # per frame, x on that frame's vane
    vane_frames: list = None  # per frame VaneFrame (original image)
    shapes: object = None  # measured part shapes used (bench/pipeline/shapes.py), or None: CAD


def run(
    images: list[np.ndarray],
    cam,
    tilt_deg: float,
    dark: tuple[float, float],
    seed_rad: np.ndarray,
    inset: dict[str, float] | None = None,
    on_frame=None,
    nominal: bool = False,
    shapes=None,
    side_fit: bool = False,
) -> EdgeResult:
    """The chain of the module docstring. ``cam``: the vane registration's camera (y from the
    outline seed, or provisional with ``nominal``); ``tilt_deg`` and ``dark``: the median
    image's vane tilt and flank dark-line columns, the guides for each frame's own vane.
    ``nominal``: crank mode "nominal" -- ``seed_rad`` is the crank angle (frame 0 = 0, constant
    speed) and nothing comes from the model. ``shapes``: measured part shapes
    (bench/pipeline/shapes.py) in place of the CAD outlines. ``side_fit`` (with ``shapes``): the
    groove's two side arcs placed on this record -- each arc alone per frame, the median shift
    over the frames where it is seen (``side_seen``) added to the shape file's centre offset;
    the side radii stay the file's."""

    inset = dict(DEFAULT_INSET_MM, **(inset or {}))
    h, w = images[0].shape
    mid = np.array([(w - 1) / 2, (h - 1) / 2])
    slope = -np.tan(np.radians(tilt_deg))
    vf = [vane_frame(im, dark, slope) for im in images]
    tilts = np.array([v.tilt_deg for v in vf])
    width = float(np.mean([v.width_px for v in vf]))
    scale = (VANE_MM - 2 * inset["vane"]) / width
    imgs = level(images, tilts)
    # the vane centre column of each levelled frame (the rotation is about the image centre)
    centres = [
        float(rotate_points(np.array([[0.5 * (v.left_px + v.right_px), mid[1]]]), (h, w), a)[0, 0])
        for v, a in zip(vf, tilts, strict=True)
    ]
    cams = [replace(cam, scale_mm=scale, x0=-(c - w / 2 + 0.5) * scale) for c in centres]
    bodies = Bodies(inset, shapes=shapes)
    edges = EdgeFrames(imgs, cams)
    if nominal:
        theta = raw = np.asarray(seed_rad, float)
        og = np.array([find_groove(e, bodies, 0.0) for e in edges])
        dy = stroke_mid_y(og)
        og = og + np.array([0.0, dy])
    else:
        theta, raw = crank(edges, bodies, np.asarray(seed_rad, float))
        # the groove centre per frame, then y registration and crank angle together from the
        # groove centre on the model path (as the manual chain): the outline response alone
        # trades a y offset against the angle
        og = np.array([fit_groove(e, bodies, float(t)) for e, t in zip(edges, theta, strict=True)])
        dy, theta = groove_crank(og, theta)
    cams = [replace(c, y0=c.y0 + dy) for c in cams]
    edges = EdgeFrames(imgs, cams)
    side = None
    if side_fit and shapes is not None:
        shift, resp = groove_sides(edges, bodies, og if nominal else og + np.array([0.0, dy]))
        seen = side_seen(resp)
        groove = {b: dict(g) for b, g in shapes.groove.items()}
        side = {"shift": shift, "resp": resp, "seen": seen, "file": shapes.groove, "used": {}}
        for b in ("BS", "BD"):
            n = int(seen[b].sum())
            side["used"][b] = n
            if n >= GROOVE_SIDE_MIN_FRAMES:
                d = np.median(shift[b][seen[b]], axis=0)
                groove[b]["dx"] = float(groove[b]["dx"] + d[0])
                groove[b]["dy"] = float(groove[b]["dy"] + d[1])
        side["groove"] = groove
        shapes = replace(
            shapes, groove=groove, source=shapes.source + "; groove side arcs on this record"
        )
        bodies = Bodies(inset, shapes=shapes)
    dof, stats = [], []
    for k, (e, th) in enumerate(zip(edges, theta, strict=True)):
        sides = ("BS", "BD")
        if side is not None:
            sides = tuple(b for b in ("BS", "BD") if side["seen"][b][k]) or sides
            if len(sides) == 1:  # start from that arc's own place this frame
                og[k] = (
                    og[k]
                    + side["shift"][sides[0]][k]
                    - (
                        np.array([side["groove"][sides[0]]["dx"], side["groove"][sides[0]]["dy"]])
                        - np.array([side["file"][sides[0]]["dx"], side["file"][sides[0]]["dy"]])
                    )
                )
        d, st = fit_frame(e, bodies, float(th), og[k] if nominal else None, sides)
        dof.append(d)
        stats.append(st)
        if on_frame is not None:
            on_frame(k)
    dof = np.array(dof)
    cmean = float(np.mean(centres))
    cam2 = replace(cams[0], x0=-(cmean - w / 2 + 0.5) * scale)
    vv = VaneVisible(cmean - width / 2, cmean + width / 2, width, scale)
    og = np.array([groove_centre_mm(float(t), d) for t, d in zip(theta, dof, strict=True)])
    ty = np.array(
        [
            groove_centre_mm(float(t), np.zeros(9) if nominal else model_dof(float(t)))[1]
            for t in theta
        ]
    )
    stroke = None
    if np.ptp(np.unwrap(theta)) >= 2 * np.pi * 0.95:
        stroke = scale * np.ptp(ty) / np.ptp(og[:, 1]) if np.ptp(og[:, 1]) > 0 else None
    return EdgeResult(
        theta,
        raw,
        dof,
        stats,
        cam2,
        float(tilts.mean()),
        vv,
        stroke,
        tilts,
        side,
        cams,
        vf,
        shapes,
    )


def overlay(out, files, images: list[np.ndarray], r: EdgeResult) -> None:
    """Per frame: the levelled image and the fitted outlines (red, true contours -- the edges
    they were fitted to sit ``inset`` inside): the measured shapes when the run used them, else
    the CAD ones; one PNG per frame and a GIF."""

    from pathlib import Path

    from PIL import Image, ImageDraw, ImageFont

    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    try:
        font = ImageFont.truetype("arial.ttf", 22)
    except OSError:
        font = ImageFont.load_default()
    strip = 34
    vane = OUTLINES["F"]
    if r.shapes is None:
        a = np.linspace(0, 2 * np.pi, 721)
        grooves = [np.c_[np.cos(a), np.sin(a)] * R_GROOVE]
        bush = {b: OUTLINES[b] for b in ("BS", "BD")}
        what = "CAD"
    else:
        from bench.pipeline import shapes as SH

        grooves = []
        for key, (lo, hi) in (("BS", (-0.5, 0.5)), ("BD", (0.5, 1.5))):
            g = r.shapes.groove[key]
            a = np.linspace(lo * np.pi, hi * np.pi, 361)
            grooves.append(np.array([g["dx"], g["dy"]]) + g["R"] * np.c_[np.cos(a), np.sin(a)])
        bush = {b: SH.bush_outline(r.shapes, b) for b in ("BS", "BD")}
        what = "measured shapes"
    gif = []
    for k, img in enumerate(level(images, r.tilts)):
        h, w = img.shape
        canvas = Image.new("RGB", (w, h + strip), "white")
        canvas.paste(Image.fromarray(img).convert("RGB"), (0, strip))
        dr = ImageDraw.Draw(canvas)
        th, d = float(r.theta[k]), r.dof[k]
        og = groove_centre_mm(th, d)
        lines = [(vane, True)] + [(og + g, r.shapes is None) for g in grooves]
        lines += [
            (Pose(d[5], d[3], d[4]).to_world(bush["BS"]), True),
            (Pose(d[8], d[6], d[7]).to_world(bush["BD"]), True),
        ]
        for line, closed in lines:
            px = r.cams[k].to_pixel(np.vstack([line, line[:1]]) if closed else line)
            dr.line([(c, q + strip) for c, q in px], fill=(255, 0, 0), width=1)
        dr.text(
            (8, 5),
            f"frame {k + 1}   crank angle {np.degrees(th) % 360:6.1f} deg   "
            f"(levelled {r.tilts[k]:+.2f} deg; red: {what} fitted to the edges)   "
            f"{Path(files[k]).name}",
            fill="black",
            font=font,
        )
        canvas.save(out / f"fit_{k + 1:03d}.png")
        gif.append(canvas.resize((w // 2, (h + strip) // 2), Image.LANCZOS))
    gif[0].save(out / "fit.gif", save_all=True, append_images=gif[1:], duration=150, loop=0)
