"""Crank angle from the images themselves -- no encoder.

The roller (rotor) is the only body whose position fixes the crank angle: its bore centre O_b
rides the crank pin, O_c = e (sin theta, cos theta), e = 4.500 mm. Two stages:

1. **Silhouette (coarse, every frame on its own).** The open space next to the roller -- the
   two chambers and the groove chamber-side openings, the "roller hole" seen through the window --
   is the darkest thing in the image, and its outline moves 3.6 px per degree of crank angle at
   21.6 um/px. Each frame's dark-pixel mask is compared with the CAD open space at candidate
   angles (all deviations zero) on a sparse grid; a straight line through the frame index
   (median frame-to-frame step, circular median offset) rejects frames a glare spot fooled,
   and each frame is searched again within +-5 deg of that line. Saturated pixels (glare)
   are left out of every comparison rather than counted as bright, so a glare spot only
   removes evidence. This is good to about 1 deg (the dark area does not start exactly at
   the body edges), enough to seed the tracker and the frame-0 registration.
2. **Rotor pose (fine).** After tracking, the measured roller centre gives the angle. The
   track of that centre over a revolution is a circle about the crankshaft centre O; its
   fitted centre is taken as O, which removes the error of a frame-0 registration made at
   the coarse angle. Then:

   * ``frame``    -- every frame on its own, theta = atan2(x_b, y_b) of the measured centre.
     No assumption about the speed, but the roller's own tangential offset (the component of
     e_c along the orbit) becomes crank angle and is reported as zero.
   * ``constant`` -- theta_k = theta_0 + k dtheta over the whole record (constant speed, the
     frame rate fixed), fitted to all measured centres. Keeps e_c whole, but any speed
     ripple of the motor shows up as e_c error of about e x (angle ripple).
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.optimize import least_squares

from bench.render import Camera, label_points
from bench.truth import GEOMETRY, MM, frame_from_dof

ECC_MM = GEOMETRY.eccentricity_m * MM
LIB_STEP_DEG = 0.5
STRIDE_PX = 6  # silhouette grid: every 6th pixel (0.13 mm at 21.6 um/px)
EDGE_MARGIN_MM = 0.3  # stay this far inside the window rim


@dataclass
class SilhouetteLibrary:
    angles_deg: np.ndarray  # (n,)
    rows: np.ndarray  # pixel rows of the grid points
    cols: np.ndarray
    void: np.ndarray  # (n, n_points) bool, CAD open space at each angle


def library(
    cam: Camera, step_deg: float = LIB_STEP_DEG, stride: int = STRIDE_PX
) -> SilhouetteLibrary:
    gx, gy = cam.pixel_centres()
    r_idx, c_idx = np.mgrid[stride // 2 : cam.height : stride, stride // 2 : cam.width : stride]
    x, y = gx[r_idx, c_idx].ravel(), gy[r_idx, c_idx].ravel()
    inside = np.hypot(x - cam.window_x, y - cam.window_y) < cam.window_r - EDGE_MARGIN_MM
    xy = np.c_[x[inside], y[inside]]
    angles = np.arange(0.0, 360.0, step_deg)
    void = np.array(
        [label_points(frame_from_dof(np.radians(a), np.zeros(9)), xy) == -1 for a in angles]
    )
    return SilhouetteLibrary(angles, r_idx.ravel()[inside], c_idx.ravel()[inside], void)


def _otsu(v: np.ndarray) -> float:
    hist, edges = np.histogram(v, bins=128)
    p = hist / max(hist.sum(), 1)
    centres = 0.5 * (edges[1:] + edges[:-1])
    w0 = np.cumsum(p)
    m0 = np.cumsum(p * centres)
    mt = m0[-1]
    between = (mt * w0 - m0) ** 2 / np.maximum(w0 * (1 - w0), 1e-12)
    return float(centres[int(np.argmax(between))])


def _dark(v: np.ndarray, valid: np.ndarray) -> tuple[np.ndarray, float, float]:
    """Dark mask and the two grey levels (open space, bodies) of the valid samples."""

    thr = _otsu(v[valid])
    lo = float(np.median(v[valid & (v < thr)])) if (valid & (v < thr)).any() else 0.0
    hi = float(np.median(v[valid & (v >= thr)]))
    return v < thr, lo, hi


def coarse_angle(
    img: np.ndarray,
    lib: SilhouetteLibrary,
    saturation: float | None = None,
    near_deg: float | None = None,
    half_deg: float = 5.0,
) -> tuple[float, float]:
    """(theta_deg, disagreement fraction) of one frame from its dark open space on the sparse
    grid; ``near_deg`` restricts the search to +-``half_deg`` about a predicted angle."""

    v = img[lib.rows, lib.cols].astype(np.float32)
    sat = saturation if saturation is not None else 0.98 * float(img.max())
    valid = v < sat
    if valid.sum() < 50:
        return float("nan"), 1.0
    dark, _, _ = _dark(v, valid)
    miss = ((lib.void != dark[None, :]) & valid[None, :]).sum(axis=1) / valid.sum()
    if near_deg is not None:
        d = (lib.angles_deg - near_deg + 180.0) % 360.0 - 180.0
        miss = np.where(np.abs(d) <= half_deg, miss, np.inf)
    j = int(np.argmin(miss))
    n = len(miss)
    a, b, c = miss[(j - 1) % n], miss[j], miss[(j + 1) % n]
    den = a - 2 * b + c
    off = 0.5 * (a - c) / den if np.isfinite(den) and den > 0 else 0.0
    step = lib.angles_deg[1] - lib.angles_deg[0]
    return float((lib.angles_deg[j] + np.clip(off, -1, 1) * step) % 360.0), float(b)


def line_through(coarse_deg: np.ndarray) -> np.ndarray:
    """Robust straight line theta = theta_0 + k dtheta through noisy, wrapped angles (deg):
    median frame-to-frame step, circular median offset."""

    th = np.asarray(coarse_deg, float)
    k = np.arange(len(th))
    ok = np.isfinite(th)
    d = (np.diff(th) + 180.0) % 360.0 - 180.0
    step = float(np.nanmedian(d))
    res = np.radians(th[ok] - step * k[ok])
    off = np.degrees(np.arctan2(np.median(np.sin(res)), np.median(np.cos(res))))
    # one refinement: least squares on the frames within 3 deg of the line
    line = off + step * k
    r = (th - line + 180.0) % 360.0 - 180.0
    use = ok & (np.abs(r) < 3.0)
    if use.sum() >= 3:
        a, b = np.polyfit(k[use], line[use] + r[use], 1)
        line = a * k + b
    return line % 360.0


def image_angles(
    images: list[np.ndarray], cam: Camera, saturation: float | None = None
) -> tuple[np.ndarray, np.ndarray]:
    """Crank angle of every frame from the images alone (deg): (silhouette angle searched near
    the line, unconstrained sparse-grid angle). Good to about 1 deg -- a seed, not the answer."""

    lib = library(cam)
    coarse = np.array([coarse_angle(im, lib, saturation)[0] for im in images])
    line = line_through(coarse)
    near = np.array(
        [
            coarse_angle(im, lib, saturation, near_deg=ln)[0]
            for im, ln in zip(images, line, strict=True)
        ]
    )
    return near, coarse


def orbit_centre(rotor_centres_mm: np.ndarray, min_arc_deg: float = 240.0) -> np.ndarray:
    """Centre of the measured roller-centre track (circle fit). The crank pin circles the
    crankshaft centre O, so this is where O sits in the measured frame; a frame-0
    registration made at a slightly wrong angle shows up here as an offset. Zero on a short
    arc. (Also absorbs the cycle mean of e_c, a few um at most.)"""

    c = np.asarray(rotor_centres_mm)
    ang = np.unwrap(np.arctan2(c[:, 0], c[:, 1]))
    if np.degrees(np.ptp(ang)) < min_arc_deg:
        return np.zeros(2)
    x, y = c[:, 0], c[:, 1]
    sol, *_ = np.linalg.lstsq(np.c_[2 * x, 2 * y, np.ones_like(x)], x**2 + y**2, rcond=None)
    return sol[:2]


def frame_angles(rotor_centres_mm: np.ndarray) -> np.ndarray:
    """Per-frame crank angle (rad) from the measured roller centre: O_c = e (sin, cos)."""

    c = np.asarray(rotor_centres_mm)
    return np.mod(np.arctan2(c[:, 0], c[:, 1]), 2 * np.pi)


def constant_speed_angles(rotor_centres_mm: np.ndarray, seed_rad: np.ndarray) -> np.ndarray:
    """theta_k = theta_0 + k dtheta fitted to all measured roller centres (rad)."""

    c = np.asarray(rotor_centres_mm)
    k = np.arange(len(c))
    un = np.unwrap(seed_rad)
    p0 = np.polyfit(k, un, 1)

    def resid(p):
        th = p[0] * k + p[1]
        return np.r_[c[:, 0] - ECC_MM * np.sin(th), c[:, 1] - ECC_MM * np.cos(th)]

    p = least_squares(resid, p0, x_scale=[1e-3, 1e-2], xtol=1e-15, ftol=1e-15).x
    return np.mod(p[0] * k + p[1], 2 * np.pi)
