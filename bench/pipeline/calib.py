"""Scale from the bush itself: suction piece B_S, every frame.

A machined face next to a sub-pixel oil gap does not give a clean step, and the texture puts
gradient extrema everywhere -- so edges are located by **fitting a profile model**, not by
picking a gradient peak. Profiles are averaged along the edge (texture averages out) and fitted
with

    I(x) = A Phi((x1 - x)/sig) + G [Phi((x - x1)/sig) - Phi((x - x2)/sig)] + C Phi((x - x2)/sig)

bush level A, dark gap G of width x2 - x1 >= 0, neighbour level C, blur sig (PSF and pixel
box together); the bush edge is x1.

* flat edge: one profile across the flat, averaged over +-3.5 mm of rows -> x_f
* cylindrical edge: radial profiles about the predicted O_s in 5-deg bins over +-40 deg ->
  one edge point per bin -> circle fit (Kasa) -> centre and radius R_px

s_radius = R_p / R_px is independent of the flat; s_width = W_b / (c_x + R_px - x_f) uses both.
"""

from __future__ import annotations

import numpy as np
from scipy.ndimage import map_coordinates
from scipy.optimize import least_squares
from scipy.special import ndtr

from bench.truth import PIECE, Pose

W_B = 3.980  # mm, measured piece width (R_p - d_f)
R_P = PIECE.piece_outer_radius_m * 1e3
D_F = PIECE.flat_offset_m * 1e3
HALF = 9.0  # px either side of the expected edge
STEP = 0.25  # px


def _model(p: np.ndarray, x: np.ndarray) -> np.ndarray:
    a, g, c, x1, w, sig = p
    x2 = x1 + abs(w)
    sig = abs(sig) + 0.2
    return (
        a * ndtr((x1 - x) / sig)
        + g * (ndtr((x - x1) / sig) - ndtr((x - x2) / sig))
        + c * ndtr((x - x2) / sig)
    )


def edge_fit(x: np.ndarray, prof: np.ndarray, guess: float) -> float | None:
    """Bush edge position x1 (same units as x); the bush is on the low-x side."""

    a0 = float(np.median(prof[x < guess - 2]))
    c0 = float(np.median(prof[x > guess + 3]))
    best = None
    for w0 in (0.5, 1.5, 3.0):
        p0 = [a0, 0.1 * min(a0, c0), c0, guess, w0, 1.0]
        try:
            r = least_squares(
                lambda p: _model(p, x) - prof,
                p0,
                bounds=(
                    [0, 0, 0, guess - 5, 0, 0],
                    [3 * a0 + 1, a0 + 1, 3 * c0 + 1, guess + 5, 8, 6],
                ),
            )
        except ValueError:
            continue
        if best is None or r.cost < best.cost:
            best = r
    return float(best.x[3]) if best is not None and best.success else None


def piece_scale(img: np.ndarray, pose_bs: Pose, cam) -> dict | None:
    s = cam.scale_mm
    col_c, row_c = cam.to_pixel(np.array([pose_bs.tx, pose_bs.ty]))
    f = img.astype(np.float32)
    # flat: the bush lies at +x of its flat, so run the profile towards -x (bush on the low side)
    flat_col = col_c + D_F / s
    rows = np.arange(int(row_c - 3.5 / s), int(row_c + 3.5 / s) + 1)
    rows = rows[(rows > 1) & (rows < f.shape[0] - 2)]
    if len(rows) < 20:  # bush (nearly) out of the frame: rig footage with a short field of view
        return None
    xs = np.arange(-HALF, HALF + 1e-9, STEP)
    cols = flat_col - xs  # x increases away from the bush
    prof = map_coordinates(
        f, [np.repeat(rows, len(cols)), np.tile(cols, len(rows))], order=1
    ).reshape(len(rows), -1)
    # keep rows inside the window (the aperture edge is not a bush edge)
    ok = prof.min(axis=1) > 0.5
    if ok.sum() < 20:
        return None
    e = edge_fit(xs, prof[ok].mean(axis=0), 0.0)
    if e is None:
        return None
    x_f = flat_col - e
    # cylindrical face: radial profiles in angle bins (bush inside the circle = low radius side)
    pts = []
    for b0 in np.arange(-40.0, 40.0, 5.0):
        betas = np.radians(np.arange(b0, b0 + 5.0, 0.25))
        rr = R_P / s + xs
        cc = col_c + np.outer(np.cos(betas), rr)
        ro = row_c - np.outer(np.sin(betas), rr)
        pr = map_coordinates(f, [ro.ravel(), cc.ravel()], order=1).reshape(cc.shape)
        if pr.min() <= 0.5:  # bin touches the window edge
            continue
        edge = edge_fit(xs, pr.mean(axis=0), 0.0)
        if edge is None:
            continue
        b = np.radians(b0 + 2.5)
        pts.append((col_c + (R_P / s + edge) * np.cos(b), row_c - (R_P / s + edge) * np.sin(b)))
    if len(pts) < 6:
        return None
    pts = np.array(pts)
    x, y = pts[:, 0], pts[:, 1]
    sol, *_ = np.linalg.lstsq(np.c_[2 * x, 2 * y, np.ones_like(x)], x**2 + y**2, rcond=None)
    cx, cy = sol[0], sol[1]
    radius = float(np.sqrt(sol[2] + cx**2 + cy**2))
    width_px = cx + radius - x_f
    return {
        "s_width": W_B / width_px,
        "s_radius": R_P / radius,
        "width_px": width_px,
        "radius_px": radius,
    }
