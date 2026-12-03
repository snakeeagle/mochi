"""[B] Scene radiance through the observation window, integrated over each camera pixel.

The spec renders N times finer than the camera and box-averages (SYNTHETIC_BENCH_SPEC.md
[B]-[C].2). Here the same integral is done exactly instead of by sampling:

* every body carries a **body-fixed** texture made of plane waves, so the average of a wave
  over a pixel square is the wave at the pixel centre times ``sinc(kx s/2) sinc(ky s/2)``
  (world-frame wave vector, pixel pitch ``s``) -- sub-pixel truth is exact, not N-quantised;
* body boundaries (where a pixel straddles two bodies or a gap) are supersampled
  ``EDGE_SS x EDGE_SS`` -- the clearances themselves (1-60 um, below a pixel) are rendered as
  the dark oil-filled gap they are, so the bodies' true placement decides the edge pixels.

Camera: pixel (row r, col c) centre sits at world
``x = x0 + (c + 0.5 - W/2) s``, ``y = y0 - (r + 0.5 - H/2) s`` -- image axes along world axes
(the camera looks up from below; its mirror is a fixed relabelling, left out).
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from matplotlib.path import Path as MplPath

from bench.truth import BODIES, OUTLINES, R_CYL, Frame

EDGE_SS = 6  # sub-samples per pixel side on body boundaries
GAP_ALBEDO = 0.04  # oil-filled clearance: almost black
VOID_REACH_MM = 0.05  # gap points within this of a body are clearance, not open space


@dataclass
class Camera:
    scale_mm: float = 0.0216  # mm per pixel (Mini UX50 + lens, 21.6 um/px)
    width: int = 1024
    height: int = 1024
    x0: float = 0.0  # world point at the image centre (mm)
    y0: float = 29.0
    window_r: float = 11.0  # observation window radius (mm), centre (0, 29)
    window_x: float = 0.0
    window_y: float = 29.0

    def pixel_centres(self) -> tuple[np.ndarray, np.ndarray]:
        c = (np.arange(self.width) + 0.5 - self.width / 2) * self.scale_mm + self.x0
        r = self.y0 - (np.arange(self.height) + 0.5 - self.height / 2) * self.scale_mm
        return np.meshgrid(c, r)

    def to_pixel(self, xy: np.ndarray) -> np.ndarray:
        """World mm -> (col, row) float pixel coordinates (pixel centre = integer + 0.5 - 0.5)."""

        col = (xy[..., 0] - self.x0) / self.scale_mm + self.width / 2 - 0.5
        row = (self.y0 - xy[..., 1]) / self.scale_mm + self.height / 2 - 0.5
        return np.stack([col, row], axis=-1)


@dataclass
class Texture:
    """Plane-wave texture of one body: wave vectors (rad/mm, body frame), amplitudes, phases."""

    k: np.ndarray  # (M, 2)
    amp: np.ndarray  # (M,)
    phase: np.ndarray  # (M,)
    albedo: float
    contrast: float


def make_texture(
    rng: np.random.Generator,
    *,
    albedo: float,
    contrast: float,
    lay_deg: float,
    spread_deg: float,
    wl_min_mm: float = 0.045,
    wl_max_mm: float = 0.30,
    modes: int = 64,
) -> Texture:
    """Anisotropic random texture (turning/grinding lay): wavelengths log-uniform in a band,
    directions within +-spread of the lay normal. Normalised to unit RMS before ``contrast``."""

    wl = np.exp(rng.uniform(np.log(wl_min_mm), np.log(wl_max_mm), modes))
    ang = np.radians(lay_deg + 90.0 + rng.uniform(-spread_deg, spread_deg, modes))
    kmag = 2 * np.pi / wl
    k = np.c_[kmag * np.cos(ang), kmag * np.sin(ang)]
    amp = rng.rayleigh(1.0, modes)
    amp /= np.sqrt(0.5 * np.sum(amp**2))
    return Texture(k, amp, rng.uniform(0, 2 * np.pi, modes), albedo, contrast)


def default_textures(
    seed: int = 7,
    contrast: float = 0.18,
    piece_spread: float = 60.0,
    uniform_albedo: float | None = None,
) -> dict[str, Texture]:
    """Baseline textures. ``piece_spread`` (deg) is the half-range of wave directions about the
    lay normal on the bush pieces: 90 = isotropic, 15 = strongly one-directional turning marks,
    which leaves displacement along the lay undetermined (aperture problem)."""

    rng = np.random.default_rng(seed)
    spec = {  # albedo, lay direction, spread: ground faces near-isotropic, pieces turned
        "H": (0.50, 0.0, 90.0),
        "F": (0.40, 90.0, 60.0),
        "C": (0.58, 30.0, 70.0),
        "BS": (0.72, 0.0, piece_spread),
        "BD": (0.72, 0.0, piece_spread),
    }
    # uniform_albedo: every body equally bright (the expected look of the real parts --
    # DRAFT_REVIEW_v3 p.29); only the texture tells the bodies apart
    return {
        b: make_texture(
            rng, albedo=uniform_albedo or a, contrast=contrast, lay_deg=lay, spread_deg=sp
        )
        for b, (a, lay, sp) in spec.items()
    }


def _inside(body: str, frame: Frame, xy: np.ndarray) -> np.ndarray:
    if body == "H":
        return np.hypot(xy[:, 0], xy[:, 1]) > R_CYL
    q = frame.poses[body].to_body(xy) if body != "F" else xy
    return MplPath(OUTLINES[body]).contains_points(q)


def label_points(frame: Frame, xy: np.ndarray) -> np.ndarray:
    """Body index (0..4 in BODIES order) at each world point, -1 = gap. Pieces win overlaps
    (penetration of a fraction of a micron is possible in contact), then vane, rotor, housing."""

    lab = np.full(len(xy), -1, dtype=np.int8)
    for body in ("H", "C", "F", "BS", "BD"):
        lab[_inside(body, frame, xy)] = BODIES.index(body)
    return lab


def _texture_at(tex: Texture, pose_angle: float, q: np.ndarray, scale: float) -> np.ndarray:
    """Pixel-averaged texture at body points q: plane waves times the pixel-box sinc."""

    c, s = np.cos(pose_angle), np.sin(pose_angle)
    kw = tex.k @ np.array([[c, s], [-s, c]])  # body-frame wave vectors rotated into world
    box = np.sinc(kw[:, 0] * scale / (2 * np.pi)) * np.sinc(kw[:, 1] * scale / (2 * np.pi))
    w = (tex.amp * box).astype(np.float32)
    out = np.empty(len(q), dtype=np.float32)
    for a in range(0, len(q), 150_000):
        ph = q[a : a + 150_000].astype(np.float32) @ tex.k.T.astype(np.float32) + tex.phase.astype(
            np.float32
        )
        out[a : a + 150_000] = np.cos(ph) @ w
    return tex.albedo * (1.0 + tex.contrast * out)


def _void(frame: Frame, xy: np.ndarray, reach: float = VOID_REACH_MM) -> np.ndarray:
    """Gap points with no body within ``reach`` in any of 8 directions: open space (chambers,
    groove chamber-side openings), as opposed to the micron clearances between touching bodies."""

    near = np.zeros(len(xy), dtype=bool)
    for a in np.arange(8) * np.pi / 4:
        near |= label_points(frame, xy + reach * np.array([np.cos(a), np.sin(a)])) >= 0
    return ~near


def _gap_value(frame: Frame, xy: np.ndarray, gap_albedo: float, void_albedo: float | None):
    if void_albedo is None or void_albedo == gap_albedo:
        return np.full(len(xy), gap_albedo, dtype=np.float32)
    return np.where(_void(frame, xy), void_albedo, gap_albedo).astype(np.float32)


def render(
    frame: Frame,
    cam: Camera,
    textures: dict[str, Texture],
    gap_albedo: float = GAP_ALBEDO,
    void_albedo: float | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """Radiance image (float32, 0..1) and the pixel-centre label image (truth segmentation).

    ``gap_albedo`` is the clearance between bodies; ``void_albedo`` (default: the same) is the
    open space farther than ``VOID_REACH_MM`` from every body."""

    gx, gy = cam.pixel_centres()
    xy = np.c_[gx.ravel(), gy.ravel()]
    inwin = (
        np.hypot(xy[:, 0] - cam.window_x, xy[:, 1] - cam.window_y)
        <= cam.window_r + 2 * cam.scale_mm
    )
    lab = np.full(len(xy), -2, dtype=np.int8)  # -2 = outside the window
    lab[inwin] = label_points(frame, xy[inwin])
    img = np.zeros(len(xy), dtype=np.float32)
    for bi, body in enumerate(BODIES):
        sel = lab == bi
        if not sel.any():
            continue
        pose = frame.poses[body]
        img[sel] = _texture_at(textures[body], pose.angle, pose.to_body(xy[sel]), cam.scale_mm)
    gap = lab == -1
    img[gap] = _gap_value(frame, xy[gap], gap_albedo, void_albedo)
    img = img.reshape(gx.shape)
    lab2 = lab.reshape(gx.shape)
    # boundary pixels: supersample the labels (texture value of each body at the pixel centre)
    edge = np.zeros_like(lab2, dtype=bool)
    for axis in (0, 1):
        d = np.diff(lab2, axis=axis) != 0
        if axis == 0:
            edge[:-1] |= d
            edge[1:] |= d
        else:
            edge[:, :-1] |= d
            edge[:, 1:] |= d
    edge &= lab2 != -2
    rows, cols = np.nonzero(edge)
    if len(rows):
        n = EDGE_SS
        off = (np.arange(n) + 0.5) / n - 0.5
        ox, oy = np.meshgrid(off, off)
        sub = np.c_[
            (gx[rows, cols][:, None] + ox.ravel()[None, :] * cam.scale_mm).ravel(),
            (gy[rows, cols][:, None] - oy.ravel()[None, :] * cam.scale_mm).ravel(),
        ]
        sl = label_points(frame, sub).reshape(len(rows), n * n)
        centre = np.c_[gx[rows, cols], gy[rows, cols]]
        val = np.zeros(len(rows), dtype=np.float32)
        for bi, body in enumerate(BODIES):
            frac = (sl == bi).mean(axis=1)
            has = frac > 0
            if not has.any():
                continue
            pose = frame.poses[body]
            v = _texture_at(textures[body], pose.angle, pose.to_body(centre[has]), cam.scale_mm)
            val[has] += frac[has] * v
        gv = np.zeros(sl.shape, dtype=np.float32)
        sg = (sl == -1).ravel()
        if sg.any():
            gv.ravel()[sg] = _gap_value(frame, sub[sg], gap_albedo, void_albedo)
        val += gv.mean(axis=1)
        img[rows, cols] = val
    # observation window: hard aperture, anti-aliased by its sub-pixel distance
    rr = np.hypot(gx - cam.window_x, gy - cam.window_y)
    cover = np.clip((cam.window_r - rr) / cam.scale_mm + 0.5, 0.0, 1.0)
    return (img * cover).astype(np.float32), lab2
