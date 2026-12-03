"""[C] Sensor: illumination, disturbances, PSF, motion blur, shot + read noise, quantisation.

Order as in SYNTHETIC_BENCH_SPEC.md [C]; the pixel-aperture integral already happened in
render.py. Camera noise numbers are **assumptions** until measured (spec section 8): full well
16 000 e-, read noise 20 e- rms, mean exposure at ``fill`` of full well.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from scipy.ndimage import gaussian_filter

from bench.render import Camera, Texture, render
from bench.truth import Frame


@dataclass
class Sensor:
    psf_sigma_px: float = 1.0
    full_well: float = 16000.0
    read_noise: float = 20.0
    fill: float = 0.55  # mean scene radiance 1.0 -> this fraction of full well
    bits: int = 8
    shading: float = 0.0  # peak-to-peak relative illumination gradient across the window
    glare_frac: float = 0.0  # saturated fraction of the window area (world-fixed)
    oil_spots: list = field(default_factory=list)  # world (x, y, r_mm, amplitude), not moving
    blur_subframes: int = 1  # sub-frames averaged over the exposure
    noise: bool = True
    gap_albedo: float = 0.04  # oil-filled gap; = body albedo makes boundaries invisible
    void_albedo: float | None = None  # open space (chambers, groove openings); None = gap_albedo


def illumination(cam: Camera, sensor: Sensor) -> np.ndarray:
    gx, gy = cam.pixel_centres()
    u = (gx - cam.window_x) / cam.window_r
    v = (gy - cam.window_y) / cam.window_r
    return (1.0 + 0.5 * sensor.shading * (0.8 * u + 0.6 * v)).astype(np.float32)


def disturbances(img: np.ndarray, cam: Camera, sensor: Sensor) -> np.ndarray:
    gx, gy = cam.pixel_centres()
    out = img.copy()
    for x, y, r, a in sensor.oil_spots:  # oil-film fringes: world-fixed, do not move with bodies
        d = np.hypot(gx - x, gy - y)
        ring = a * np.exp(-((d / r) ** 2)) * np.cos(2 * np.pi * d / (0.25 * r))
        out += ring.astype(np.float32)
    if sensor.glare_frac > 0:  # a saturated disc of the requested window-area fraction
        r = cam.window_r * np.sqrt(sensor.glare_frac)
        cx, cy = (
            cam.window_x - 0.35 * cam.window_r * (1 - np.sqrt(sensor.glare_frac)),
            cam.window_y + 0.2 * cam.window_r * (1 - np.sqrt(sensor.glare_frac)),
        )
        out[np.hypot(gx - cx, gy - cy) < r] = 2.0
    return out


def expose(
    frames: list[Frame],
    cam: Camera,
    textures: dict[str, Texture],
    sensor: Sensor,
    rng: np.random.Generator,
) -> tuple[np.ndarray, np.ndarray]:
    """8/12-bit image of one exposure. ``frames`` = the sub-frame poses over the exposure
    (one frame = no motion blur). Returns (DN image uint16, label image of the middle sub-frame)."""

    acc = None
    lab = None
    for k, fr in enumerate(frames):
        img, lb = render(fr, cam, textures, sensor.gap_albedo, sensor.void_albedo)
        acc = img if acc is None else acc + img
        if k == len(frames) // 2:
            lab = lb
    radiance = acc / len(frames)
    radiance = disturbances(radiance * illumination(cam, sensor), cam, sensor)
    if sensor.psf_sigma_px > 0:
        radiance = gaussian_filter(radiance, sensor.psf_sigma_px)
    electrons = np.clip(radiance, 0, None) * sensor.fill * sensor.full_well
    if sensor.noise:
        electrons = rng.poisson(electrons).astype(np.float32) + rng.normal(
            0, sensor.read_noise, electrons.shape
        ).astype(np.float32)
    levels = 2**sensor.bits - 1
    dn = np.clip(np.round(electrons / sensor.full_well * levels), 0, levels)
    return dn.astype(np.uint16), lab
