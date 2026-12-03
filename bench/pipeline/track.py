"""Patch tracking: warped reference template vs current image, sub-pixel by upsampled DFT.

For each patch the reference is the patch's **anchor frame**, warped into the current frame
with the body's predicted pose (cubic interpolation), so large motions (the rotor and pieces
travel 9 mm and the rotor swings +-10 deg) leave only a small residual shift to measure.
Shading is removed with a high-pass (image minus a Gaussian-blurred copy) before matching.
The residual shift comes from the cross-power spectrum peak refined by the matrix-multiply DFT
of Guizar-Sicairos et al. (Opt. Lett. 33, 2008) with ``UPSAMPLE`` sub-divisions per pixel.
"""

from __future__ import annotations

import numpy as np
from scipy.ndimage import gaussian_filter, map_coordinates

UPSAMPLE = 100
HIGHPASS_SIGMA = 6.0


def highpass(img: np.ndarray) -> np.ndarray:
    f = img.astype(np.float32)
    return f - gaussian_filter(f, HIGHPASS_SIGMA)


def _upsampled_dft(
    data: np.ndarray, region: int, factor: int, offsets: tuple[float, float]
) -> np.ndarray:
    ny, nx = data.shape
    ky = np.fft.ifftshift(np.arange(ny)) - ny // 2
    kx = np.fft.ifftshift(np.arange(nx)) - nx // 2
    ry = np.arange(region) - offsets[0]
    rx = np.arange(region) - offsets[1]
    ker_y = np.exp((-2j * np.pi / (ny * factor)) * np.outer(ry, ky))
    ker_x = np.exp((-2j * np.pi / (nx * factor)) * np.outer(kx, rx))
    return ker_y @ data @ ker_x


def shift_between(
    ref: np.ndarray, cur: np.ndarray, window: np.ndarray
) -> tuple[float, float, float]:
    """(dy, dx, zncc) with cur(x) ~ ref(x - d). Inputs already high-passed, same shape."""

    a = (ref - ref.mean()) * window
    b = (cur - cur.mean()) * window
    fa, fb = np.fft.fft2(a), np.fft.fft2(b)
    cross = fb * np.conj(fa)
    corr = np.fft.ifft2(cross).real
    ny, nx = corr.shape
    py, px = np.unravel_index(np.argmax(corr), corr.shape)
    shift = np.array([py if py <= ny // 2 else py - ny, px if px <= nx // 2 else px - nx], float)
    region = int(np.ceil(1.5 * UPSAMPLE))
    centre = np.fix(region / 2.0)
    off = centre - shift * UPSAMPLE
    up = _upsampled_dft(np.conj(cross), region, UPSAMPLE, (off[0], off[1])).conj().real
    my, mx = np.unravel_index(np.argmax(up), up.shape)
    shift = shift + (np.array([my, mx], float) - centre) / UPSAMPLE
    denom = np.sqrt(np.sum(a * a) * np.sum(b * b)) + 1e-12
    zncc = float(corr.max() / denom)
    return float(shift[0]), float(shift[1]), zncc


def hann(n: int) -> np.ndarray:
    w = np.hanning(n)
    return np.outer(w, w).astype(np.float32)


def sample(img: np.ndarray, cols: np.ndarray, rows: np.ndarray) -> np.ndarray:
    """Cubic-spline sample of an (already high-passed) image at float pixel positions."""

    return map_coordinates(img, [rows.ravel(), cols.ravel()], order=3, mode="nearest").reshape(
        rows.shape
    )
