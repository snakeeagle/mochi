"""Rigid fit per body (2-D Umeyama, no scale) with outlier rejection on ZNCC and residual."""

from __future__ import annotations

import numpy as np

ZNCC_MIN = 0.55
RESID_K = 3.0  # reject residuals above K x robust sigma
RESID_FLOOR_MM = 0.0005  # ... but never below 0.5 um (a residual floor, not noise)


def umeyama(p: np.ndarray, q: np.ndarray) -> tuple[float, np.ndarray]:
    """Rotation angle and translation minimising |R p + t - q|."""

    mp, mq = p.mean(0), q.mean(0)
    a, b = p - mp, q - mq
    h = a.T @ b
    ang = np.arctan2(h[0, 1] - h[1, 0], h[0, 0] + h[1, 1])
    c, s = np.cos(ang), np.sin(ang)
    r = np.array([[c, -s], [s, c]])
    return float(ang), mq - r @ mp


def robust_fit(
    p: np.ndarray, q: np.ndarray, zncc: np.ndarray
) -> tuple[float, np.ndarray, np.ndarray]:
    """Fit, drop low-ZNCC patches and residual outliers, refit. Returns (angle, t, kept mask)."""

    keep = zncc >= ZNCC_MIN
    if keep.sum() < 2:
        keep = np.ones(len(p), bool)
    for _ in range(2):
        ang, t = umeyama(p[keep], q[keep])
        c, s = np.cos(ang), np.sin(ang)
        res = np.linalg.norm(p @ np.array([[c, s], [-s, c]]) + t - q, axis=1)
        sig = 1.4826 * np.median(np.abs(res[keep] - np.median(res[keep]))) + 1e-12
        new = keep & (res <= max(RESID_K * sig + np.median(res[keep]), RESID_FLOOR_MM))
        if new.sum() < 2 or (new == keep).all():
            break
        keep = new
    ang, t = umeyama(p[keep], q[keep])
    return ang, t, keep
