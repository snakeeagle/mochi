"""Poses -> the code's 9-DOF state vector (same symbols, origins and signs as the model).

The fixed body's (vane F) measured pose absorbs camera shake: every moving body is expressed
relative to it. The image scale is the cycle median of the bush-width calibration; poses
measured with the provisional scale are rescaled about the image centre.
"""

from __future__ import annotations

import numpy as np

from bench.truth import Pose, dof_from_poses

DOF_NAMES = ("e_jx", "e_jy", "dphi_r", "x_s", "y_s", "phi_s", "x_d", "y_d", "phi_d")
DOF_UNITS = ("mm", "mm", "rad", "mm", "mm", "rad", "mm", "mm", "rad")


def inverse(p: Pose) -> Pose:
    c, s = np.cos(-p.angle), np.sin(-p.angle)
    t = -np.array([[c, -s], [s, c]]) @ np.array([p.tx, p.ty])
    return Pose(-p.angle, float(t[0]), float(t[1]))


def rescale(pose: Pose, ratio: float, x0: float, y0: float) -> Pose:
    return Pose(pose.angle, x0 + (pose.tx - x0) * ratio, y0 + (pose.ty - y0) * ratio)


def to_dof(
    theta: float, poses: dict[str, Pose], ratio: float = 1.0, centre=(0.0, 29.0)
) -> np.ndarray:
    fixed = inverse(rescale(poses["F"], ratio, *centre)) if "F" in poses else Pose(0.0, 0.0, 0.0)
    rel = {b: fixed.compose(rescale(p, ratio, *centre)) for b, p in poses.items()}
    return dof_from_poses(theta, rel)
