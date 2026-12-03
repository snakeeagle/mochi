"""Body segmentation: CAD outlines placed at the measured poses, scored against the truth labels.

The spec's trajectory clustering (dense patch tracks over the first cycles) is not built yet;
the CAD-mask route it is to be checked against is, and it is what the tracker uses to keep
patches on one body. IoU per body against the renderer's truth label image.
"""

from __future__ import annotations

import numpy as np

from bench.render import Camera, label_points
from bench.truth import BODIES, Frame, Pose


def cad_labels(poses: dict[str, Pose], theta: float, cam: Camera) -> np.ndarray:
    gx, gy = cam.pixel_centres()
    xy = np.c_[gx.ravel(), gy.ravel()]
    lab = label_points(Frame(theta, poses), xy)
    inwin = np.hypot(xy[:, 0] - cam.window_x, xy[:, 1] - cam.window_y) <= cam.window_r
    lab[~inwin] = -2
    return lab.reshape(gx.shape)


def iou(pred: np.ndarray, truth: np.ndarray) -> dict[str, float]:
    out = {}
    for bi, b in enumerate(BODIES):
        a, t = pred == bi, truth == bi
        u = np.logical_or(a, t).sum()
        out[b] = float(np.logical_and(a, t).sum() / u) if u else float("nan")
    return out
