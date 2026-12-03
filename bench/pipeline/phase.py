"""Crank-angle phase averaging over K cycles: mean and spread per angle bin."""

from __future__ import annotations

import numpy as np


def phase_average(cycles: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """cycles: (K, n_angles, ...) -> (mean, standard error) over K."""

    k = cycles.shape[0]
    mean = cycles.mean(axis=0)
    se = cycles.std(axis=0, ddof=1) / np.sqrt(k) if k > 1 else np.zeros_like(mean)
    return mean, se
