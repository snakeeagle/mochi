"""Section 6.1 of docs/INERTIA_MAP_FLOW_SPEC.md: the definitions of the flow-based inertia map."""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

import inertia_map_q as m  # noqa: E402


@pytest.mark.parametrize(
    ("h_m", "dp_pa", "expected"),
    [(355e-6, 5.0e6, 34.601), (192e-6, 3.2e6, 14.971)],
)
def test_orifice_limit(h_m, dp_pa, expected):
    assert m.orifice_limit(h_m, dp_pa, 950.0, 1.0, 1.0) == pytest.approx(expected, rel=1e-4)


def test_gap_reynolds_numbers():
    assert m.re_from_mdot(4.8, 0.0095, 0.02) == pytest.approx(25263.0, rel=1e-4)
    assert m.re_q(1.0e-3, 1.0e-5) == pytest.approx(100.0, rel=1e-4)
    assert m.re_star_q(1.0e-3, 1.0e-5, 300e-6, 7.972e-3) == pytest.approx(3.7632, rel=1e-4)
    assert m.re_hdot(0.01, 300e-6, 1.0e-5) == pytest.approx(0.3, rel=1e-4)


def test_regions_follow_the_thresholds():
    inertia = np.array([0.09, 0.1, 9.9, 10.0, 0.01, 0.01])
    aspect = np.array([0.01, 0.01, 0.01, 0.01, 0.1, 0.01])
    slope = np.array([0.01, 0.01, 0.01, 0.01, 0.01, 0.1])
    assert m.classify(inertia, aspect, slope).tolist() == [
        m.REGION_R,
        m.REGION_I,
        m.REGION_I,
        m.REGION_N,
        m.REGION_N,
        m.REGION_N,
    ]
