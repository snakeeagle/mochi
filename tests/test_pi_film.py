"""The short-bearing pi-film is cut where the pressure really changes sign (2026-10-09).

Before, the positive half was fixed at beta in [0, pi], which is right only for pure rotation
with a positive wedge. The reference here is the independent numerical short-bearing solver
(:func:`mochi.common.verification.solve_short_bearing_1d`): axial FD at every beta, the pressure
clamped at zero wherever it is negative, then integrated -- no closed form involved.
"""

import math

import pytest

from mochi.common.journal import (
    _PI_FILM_CONCENTRIC_EPS,
    JOURNAL_CLEARANCE_M,
    JOURNAL_LENGTH_M,
    JOURNAL_RADIUS_M,
    LUBRICANT_VISCOSITY_PA_S,
    _film_force_on_rotor,
    _film_integrals,
    short_bearing_force,
)
from mochi.common.verification import solve_short_bearing_1d

K = LUBRICANT_VISCOSITY_PA_S * JOURNAL_RADIUS_M * JOURNAL_LENGTH_M**3 / JOURNAL_CLEARANCE_M**2


@pytest.mark.parametrize(
    ("eps", "eps_dot", "wedge"),
    [
        (0.5, 0.0, 94.0),  # pure rotation, the textbook case
        (0.5, 0.0, -94.0),  # reversed wedge
        (0.5, 40.0, 0.0),  # pure squeeze, approaching
        (0.5, -40.0, 0.0),  # pure squeeze, separating
        (0.4, 60.0, 15.0),  # squeeze-dominated mix
        (0.3, -50.0, -20.0),  # reversed wedge with squeeze
        (0.75, 20.0, 80.0),
        (0.02, 80.0, -30.0),  # near-concentric (the 7200 rpm orbit reaches eps 0.01)
    ],
)
def test_force_matches_the_numerical_pi_film(eps, eps_dot, wedge) -> None:
    reference = solve_short_bearing_1d(
        eps, wedge, eccentricity_rate_per_s=eps_dot, n_circumferential=7200, n_axial=41
    )
    force = short_bearing_force(eps, wedge, eccentricity_rate_per_s=eps_dot)
    scale = math.hypot(reference.radial_force_n, reference.tangential_force_n)
    assert abs(force.radial_force_n - reference.radial_force_n) < 1.0e-5 * scale
    assert abs(force.tangential_force_n - reference.tangential_force_n) < 1.0e-5 * scale


@pytest.mark.parametrize("eps", [0.1, 0.5, 0.8])
def test_pure_rotation_is_still_the_textbook_ocvirk_result(eps) -> None:
    p_int, q_int, s_int = _film_integrals(eps)
    force = short_bearing_force(eps, 94.0)
    assert force.radial_force_n == pytest.approx(-K * eps * 94.0 * q_int, rel=1.0e-11)
    assert force.tangential_force_n == pytest.approx(-K * eps * 94.0 * s_int, rel=1.0e-11)


def test_a_reversed_wedge_mirrors_only_the_tangential_force() -> None:
    """Turning the surfaces the other way mirrors the film: the load-carrying radial force
    keeps its sign, only the tangential one flips. The fixed-[0, pi] form flipped both, so
    the film pushed the journal further off centre."""

    forward = short_bearing_force(0.5, 94.0)
    reverse = short_bearing_force(0.5, -94.0)
    assert reverse.radial_force_n == pytest.approx(forward.radial_force_n, rel=1.0e-12)
    assert reverse.tangential_force_n == pytest.approx(-forward.tangential_force_n, rel=1.0e-12)
    clearance = JOURNAL_CLEARANCE_M
    fx, _ = _film_force_on_rotor(0.5 * clearance, 0.0, 0.0, 0.0, -94.0, clearance)
    assert fx < 0.0  # on the rotor, back toward the pin


def test_pure_squeeze_has_no_tangential_force() -> None:
    for eps_dot in (40.0, -40.0):
        force = short_bearing_force(0.5, 0.0, eccentricity_rate_per_s=eps_dot)
        assert abs(force.tangential_force_n) < 1.0e-9 * abs(force.radial_force_n)
    approaching = short_bearing_force(0.5, 0.0, eccentricity_rate_per_s=40.0)
    separating = short_bearing_force(0.5, 0.0, eccentricity_rate_per_s=-40.0)
    # the approaching film is squeezed on the thin side, the separating one only on the
    # thick side, so the first resists far more
    assert approaching.radial_force_n > 10.0 * abs(separating.radial_force_n)


def test_force_is_continuous_across_the_concentric_switch() -> None:
    below = short_bearing_force(0.999 * _PI_FILM_CONCENTRIC_EPS, 50.0, eccentricity_rate_per_s=30.0)
    above = short_bearing_force(1.001 * _PI_FILM_CONCENTRIC_EPS, 50.0, eccentricity_rate_per_s=30.0)
    jump = math.hypot(
        above.radial_force_n - below.radial_force_n,
        above.tangential_force_n - below.tangential_force_n,
    )
    assert jump < 1.0e-6 * below.magnitude_n
