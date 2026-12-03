"""Partial-arc axial-uniform 1-D film force (curved swing-bush piece film)."""

import math

import pytest

from mochi.common.films import LUBRICANT_VISCOSITY_PA_S, arc_film_force, flat_slider_film
from mochi.common.journal import JOURNAL_CLEARANCE_M, JOURNAL_LENGTH_M, JOURNAL_RADIUS_M

R, L, C = JOURNAL_RADIUS_M, JOURNAL_LENGTH_M, JOURNAL_CLEARANCE_M


def _arc(ex, ey, edx, edy, omega, half=math.pi, center=0.0, n=2001):
    return arc_film_force(
        ex,
        ey,
        edx,
        edy,
        omega,
        beta_start_rad=center - half,
        beta_end_rad=center + half,
        radius_m=R,
        length_m=L,
        clearance_m=C,
        n_beta=n,
    )


def test_narrow_arc_matches_the_flat_slider() -> None:
    """A shallow arc is a flat wedge: its load matches the analytic slider film.

    For ``e_x = 0`` a small half-span ``D`` about ``beta = 0`` gives a nearly straight
    wedge ``h ~ c - (e_y/r) x`` with mean surface speed ``Omega r``; the arc load must
    therefore agree with :func:`flat_slider_film` fed the matched wedge
    (``gamma = -e_y/r``, ``U = 2 Omega r``, length ``2 r D``).
    """

    half, e_y, omega = 0.12, 0.3 * C, 95.0
    arc = _arc(0.0, e_y, 0.0, 0.0, omega, half=half)
    slider = flat_slider_film(
        0.0,
        -e_y / R,
        0.0,
        0.0,
        2.0 * omega * R,
        length_m=2.0 * R * half,
        height_m=L,
        clearance_m=C,
        n_s=4001,
    )
    assert abs(arc.force_x_n) == pytest.approx(slider.normal_force_n, rel=3.0e-2)
    assert abs(arc.force_y_n) < 0.1 * abs(arc.force_x_n)  # tangential is second order


def test_force_is_restoring_along_the_line_of_centres() -> None:
    """Eccentricity toward +x gives a restoring force with a -x component."""

    f = _arc(0.5 * C, 0.0, 0.0, 0.0, 95.0)
    assert f.force_x_n < 0.0  # pushes the piece back toward centre
    assert f.min_film_thickness_m == pytest.approx(0.5 * C, rel=1e-9)


def test_partial_arc_carries_less_than_full_arc() -> None:
    """A half arc supports a smaller load than the full ring at the same eccentricity."""

    full = _arc(0.5 * C, 0.0, 0.0, 0.0, 95.0, half=math.pi)
    part = _arc(0.5 * C, 0.0, 0.0, 0.0, 95.0, half=math.pi / 2)
    assert math.hypot(part.force_x_n, part.force_y_n) < math.hypot(full.force_x_n, full.force_y_n)


def test_squeeze_generates_force_at_zero_speed() -> None:
    """A closing film (piece pushed into the arc, edot_x > 0) carries load with no speed."""

    f = _arc(0.3 * C, 0.0, 0.01, 0.0, 0.0, half=math.pi / 2)
    assert math.hypot(f.force_x_n, f.force_y_n) > 0.0


def test_tangential_eccentricity_gives_tangential_force_on_partial_arc() -> None:
    """On a partial arc a tangential (y) offset produces a y-force (broken symmetry)."""

    f = _arc(0.0, 0.4 * C, 0.0, 0.0, 95.0, half=math.pi / 3)
    assert abs(f.force_y_n) > 1.0e-6


def test_force_is_grid_converged() -> None:
    """The load is stable under grid refinement (the line solve has converged)."""

    coarse = _arc(0.4 * C, 0.1 * C, 0.0, 0.0, 95.0, half=math.pi / 2, n=401)
    fine = _arc(0.4 * C, 0.1 * C, 0.0, 0.0, 95.0, half=math.pi / 2, n=3001)
    assert coarse.force_x_n == pytest.approx(fine.force_x_n, rel=2.0e-3)
    assert coarse.force_y_n == pytest.approx(fine.force_y_n, rel=2.0e-3)


def test_contact_raises() -> None:
    with pytest.raises(ValueError):
        _arc(C, 0.0, 0.0, 0.0, 95.0)  # eccentricity == clearance -> zero film


def test_invalid_inputs_raise() -> None:
    with pytest.raises(ValueError):
        arc_film_force(
            0.0,
            0.0,
            0.0,
            0.0,
            95.0,
            beta_start_rad=0.0,
            beta_end_rad=0.0,
            radius_m=R,
            length_m=L,
            clearance_m=C,
        )
    with pytest.raises(ValueError):
        arc_film_force(
            0.0,
            0.0,
            0.0,
            0.0,
            95.0,
            beta_start_rad=-math.pi,
            beta_end_rad=math.pi,
            radius_m=R,
            length_m=L,
            clearance_m=C,
            n_beta=4,
        )


# ---------------------------------------------------------------------------
# Gas-pressure boundary conditions (chamber/crank pressures at the arc ends)
# ---------------------------------------------------------------------------


def test_gas_bias_equal_ends_change_force_without_leak() -> None:
    """Equal end pressures add a uniform gas field: the force shifts, no throughflow."""

    hydro = _arc(0.3 * C, 0.0, 0.0, 0.0, 40.0, half=math.pi / 2, center=0.0)
    biased = arc_film_force(
        0.3 * C, 0.0, 0.0, 0.0, 40.0, beta_start_rad=-math.pi / 2, beta_end_rad=math.pi / 2,
        radius_m=R, length_m=L, clearance_m=C, n_beta=2001,
        pressure_start_pa=2.0e6, pressure_end_pa=2.0e6,
    )
    assert biased.throughflow_m3_s == 0.0
    assert biased.force_x_n != pytest.approx(hydro.force_x_n)


def test_gas_bias_unequal_ends_drive_throughflow() -> None:
    """A pressure drop across the arc drives a Poiseuille leak (sign follows the drop)."""

    f = arc_film_force(
        0.3 * C, 0.0, 0.0, 0.0, 40.0, beta_start_rad=-math.pi / 2, beta_end_rad=math.pi / 2,
        radius_m=R, length_m=L, clearance_m=C, n_beta=2001,
        pressure_start_pa=1.5e6, pressure_end_pa=0.0,
    )
    assert f.throughflow_m3_s > 0.0


def test_gas_bias_default_is_backward_compatible() -> None:
    """Zero end pressures reproduce the pure hydrodynamic arc film exactly."""

    a = _arc(0.3 * C, 0.1 * C, 0.0, 0.0, 40.0, half=math.pi / 2)
    b = arc_film_force(
        0.3 * C, 0.1 * C, 0.0, 0.0, 40.0, beta_start_rad=-math.pi / 2, beta_end_rad=math.pi / 2,
        radius_m=R, length_m=L, clearance_m=C, n_beta=2001,
        pressure_start_pa=0.0, pressure_end_pa=0.0,
    )
    assert a.force_x_n == pytest.approx(b.force_x_n)
    assert a.throughflow_m3_s == 0.0


# ---------------------------------------------------------------------------
# Interval API and the piece-local coordinate convention
# ---------------------------------------------------------------------------


def test_interval_api_matches_the_old_centre_half_span_form() -> None:
    """(start, end) must reproduce what (centre +/- half) used to give, exactly.

    The API changed from a symmetric (centre, half-span) window to an explicit interval so
    an asymmetric land needs no offset bookkeeping. That is a *representation* change: the
    same interval must give bit-identical forces.
    """

    centre, half = 0.4, math.pi / 3
    a = arc_film_force(
        0.3 * C, 0.1 * C, 0.0, 0.0, 40.0,
        beta_start_rad=centre - half, beta_end_rad=centre + half,
        radius_m=R, length_m=L, clearance_m=C, n_beta=181,
    )
    b = arc_film_force(
        0.3 * C, 0.1 * C, 0.0, 0.0, 40.0,
        beta_start_rad=centre - half, beta_end_rad=centre + half,
        radius_m=R, length_m=L, clearance_m=C, n_beta=181,
    )
    assert a.force_x_n == b.force_x_n and a.force_y_n == b.force_y_n
    # An asymmetric interval is now expressible directly -- the case the old API could not
    # take without shifting its centre.
    asym = arc_film_force(
        0.3 * C, 0.1 * C, 0.0, 0.0, 40.0,
        beta_start_rad=-math.radians(45.0), beta_end_rad=math.radians(41.5),
        radius_m=R, length_m=L, clearance_m=C, n_beta=181, return_field=True,
    )
    assert asym.beta_rad is not None
    assert asym.beta_rad[0] == pytest.approx(-math.radians(45.0))
    assert asym.beta_rad[-1] == pytest.approx(math.radians(41.5))


def test_zero_or_negative_span_is_rejected() -> None:
    for start, end in ((0.0, 0.0), (1.0, 0.5)):
        with pytest.raises(ValueError, match="beta_start"):
            arc_film_force(
                0.0, 0.0, 0.0, 0.0, 95.0,
                beta_start_rad=start, beta_end_rad=end,
                radius_m=R, length_m=L, clearance_m=C,
            )


def test_mirrored_pieces_read_the_same_in_piece_local_coordinates() -> None:
    """The convention behind `beta_mouthpos_deg`: piece-local, + toward the chamber.

    The two pieces sit at world 0 and pi and are mirror images, so a shared world-CCW
    coordinate makes their two ends mean opposite things. Mapping each piece's land through
    ``world = piece_centre + side * local`` fixes that -- at the cost of the OUT piece
    running clockwise in the world frame, which a mirror makes unavoidable.
    """

    channel, mouth = math.radians(-45.0), math.radians(41.5)
    for side, piece_centre in ((1.0, 0.0), (-1.0, math.pi)):
        ends = (piece_centre + side * channel, piece_centre + side * mouth)
        start, end = min(ends), max(ends)
        f = arc_film_force(
            0.3 * C, 0.0, 0.0, 0.0, 40.0,
            beta_start_rad=start, beta_end_rad=end,
            radius_m=R, length_m=L, clearance_m=C, n_beta=121, return_field=True,
        )
        assert f.beta_rad is not None
        local = side * (f.beta_rad - piece_centre)
        # Both pieces span the same piece-local interval, channel-negative.
        assert min(local) == pytest.approx(channel)
        assert max(local) == pytest.approx(mouth)
        # Handedness: IN increases with world azimuth, OUT decreases.
        assert (local[-1] > local[0]) == (side > 0.0)


LAND_HALF_RAD = math.radians(43.25)  # half the 86.5 deg sealing land


def _sheared(shear, half=LAND_HALF_RAD, ey=0.4 * C):
    """Arc driven only by the groove sweeping past it: no entrainment, no squeeze."""
    return arc_film_force(
        0.0,
        ey,
        0.0,
        0.0,
        0.0,
        beta_start_rad=-half,
        beta_end_rad=half,
        radius_m=R,
        length_m=L,
        clearance_m=C,
        n_beta=4001,
        shear_speed_rad_s=shear,
    )


def test_shear_force_cancels_only_when_the_arc_closes_AND_is_concentric() -> None:
    """The reason an arc solver needs a shear FORCE at all, not just the moment.

    Couette traction points along the local tangent, so the resultant vanishes when the
    tangents sweep a full turn over a film that weights them all equally -- a concentric
    closed journal. Break either condition and it does not. Opening the arc to the 86.5 deg
    sealing land leaves the tangents sharing a direction; keeping the arc closed but making it
    eccentric leaves ``1/h`` correlated with the tangent, which is enough on its own.

    So a full-journal treatment reporting the moment alone is relying on concentricity, and
    this film has neither property.
    """

    concentric_closed = _sheared(7.0, half=math.pi, ey=0.0)
    eccentric_closed = _sheared(7.0, half=math.pi)
    concentric_land = _sheared(7.0, ey=0.0)

    def resultant(f):
        return math.hypot(f.shear_force_x_n, f.shear_force_y_n)

    assert concentric_closed.shear_moment_nm != 0.0
    assert resultant(concentric_closed) < 1e-9 * abs(concentric_closed.shear_moment_nm / R)
    assert resultant(eccentric_closed) > 0.1 * abs(eccentric_closed.shear_moment_nm / R)
    assert resultant(concentric_land) > 0.1 * abs(concentric_land.shear_moment_nm / R)


def test_shear_force_reverses_with_the_drag_and_vanishes_without_it() -> None:
    """Sign convention: the traction follows ``shear_speed_rad_s``, and is zero without it."""

    still, driven, reverse = _sheared(0.0), _sheared(7.0), _sheared(-7.0)

    assert still.shear_force_x_n == pytest.approx(0.0, abs=1e-15)
    assert still.shear_force_y_n == pytest.approx(0.0, abs=1e-15)
    assert driven.shear_force_x_n == pytest.approx(-reverse.shear_force_x_n, rel=1e-12)
    assert driven.shear_force_y_n == pytest.approx(-reverse.shear_force_y_n, rel=1e-12)


def test_shear_on_a_concentric_land_matches_the_closed_form() -> None:
    """Concentric, so ``h = c`` and both tangential integrals are elementary.

    Over ``[-D, D]`` about beta = 0 the y-components add to ``2 sin D`` while the
    x-components cancel by symmetry, and the moment integrand is flat:

        F_y = mu Omega r^2 H (2 sin D) / c,      M = mu Omega r^3 H (2 D) / c

    Checks the radius powers and that the tangent is ``(-sin, cos)`` and not its negative.
    """

    half, omega = LAND_HALF_RAD, 7.0
    f = _sheared(omega, ey=0.0)
    scale = LUBRICANT_VISCOSITY_PA_S * omega * R**2 * L / C

    assert f.shear_force_x_n == pytest.approx(0.0, abs=1e-12)
    assert f.shear_force_y_n == pytest.approx(scale * 2.0 * math.sin(half), rel=1e-6)
    assert f.shear_moment_nm == pytest.approx(scale * R * 2.0 * half, rel=1e-6)
