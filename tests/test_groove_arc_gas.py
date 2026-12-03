"""Rotor groove-arc gas load split by what faces the arc (docs/GROOVE_ARC_GAS_FIX.md, 2026-11-26)."""

from math import degrees, hypot, pi, radians

import pytest

import mochi.common.chamber as ch
from mochi.common.films import AXIAL_CLEARANCE_M
from mochi.common.geometry import RotaryGeometry, SwingBush, prescribed_state
from mochi.gt7.bush_contact6 import Bush6Config, Bush6Model

GEOMETRY = RotaryGeometry.default()
BUSH = SwingBush()


@pytest.mark.parametrize("theta_deg", [20.0, 95.0, 180.0, 265.0, 340.0])
def test_regions_partition_the_groove_arc(theta_deg) -> None:
    """G3: two wetted lands + channel side + chamber sides, no gap or overlap."""
    r = ch.groove_arc_regions(GEOMETRY, radians(theta_deg), BUSH)
    parts = [r.mouth_out, r.wet_out, r.channel, r.wet_in, r.mouth_in]
    assert parts[0][0] == r.arc[0] and parts[-1][1] == r.arc[1]
    for a, b in zip(parts[:-1], parts[1:], strict=True):
        assert a[1] == pytest.approx(b[0], abs=1e-12)
        assert a[1] >= a[0]
    wet = degrees((r.wet_in[1] - r.wet_in[0]) + (r.wet_out[1] - r.wet_out[0]))
    assert 170.0 <= wet <= 173.0 + 1e-9


@pytest.mark.parametrize("theta_deg", [30.0, 200.0, 300.0])
def test_uniform_pressure_closes_the_rotor_with_linear_lands(theta_deg) -> None:
    """G1 (rotor): one pressure everywhere puts no net load on the rotor contour."""
    fx, fy, m = ch._wetted_rotor_force(
        GEOMETRY, radians(theta_deg), 2.0e6, 2.0e6, None, BUSH, 2.0e6, "linear"
    )
    assert hypot(fx, fy) < 1e-6 and abs(m) < 1e-9


def test_film_mode_leaves_exactly_the_film_reaction_out() -> None:
    """'film' = 'linear' minus the film's own R_p H_f share of the lands (no double count)."""
    th = radians(200.0)
    lin = ch._wetted_rotor_force(GEOMETRY, th, 2.0e6, 2.0e6, None, BUSH, 2.0e6, "linear")
    film = ch._wetted_rotor_force(GEOMETRY, th, 2.0e6, 2.0e6, None, BUSH, 2.0e6, "film")
    r = ch.groove_arc_regions(GEOMETRY, th, BUSH)
    st = prescribed_state(GEOMETRY, th)
    share = BUSH.piece_outer_radius_m * (GEOMETRY.cylinder_height_m - 2.0 * AXIAL_CLEARANCE_M)
    fx = fy = 0.0
    for a, b in (r.wet_in, r.wet_out):
        ic, is_ = ch.arc_pressure_integral(2.0e6, 2.0e6, a, b)
        fx += share * ic
        fy += share * is_
    assert film[0] == pytest.approx(lin[0] - fx, abs=1e-9)
    assert film[1] == pytest.approx(lin[1] - fy, abs=1e-9)
    lever = (st.cutout_center_m[0] - st.rotor_center_m[0], st.cutout_center_m[1] - st.rotor_center_m[1])
    assert film[2] == pytest.approx(lin[2] - (lever[0] * fy - lever[1] * fx), abs=1e-9)


def test_contact_model_pieces_close_under_uniform_pressure() -> None:
    """G1 (pieces): the 7-DOF piece gas contour closes; contact is off at the reference."""
    model = Bush6Model(GEOMETRY, Bush6Config(recess_pressure_pa=2.0e6, grid_samples=24))
    th = radians(200.0)
    q, v = model.reference_state(th)
    for side, k in ((1.0, 0), (-1.0, 1)):
        pl = model.piece_loads(th, side, tuple(q[3 * k : 3 * k + 3]), (0.0, 0.0, 0.0),
                               model.roller_pose(th), damping=False, chamber=(2.0e6, 2.0e6))
        assert hypot(*pl.gas_force) < 1e-6 and abs(pl.gas_moment) < 1e-9


def test_mirror_symmetry_of_the_groove_integral() -> None:
    """G5: suction <-> compression with x -> -x mirrors the groove-arc load."""
    th = radians(150.0)
    r = ch.groove_arc_regions(GEOMETRY, th, BUSH)
    st = prescribed_state(GEOMETRY, th)
    m = lambda t: (pi - t[1], pi - t[0])  # noqa: E731
    mir = ch.GrooveArcRegions(arc=m(r.arc), mouth_out=m(r.mouth_in), wet_out=m(r.wet_in),
                              channel=m(r.channel), wet_in=m(r.wet_out), mouth_in=m(r.mouth_out))
    (gx, gy), (bx, by) = st.cutout_center_m, st.rotor_center_m
    hf = GEOMETRY.cylinder_height_m - 2.0 * AXIAL_CLEARANCE_M
    args = (GEOMETRY.cutout_radius_m, GEOMETRY.cylinder_height_m)
    a = ch.groove_arc_gas_load(r, (gx, gy), (bx, by), *args, 0.8e6, 2.1e6, 4.0e6, "linear",
                               BUSH.piece_outer_radius_m, hf)
    b = ch.groove_arc_gas_load(mir, (-gx, gy), (-bx, by), *args, 2.1e6, 0.8e6, 4.0e6, "linear",
                               BUSH.piece_outer_radius_m, hf)
    assert b[0] == pytest.approx(-a[0], rel=1e-9)
    assert b[1] == pytest.approx(a[1], rel=1e-9)
    assert b[2] == pytest.approx(-a[2], rel=1e-9)


def test_land_mode_and_recess_are_required() -> None:
    with pytest.raises(TypeError):
        ch.true_gas_load(GEOMETRY, radians(200.0))  # type: ignore[call-arg]
    with pytest.raises(ValueError, match="land_mode"):
        ch.true_gas_load(GEOMETRY, radians(200.0), recess_pressure_pa=4.0e6, land_mode="off")
