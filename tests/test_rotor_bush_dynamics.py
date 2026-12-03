"""Nine-DOF rotor + two-piece swing-bush multibody dynamics (D2, Stage 5)."""

import math

import numpy as np
import pytest

from mochi.common.chamber import build_cycle_trace
from mochi.common.films import (
    AXIAL_CLEARANCE_M,
    arc_film_force,
    film_thicknesses_m,
    flat_slider_film,
    friction_power_cycle_w,
    full_flat_contact_length_m,
)
from mochi.common.geometry import RotaryGeometry, SwingBush
from mochi.common.rigid_body import (
    BUSH_PIECE_MASS_KG,
    FLAT_BOUNDARY_COEFF,
    GROOVE_LAND_RAD,
    ROTOR_POLAR_INERTIA_KG_M2,
    _piece_inertia_about_centre,
    bush_piece_mass_properties,
    cycle_sample_times,
    piece_contour_points,
    rigid_body_accelerations,
    rotor_land_interval,
    uniform_pressure_segment,
)
from mochi.film9.dynamics import (
    _MIN_FILM_M,
    _curved_asperity_contact,
    _curved_film_on_piece,
    _flat_film_on_piece,
    _flat_tangential_on_piece,
    integrate_rotor_bush_orbit,
    open_film_interval,
)

TRACE_SAMPLES = 72
TRACE_STEP_M = 2.0e-4


@pytest.fixture(scope="module")
def geometry():
    return RotaryGeometry.default()


@pytest.fixture(scope="module")
def trace(geometry):
    return build_cycle_trace(geometry, samples=TRACE_SAMPLES, grid_step_m=TRACE_STEP_M)


@pytest.fixture(scope="module")
def orbit(geometry, trace):
    # Coarse but converged enough for the reduction / boundedness checks; the fast
    # squeeze transient decays inside the first revolution. The gas boundary is no longer
    # optional -- the chamber/crank-side pressures and the sealing land are facts of the
    # machine, not a modelling layer -- so the contact has to be on with it: the gas load
    # presses the piece into the vane and Greenwood-Tripp is what carries it.
    return integrate_rotor_bush_orbit(
        geometry,
        revolutions=2,
        samples=40,
        grid_samples=90,
        n_beta=61,
        n_s=41,
        trace=trace,
        flat_mixed_lubrication=True,
    )


# ---------------------------------------------------------------------------
# Reference-film reduction (spec Section 8.2): zero deviation -> 10 um films
# ---------------------------------------------------------------------------


def test_reference_curved_film_reduces_to_the_reference_gap(geometry):
    """The reference piece eccentricity (piece_shift) gives the 8.5 um curved film.

    Concentric gap R_g - R_p = 28.5 um (drawing, 2026-10-01); the 20 um shift toward the
    piece's own side makes the minimum curved film 8.5 um, matching
    :func:`film_thicknesses_m`.
    """

    bush = SwingBush()
    radius = bush.piece_outer_radius_m
    height = geometry.cylinder_height_m - 2.0 * AXIAL_CLEARANCE_M
    curved_gap = geometry.cutout_radius_m - radius
    _, expected_curved = film_thicknesses_m(geometry, bush)

    # IN piece: reference eccentricity is piece_shift along +x (its own side).
    force = arc_film_force(
        bush.piece_shift_m,
        0.0,
        0.0,
        0.0,
        20.0,  # some entrainment; the minimum-film geometry is independent of it
        beta_start_rad=-bush.half_arc_rad(),
        beta_end_rad=bush.half_arc_rad(),
        radius_m=radius,
        length_m=height,
        clearance_m=curved_gap,
    )
    assert force.min_film_thickness_m == pytest.approx(expected_curved, rel=1e-9)
    assert force.min_film_thickness_m == pytest.approx(8.5e-6, abs=1e-9)


def test_reference_flat_film_reduces_to_the_reference_gap(geometry):
    """Zero flat approach/tilt leaves the flat film at its 13 um reference clearance."""

    bush = SwingBush()
    height = geometry.cylinder_height_m - 2.0 * AXIAL_CLEARANCE_M
    flat_gap, _ = film_thicknesses_m(geometry, bush)
    force = flat_slider_film(
        0.0,
        0.0,
        0.0,
        0.0,
        0.5,  # sliding speed; parallel non-approaching pad carries no load
        length_m=11.0e-3,
        height_m=height,
        clearance_m=flat_gap,
    )
    assert force.min_film_thickness_m == pytest.approx(flat_gap, rel=1e-12)
    assert force.min_film_thickness_m == pytest.approx(13.0e-6, abs=1e-9)


# ---------------------------------------------------------------------------
# Inertia bookkeeping
# ---------------------------------------------------------------------------


def test_piece_inertia_uses_parallel_axis_to_the_piece_centre(geometry):
    """Inertia about the piece centre = rescaled CM inertia + m_p d^2 (parallel axis)."""

    bush = SwingBush()
    inertia_centre = _piece_inertia_about_centre(geometry, bush, BUSH_PIECE_MASS_KG)
    props = bush_piece_mass_properties(geometry, 1.0, bush=bush)
    inertia_cg = props.inertia_about_cg_kg_m2 * (BUSH_PIECE_MASS_KG / props.mass_kg)
    # The parallel-axis term is strictly positive, so the centre inertia is larger.
    assert inertia_centre > inertia_cg
    # And matches the CM inertia plus m_p * (cg_offset - shift)^2.
    d = math.hypot(*props.cg_offset_m) - bush.piece_shift_m
    assert inertia_centre == pytest.approx(inertia_cg + BUSH_PIECE_MASS_KG * d * d, rel=1e-9)
    # Sanity magnitude (~2.7e-7 kg m^2).
    assert 1.0e-7 < inertia_centre < 1.0e-6


# ---------------------------------------------------------------------------
# Validation of inputs
# ---------------------------------------------------------------------------


def test_invalid_inputs_raise(geometry):
    with pytest.raises(ValueError):
        integrate_rotor_bush_orbit(geometry, rotor_mass_kg=0.0)
    with pytest.raises(ValueError):
        integrate_rotor_bush_orbit(geometry, piece_mass_kg=-1.0)
    with pytest.raises(ValueError):
        integrate_rotor_bush_orbit(geometry, revolutions=0)


# ---------------------------------------------------------------------------
# Steady-orbit behaviour (one slow module-scoped integration)
# ---------------------------------------------------------------------------


def test_orbit_completes_with_positive_films(orbit):
    """Every film stays open over the cycle (no metal contact)."""

    assert min(orbit.in_curved_film_m) > 0.0
    assert min(orbit.out_curved_film_m) > 0.0
    assert min(orbit.in_flat_film_m) > 0.0
    assert min(orbit.out_flat_film_m) > 0.0
    assert orbit.minimum_curved_film_m > 0.0
    assert orbit.minimum_flat_film_m > 0.0


def test_rotor_bore_stays_within_the_journal_clearance(orbit):
    """The rotor bore eccentricity ratio stays below unity (bore inside the clearance)."""

    assert 0.0 < orbit.peak_rotor_eccentricity_ratio < 1.0


def test_deviations_are_small(orbit):
    """All nine DOF stay near the prescribed reference (the perturbation premise)."""

    bush = SwingBush()
    # Rotor attitude deviation is a few mrad at most.
    assert max(abs(v) for v in orbit.rotor_attitude_deviation_rad) < 5.0e-3
    # Piece centres stay within ~15 um of their reference +/- piece_shift.
    for x in orbit.in_piece_x_m:
        assert abs(x - bush.piece_shift_m) < 20.0e-6
    for x in orbit.out_piece_x_m:
        assert abs(x + bush.piece_shift_m) < 20.0e-6


def test_orbit_is_periodic(orbit):
    """The reported revolution closes on itself (steady orbit reached)."""

    assert orbit.eccentricity_x_m[0] == pytest.approx(orbit.eccentricity_x_m[-1], abs=1.0e-6)
    assert orbit.eccentricity_y_m[0] == pytest.approx(orbit.eccentricity_y_m[-1], abs=1.0e-6)
    assert orbit.in_piece_y_m[0] == pytest.approx(orbit.in_piece_y_m[-1], abs=5.0e-5)


def test_bush_friction_is_positive_and_dwarfs_the_quasi_static_estimate(orbit, geometry, trace):
    """Dynamic bush friction is positive dissipation, and the two models are not comparable.

    This used to assert the dynamic value stayed within an order of magnitude of the
    quasi-static one, which held while the fixture ran pure hydrodynamic films. It does not
    any more, and the gap is the finding rather than a regression: ``friction_power_cycle_w``
    is a hydrodynamic Couette estimate with no asperity term at all, while the orbit runs the
    gas boundary into Greenwood-Tripp contact and spends the great majority of its loss
    rubbing (section 6.12 measures 94 % on the production orbit). The reduction check below
    is the part that still binds -- the reported quasi-static figure must be that estimate
    exactly -- so the two stay honest about being different models.
    """

    quasi = friction_power_cycle_w(geometry, trace=trace)
    assert orbit.bush_friction_power_w > 0.0
    assert orbit.quasi_static_bush_friction_power_w == pytest.approx(quasi, rel=1e-9)
    assert orbit.bush_friction_power_w > 20.0 * quasi  # ~340x on this coarse fixture
    # ... and it is the contact, not the film, that puts it there.
    boundary = orbit.flat_boundary_friction_power_w
    viscous = orbit.flat_viscous_friction_power_w
    # ``flat_viscous_friction_power_w`` is the COUETTE half only -- the Poiseuille half is
    # reported beside it, not inside it -- so the identity needs all three terms. The note on
    # the field pair still said "boundary + viscous == flat", which was true until 6.11 broke
    # the pressure-driven half out; it is now spelt out there.
    assert boundary + viscous + orbit.flat_poiseuille_friction_power_w == pytest.approx(
        orbit.flat_friction_power_w, rel=1e-9
    )
    # The ratio follows the gas load that presses the piece onto the vane, so it is set on the
    # R22 port pressures (2026-12-03, this coarse fixture): default 6.3 / 15.2 kgf/cm^2A 8.6
    # (boundary 11.8 W, mean flat asperity load 219 N), SEER A 10.1, Pressure condition 2
    # 24.7. The R410A rig (0.82 / 3.24 MPa, 669 N) gave 23.4 against the old 10x bound.
    assert boundary > 5.0 * viscous


def test_confirmed_masses_and_inertia_are_reported(orbit):
    assert orbit.piece_mass_kg == pytest.approx(BUSH_PIECE_MASS_KG)
    assert orbit.rotor_inertia_kg_m2 == pytest.approx(ROTOR_POLAR_INERTIA_KG_M2)
    assert np.isfinite(orbit.piece_inertia_kg_m2) and orbit.piece_inertia_kg_m2 > 0.0


# ---------------------------------------------------------------------------
# Rotor-cylinder sealing contact (the default full methodology, Section 4.15)
# ---------------------------------------------------------------------------


def test_seal_contact_is_engaged_and_physical(orbit):
    """The centrifugal load keeps the seal engaged; N_c is O(100s N), penetration sub-um.

    The ~6 um free-orbit bore penetration collapses to the physical Hertz deflection
    (< 3 um), and the boundary friction is real dissipation.
    """

    assert orbit.mean_seal_normal_force_n > 0.0
    assert 200.0 < orbit.mean_seal_normal_force_n < 450.0  # coupled level (rev-2 coarse)
    assert orbit.peak_seal_normal_force_n > orbit.mean_seal_normal_force_n
    assert 0.0 < orbit.max_seal_penetration_m < 3.0e-6
    assert orbit.seal_contact_friction_power_w > 0.0


def test_seal_radial_balance_and_attribution(orbit):
    """The radial force balance closes, and the load split is the attributed mechanism.

    The bush reaction is *inward* (it does not directly press the rotor out); the
    crank-pin journal, loaded by the fixed-vane constraint the bush enforces, reacts
    *outward* and is what drives the rotor onto the bore. The cylinder reacts inward.
    """

    gas, journal, bush, seal, cent = orbit.mean_radial_force_breakdown_n
    assert abs(gas + journal + bush + seal + cent) < 5.0  # steady-state, mean accel ~ 0
    assert journal > 0.0  # journal film reacts outward (the muscle)
    # The mean radial bush reaction is no longer asserted inward: since the groove-arc gas
    # fix (2026-11-26) the wetted-land pressure reaches the rotor only through the film
    # reaction, i.e. inside this bush term, and its cycle mean is a fraction of a newton
    # (+0.84 N here) of either sign. It used to be counted twice (film + chamber gas).
    assert abs(bush) < 0.1 * journal
    assert seal < 0.0  # cylinder reacts the net outward push inward
    assert 40.0 < cent < 48.0  # centrifugal m_r omega^2 e ~ 44 N, always outward
    # The seal reaction magnitude equals the reported N_c mean.
    assert -seal == pytest.approx(orbit.mean_seal_normal_force_n, rel=1e-6)


def test_the_gas_boundary_squeezes_the_flat_film(orbit):
    """The crank-side gas presses the piece onto the vane (Section 4.11 gas BC).

    The flat (vane-sealing) film runs a crank side->chamber drop that pushes the piece toward
    the vane, thinning the film from its 10 um reference toward contact until Greenwood-
    Tripp carries the rest. This used to be an A-B against ``gas_film_boundary=False``;
    that half no longer exists, because the chamber and crank-side pressures and the sealing
    land are the machine, not a modelling layer. What is left to check is that the drop is
    imposed and that the contact -- not a clamp -- is what stops the pad.
    """

    flat_gap, _ = film_thicknesses_m(RotaryGeometry.default(), SwingBush())
    assert orbit.minimum_flat_film_m < 0.5 * flat_gap  # squeezed well under the reference
    assert orbit.mean_flat_asperity_load_n > 0.0  # and the contact is carrying it


def test_the_gas_boundary_needs_the_contact_to_carry_it(geometry, trace):
    """Without Greenwood-Tripp there is nothing to stop the pad, and the solver says so.

    The gas load presses the piece into the vane and ``flat_mixed_lubrication`` gates the
    curved contact too, so the arc closes over its whole wetted land. It used to "work"
    because a thickness clamp propped it up; the film now ends at the contact instead and
    the degenerate configuration raises, which is the honest outcome.
    """

    # Which guard fires first depends on the trajectory (with the CM coupling the piece
    # runs off the land before the arc closes); either is the same honest refusal.
    with pytest.raises(
        ValueError, match="closed over its whole wetted arc|no longer overlaps the piece face"
    ):
        integrate_rotor_bush_orbit(
            geometry,
            revolutions=1,
            samples=16,
            grid_samples=90,
            n_beta=61,
            n_s=41,
            trace=trace,
            flat_mixed_lubrication=False,
        )


def test_seal_contact_can_be_disabled(geometry, trace):
    """seal_contact=False isolates the bush films: no cylinder reaction, empty seal data."""

    decoupled = integrate_rotor_bush_orbit(
        geometry,
        revolutions=1,
        samples=16,
        grid_samples=90,
        n_beta=61,
        n_s=41,
        trace=trace,
        seal_contact=False,
        flat_mixed_lubrication=True,
    )
    assert decoupled.seal_normal_force_n == ()
    assert decoupled.mean_radial_force_breakdown_n == ()
    assert decoupled.mean_seal_normal_force_n == 0.0
    assert decoupled.seal_contact_friction_power_w == 0.0
    assert decoupled.bush_friction_power_w > 0.0  # the bush model still runs


def test_cycle_samples_never_repeat_a_crank_phase() -> None:
    """The two ends of a period are the same phase; sampling both would double-weight it.

    Every cycle average in the module is a plain ``np.mean``, so a repeated phase is a
    weighting error -- and the repeated one is the start phase, the first angle clear of
    the seal-over seam, where the prescribed gas is at its recompression peak.
    """

    period, samples = 1.0 / 30.0, 180
    end = 7.0 * period
    times = cycle_sample_times(end, period, samples, 0.0)

    assert times.size == samples
    spacing = np.diff(times)
    assert np.allclose(spacing, period / samples)
    # The phase that would have been the duplicate sits one full step beyond the last
    # sample, i.e. exactly on the first one again -- and is therefore not in the array.
    assert times[-1] + period / samples == pytest.approx(end)
    phases = np.mod(times, period)
    assert np.min(np.diff(np.sort(phases))) > 0.5 * period / samples


def test_cycle_samples_average_a_periodic_signal_exactly() -> None:
    """A repeated endpoint biases the mean by (f(start) - mean)/samples; this must not."""

    period, samples = 1.0 / 30.0, 36
    times = cycle_sample_times(5.0 * period, period, samples, 0.0)
    # Any harmonic of the cycle must average to zero over one period; with both endpoints
    # included the duplicated sample leaves a residue of order 1/samples.
    for harmonic in (1, 2, 3):
        signal = np.cos(2.0 * np.pi * harmonic * times / period)
        assert float(np.mean(signal)) == pytest.approx(0.0, abs=1e-12)


def _piece_boundary_load(
    geometry,
    side,
    phi_k,
    dry_flat_m,
    *,
    reference_pa,
    n_beta=121,
    ecc_x=0.0,
    ecc_dot_x=0.0,
    entrainment=0.0,
    approach_rate=0.0,
    uniform=False,
    swing_deg=0.0,
):
    """Assemble the whole boundary of one piece the way the equations of motion do.

    Curved film on the sealing land, flat film on the wetted flat, prescribed gas on the
    five strips between them -- the two gas-exposed ends of the cylindrical face, the two
    fillets, and the dry end of the flat. ``reference_pa`` shifts every boundary value and
    the cavitation floor together, which Reynolds' linearity makes neutral **on a closed
    surface** (PHYSICS.md 4.10). With ``uniform`` the two ends match and the sources are
    switched off, so every stretch carries one pressure and the total must vanish.
    """

    bush = SwingBush()
    radius = bush.piece_outer_radius_m
    half_arc = bush.half_arc_rad()
    full_flat = full_flat_contact_length_m(bush)
    height = geometry.cylinder_height_m - 2.0 * AXIAL_CLEARANCE_M
    curved_gap = geometry.cutout_radius_m - radius
    flat_gap, _ = film_thicknesses_m(geometry, bush)
    origin = (0.004 * side, -0.002)  # anywhere; a closed surface does not care
    centre = (0.0 if side > 0.0 else math.pi) + phi_k
    start_pa = reference_pa
    end_pa = reference_pa if uniform else reference_pa - 1.2e6
    floor_pa = min(start_pa, end_pa)
    if uniform:
        phi_k = ecc_x = ecc_dot_x = entrainment = approach_rate = 0.0

    land = rotor_land_interval(math.radians(90.0 + swing_deg), side)
    land_start = max(land[0], centre - half_arc)
    land_end = min(land[1], centre + half_arc)
    wet_offset = 0.5 * dry_flat_m

    arc = arc_film_force(
        ecc_x,
        0.0,
        ecc_dot_x,
        0.0,
        entrainment,
        beta_start_rad=land_start,
        beta_end_rad=land_end,
        radius_m=radius,
        length_m=height,
        clearance_m=curved_gap,
        n_beta=n_beta,
        pressure_start_pa=start_pa,
        pressure_end_pa=end_pa,
        cavitation_pressure_pa=floor_pa,
    )
    slider = flat_slider_film(
        -wet_offset * phi_k,
        phi_k,
        approach_rate,
        0.0,
        0.0,
        length_m=full_flat - dry_flat_m,
        height_m=height,
        clearance_m=flat_gap,
        n_s=81,
        pressure_start_pa=start_pa,
        pressure_end_pa=end_pa,
        cavitation_pressure_pa=floor_pa,
    )
    force_x = arc.force_x_n + slider.normal_force_n * math.cos(centre)
    force_y = arc.force_y_n + slider.normal_force_n * math.sin(centre)
    moment = slider.moment_nm - wet_offset * side * slider.normal_force_n

    corners = piece_contour_points(
        origin,
        centre,
        side,
        radius,
        half_arc,
        land_start,
        land_end,
        bush.flat_offset_m,
        0.5 * full_flat,
        dry_flat_m,
    )
    wet_first = side > 0.0
    for pressure_pa, start_key, end_key in (
        (start_pa, "face_start", "land_start"),
        (end_pa, "land_end", "face_end"),
        (end_pa, "face_end", "flat_end"),
        (start_pa, "flat_start", "face_start"),
        (
            start_pa,
            "flat_dry" if wet_first else "flat_end",
            "flat_start" if wet_first else "flat_dry",
        ),
    ):
        seg_x, seg_y, seg_m = uniform_pressure_segment(
            pressure_pa, height, corners[start_key], corners[end_key], origin
        )
        force_x += seg_x
        force_y += seg_y
        moment += seg_m
    scale = max(abs(arc.force_x_n), abs(arc.force_y_n), 1.0)
    return force_x, force_y, moment, scale


def _uniform_residual(geometry, side, pressure_pa, dry_flat_m, n_beta, swing_deg=0.0):
    """Fraction of one face's load left on a piece when every face carries one pressure."""

    force_x, force_y, moment, scale = _piece_boundary_load(
        geometry,
        side,
        math.radians(0.04),
        dry_flat_m,
        reference_pa=pressure_pa,
        n_beta=n_beta,
        uniform=True,
        swing_deg=swing_deg,
    )
    radius = SwingBush().piece_outer_radius_m
    return math.hypot(force_x, force_y) / scale, abs(moment) / (scale * radius)


@pytest.mark.parametrize("side", [1.0, -1.0])
@pytest.mark.parametrize("pressure_pa", [0.0, 1.0e6, 4.0e6, 9.5e6])
@pytest.mark.parametrize("dry_flat_mm", [0.0, 0.470])
@pytest.mark.parametrize("swing_deg", [0.0, 10.3698, -10.3698])
def test_uniform_pressure_puts_no_net_load_on_a_piece(
    geometry, side, pressure_pa, dry_flat_mm, swing_deg
) -> None:
    """Same pressure on every face of a piece, zero net force and moment.

    Before the gas strips and the fillets were carried this left about 90 N on the piece --
    a quarter of the curved film's gas load, out of nothing but an unclosed surface. That is
    a tenth of what one face carries, against the 1e-4 allowed here.

    Run at both ends of the rotor swing as well: the land sweeps across the piece, so the
    film and the two gas strips all change size, and the surface has to stay closed while
    they do -- including where the land runs off the piece and one strip vanishes.
    """

    force, moment = _uniform_residual(
        geometry, side, pressure_pa, dry_flat_mm * 1e-3, 121, swing_deg
    )
    assert force < 1.0e-4
    assert moment < 1.0e-4


def test_the_closure_residual_is_only_the_arc_quadrature(geometry) -> None:
    """What is left is the trapezoid rule on the land, not a face that went missing.

    A missing face leaves a fixed fraction of the load behind however fine the grid gets;
    trapezoid error on ``int p cos(beta) dbeta`` falls as ``dbeta**2``. Halving the step has
    to quarter the residual, and that is the difference between the two.
    """

    residuals = [
        _uniform_residual(geometry, 1.0, 4.0e6, 0.3e-3, n_beta)[0] for n_beta in (121, 241, 481)
    ]
    for index, coarse in enumerate(residuals[:-1]):
        assert residuals[index + 1] == pytest.approx(0.25 * coarse, rel=0.02)


@pytest.mark.parametrize("side", [1.0, -1.0])
def test_shifting_the_reference_pressure_changes_no_force(geometry, side) -> None:
    """Offset invariance (PHYSICS.md 4.10), which only holds once the surface is closed.

    Reynolds is linear in pressure, so moving the boundary values **and** the cavitation
    floor by one constant moves the whole field by it and nothing else. Run a genuinely
    loaded film -- eccentric, squeezing, entrained, tilted, part of the flat dry -- and the
    net load on the piece must not notice the reference at all.
    """

    loads = [
        _piece_boundary_load(
            geometry,
            side,
            math.radians(0.04),
            0.3e-3,
            reference_pa=reference_pa,
            ecc_x=6.0e-6,
            ecc_dot_x=0.02,
            entrainment=180.0,
            approach_rate=-3.0e-3,
        )
        for reference_pa in (1.5e6, 5.5e6)
    ]
    # The residual is the land's trapezoid error acting on the shifted uniform field, so
    # it scales with the LARGER reference; an omitted face would show up ~1000x bigger.
    scale = max(loads[0][3], loads[1][3])
    radius = SwingBush().piece_outer_radius_m
    assert loads[1][0] == pytest.approx(loads[0][0], abs=1.0e-4 * scale)
    assert loads[1][1] == pytest.approx(loads[0][1], abs=1.0e-4 * scale)
    assert loads[1][2] == pytest.approx(loads[0][2], abs=1.0e-4 * scale * radius)


def _wetted_span_deg(swing_deg, side):
    """Wetted arc = rotor land AND piece face, with the piece at its reference attitude."""

    half_arc = SwingBush().half_arc_rad()
    land_start, land_end = rotor_land_interval(math.radians(90.0 + swing_deg), side)
    centre = 0.0 if side > 0.0 else math.pi
    start = max(land_start, centre - half_arc)
    end = min(land_end, centre + half_arc)
    return math.degrees(end - start)


def test_the_land_is_a_rotor_feature_frozen_at_the_reference_attitude() -> None:
    """At phi = 90 deg the swept land reproduces the angles this module used to hard-code.

    That is the check that the rotor-referenced formula is the same geometry and not a new
    one: the old constants were this formula evaluated at the reference attitude.
    """

    reference = math.radians(90.0)
    in_start, in_end = rotor_land_interval(reference, 1.0)
    out_start, out_end = rotor_land_interval(reference, -1.0)
    assert math.degrees(in_start) == pytest.approx(-45.0)
    assert math.degrees(in_end) == pytest.approx(41.5)
    assert math.degrees(out_start) == pytest.approx(138.5)
    assert math.degrees(out_end) == pytest.approx(225.0)
    for start, end in ((in_start, in_end), (out_start, out_end)):
        assert math.degrees(end - start) == pytest.approx(86.5)


@pytest.mark.parametrize("side", [1.0, -1.0])
def test_the_wetted_arc_breathes_with_the_rotor_swing(side) -> None:
    """86.50 / 86.50 / 84.18 deg at swing 0 / +10.37 / -10.37, mirrored between the pieces.

    The land turns with the rotor and the piece does not, so at one end of the swing the
    land runs 2.32 deg off the piece and that much of it has no bush under it. The chamber-side
    opening end never clips: it reaches 51.87 deg against the piece's 53.05 deg half-face.
    PHYSICS.md 3.3 gives 84.07 deg for the narrowed span, 0.11 deg from this, the whole of
    which is its 52.93 deg half-face against the 53.05 deg the code derives. The 2026-10-01
    drawing dimensions move that half-face from 53.049 to 53.046 deg, hence 84.1759 (was
    84.1836).
    """

    swing = 10.3698
    assert _wetted_span_deg(0.0, side) == pytest.approx(86.5, abs=1e-3)
    assert _wetted_span_deg(side * swing, side) == pytest.approx(86.5, abs=1e-3)
    assert _wetted_span_deg(-side * swing, side) == pytest.approx(84.1759, abs=1e-3)


def test_the_land_never_leaves_the_piece_at_the_mouth_end() -> None:
    """Only the crank end can run off, which is why that end keeps the crank-side pressure.

    Where the land overhangs, it overhangs onto the piece's fillet, and past the fillet is
    the crank-side channel -- so the boundary condition there is unchanged at 4.0 MPa.
    """

    half_arc = SwingBush().half_arc_rad()
    for side in (1.0, -1.0):
        centre = 0.0 if side > 0.0 else math.pi
        for swing_deg in np.linspace(-10.3698, 10.3698, 41):
            land_start, land_end = rotor_land_interval(math.radians(90.0 + swing_deg), side)
            mouth = land_end if side > 0.0 else land_start
            assert abs(mouth - centre) < half_arc


# ---------------------------------------------------------------------------
# The film solver and the asperity contact must describe ONE pair of surfaces
# ---------------------------------------------------------------------------


def test_the_arc_film_and_its_contact_read_the_same_gap(geometry) -> None:
    """One eccentricity, one arc, one grid -- so one ``h(beta)``, floored only where closed.

    The guard this replaced scaled the whole eccentricity vector whenever ``|e|`` passed
    0.99 of the gap, so the film was solved on a geometry the contact never saw. It also
    asked the wrong question: what Reynolds needs is ``h > 0`` on the arc it is solved over,
    and once the film was restricted to the sealing land a large ``|e|`` stopped implying
    that at all -- the piece travels toward the groove's openings.
    """

    bush = SwingBush()
    radius = bush.piece_outer_radius_m
    gap = geometry.cutout_radius_m - radius
    height = geometry.cylinder_height_m - 2.0 * AXIAL_CLEARANCE_M
    n_beta = 121
    # 1.5 gaps off centre -- past the old guard -- but pointed away from the land, which is
    # the state the converged orbit actually sits in.
    ecc = 1.5 * gap
    centre = 0.0
    land_start = centre - GROOVE_LAND_RAD * 0.5
    land_end = centre + GROOVE_LAND_RAD * 0.5
    ecc_angle = math.pi  # opposite the land
    ecc_x, ecc_y = ecc * math.cos(ecc_angle), ecc * math.sin(ecc_angle)

    arc = _curved_film_on_piece(
        ecc_x,
        ecc_y,
        0.0,
        0.0,
        0.0,
        land_start,
        land_end,
        radius,
        height,
        gap,
        n_beta,
        return_field=True,
    )
    beta = np.linspace(land_start, land_end, n_beta)
    contact_gap = gap - (ecc_x * np.cos(beta) + ecc_y * np.sin(beta))

    assert np.allclose(arc.film_m, np.maximum(contact_gap, _MIN_FILM_M), rtol=0, atol=1e-15)
    # Pointed away from the land, this eccentricity never closes the film, so the floor is
    # inactive and the two are bit-for-bit the same array.
    assert contact_gap.min() > _MIN_FILM_M
    assert np.array_equal(arc.film_m, contact_gap)
    assert arc.min_separation_m == pytest.approx(contact_gap.min())


def test_the_arc_solver_refuses_a_closed_film_rather_than_floor_it(geometry) -> None:
    """A closed film is now a caller error, not something the solver quietly repairs.

    The floor this replaces held ``h`` open wherever it had closed, which left a fictitious
    film inside the solve carrying pressure it cannot have. The domain is narrowed to the
    contact instead (:func:`open_film_interval`), so anything still closed by the time it
    reaches the solver means that narrowing was skipped or wrong -- and must say so.
    """

    bush = SwingBush()
    radius = bush.piece_outer_radius_m
    gap = geometry.cutout_radius_m - radius
    height = geometry.cylinder_height_m - 2.0 * AXIAL_CLEARANCE_M
    land_start, land_end = -0.5 * GROOVE_LAND_RAD, 0.5 * GROOVE_LAND_RAD
    ecc_x = 1.02 * gap  # straight into the land, so the middle of the arc closes

    with pytest.raises(ValueError, match="metal contact"):
        _curved_film_on_piece(
            ecc_x,
            0.0,
            0.0,
            0.0,
            0.0,
            land_start,
            land_end,
            radius,
            height,
            gap,
            121,
        )

    # Narrowed to an open arc first, the same eccentricity solves and reports the film it
    # actually has -- no point sitting at a floor.
    ecc_edge = 1.45 * gap  # toward the arc start, so the closure is at the end, not interior
    start, end = open_film_interval(
        ecc_edge * math.cos(land_start),
        ecc_edge * math.sin(land_start),
        gap,
        _MIN_FILM_M,
        land_start,
        land_end,
    )
    arc = _curved_film_on_piece(
        ecc_edge * math.cos(land_start),
        ecc_edge * math.sin(land_start),
        0.0,
        0.0,
        0.0,
        start,
        end,
        radius,
        height,
        gap,
        121,
        return_field=True,
    )
    assert start > land_start  # the arc really was cut back
    assert arc.film_m.min() >= _MIN_FILM_M * (1 - 1e-9)
    assert arc.min_film_thickness_m == arc.min_separation_m  # nothing was clamped


def test_the_flat_film_and_its_contact_read_the_same_gap(geometry) -> None:
    """Same for the pad: approach and tilt reach the solver unmodified."""

    bush = SwingBush()
    height = geometry.cylinder_height_m - 2.0 * AXIAL_CLEARANCE_M
    flat_gap, _ = film_thicknesses_m(geometry, bush)
    length = full_flat_contact_length_m(bush)
    n_s = 81
    # Deep enough that the old clamp would have moved both approach and tilt.
    approach = flat_gap - 0.4e-6
    tilt = 1.0e-4

    slider = _flat_film_on_piece(
        approach, tilt, 0.0, 0.0, 0.0, length, height, flat_gap, n_s, return_field=True
    )
    s = np.linspace(-0.5 * length, 0.5 * length, n_s)
    contact_gap = (flat_gap - approach) + s * tilt

    assert np.allclose(slider.film_m, np.maximum(contact_gap, _MIN_FILM_M), rtol=0, atol=1e-15)
    assert slider.min_separation_m == pytest.approx(contact_gap.min())


def test_curved_asperity_load_bounds_its_resultant_but_barely() -> None:
    """Boundary friction scales with the distributed load; here that is a distinction without
    a difference, and it is worth knowing which.

    ``|integral p n| <= integral p`` is an identity -- radial directions can only cancel. The
    friction traction goes with the second, since every element rubs whichever way its normal
    points, so reading friction off the resultant is wrong in principle. In practice the two
    agree to a few parts in 10^5, because Greenwood-Tripp's ``(4-H)^6.804`` confines the
    contact to a patch far narrower than the 86.5 deg land, over which the normals are
    essentially parallel. The code uses the load; this records that the choice is principled
    rather than numerically material, so nobody later "fixes" it expecting a change.
    """

    from mochi.common.contact import AsperityParams

    gap, radius, height = 30.0e-6, 7.970e-3, 13.0e-3
    half = GROOVE_LAND_RAD / 2.0
    # Eccentric enough to actually touch: the land stops at 43.25 deg, so the thinnest point
    # is h = gap - ecc sin(43.25 deg), and that has to come inside ~4 sigma for any contact.
    fx, fy, load = _curved_asperity_contact(
        0.0, 1.45 * gap, -half, half, radius, height, gap, AsperityParams(), 121
    )
    resultant = math.hypot(fx, fy)

    assert load > 0.0
    assert resultant <= load
    assert resultant == pytest.approx(load, rel=1e-3)


def test_a_still_land_produces_no_tangential_load_but_a_moving_one_does() -> None:
    """The four tangential terms are all driven by relative sliding, so they switch off together.

    Not a tautology: it is the check that none of them picked up a term that survives at zero
    speed, which would apply a force to a piece that is not rubbing on anything.
    """

    geometry = RotaryGeometry.default()
    bush = SwingBush()
    gap = 8.0e-3 - bush.piece_outer_radius_m
    half = GROOVE_LAND_RAD / 2.0
    height = geometry.cylinder_height_m

    still = _curved_film_on_piece(
        0.0,
        0.5 * gap,
        0.0,
        0.0,
        0.0,
        -half,
        half,
        bush.piece_outer_radius_m,
        height,
        gap,
        121,
        shear_speed=0.0,
    )
    moving = _curved_film_on_piece(
        0.0,
        0.5 * gap,
        0.0,
        0.0,
        0.0,
        -half,
        half,
        bush.piece_outer_radius_m,
        height,
        gap,
        121,
        shear_speed=7.0,
    )

    assert still.shear_force_x_n == pytest.approx(0.0, abs=1e-15)
    assert still.shear_force_y_n == pytest.approx(0.0, abs=1e-15)
    assert still.shear_moment_nm == pytest.approx(0.0, abs=1e-15)
    assert math.hypot(moving.shear_force_x_n, moving.shear_force_y_n) > 0.0
    assert moving.shear_moment_nm != 0.0


def test_the_piece_now_feels_a_force_along_the_vane() -> None:
    """The axis the piece actually travels on had no resistance in it at all.

    The piece slides along the vane out to the land's chamber-side edge, and every force in its EOM
    used to be a pressure normal. This checks the flat pad's Couette drag reaches the piece as
    a force along that axis and opposes the slide -- if it were dropped, or applied along the
    pad normal, this is the assertion that would fail.
    """

    geometry = RotaryGeometry.default()
    height = geometry.cylinder_height_m
    flat_gap = 10.0e-6

    forward = _flat_film_on_piece(0.0, 0.0, 0.0, 0.0, 0.86, 11.94e-3, height, flat_gap, 81)
    backward = _flat_film_on_piece(0.0, 0.0, 0.0, 0.0, -0.86, 11.94e-3, height, flat_gap, 81)

    assert forward.shear_force_n < 0.0 < backward.shear_force_n
    assert forward.shear_force_n == pytest.approx(-backward.shear_force_n, rel=1e-12)
    # A pure slide raises no pressure, so the drag is the ONLY load here -- it cannot be
    # hiding inside the normal force.
    assert forward.normal_force_n == pytest.approx(0.0, abs=1e-9)


def _friction_direction_from_geometry(arc_center, slide_speed):
    """The friction direction built from first principles, using neither ``t`` nor ``side``.

    A traction in the pad plane opposing the slide is minus the unit vector of the slide
    velocity projected onto that plane. Constructing it this way means a wrong formula cannot
    be checked against itself.
    """

    u = np.array([math.cos(arc_center), math.sin(arc_center)])
    velocity = np.array([0.0, slide_speed])
    in_plane = velocity - np.dot(velocity, u) * u
    return -in_plane / np.linalg.norm(in_plane)


@pytest.mark.parametrize("slide_speed", [0.86, -0.86])
@pytest.mark.parametrize("attitude_rad", [0.0, 9.0e-4, -9.0e-4])
def test_flat_friction_points_where_geometry_says_on_both_pieces(slide_speed, attitude_rad) -> None:
    """Friction must oppose the slide **in the pad plane**, on each piece independently.

    Checked against a direction built from the geometry rather than from the formula, because
    the failure this guards against was a formula that looked right: the tangent read off
    ``arc_center`` flips sign between the pieces, while the slide that signs its magnitude is
    world y and does not. On the IN piece (``side = +1``) the two agree, so a test that only
    covers IN passes either way -- which is how the bug reached the orbit. Both pieces here.
    """

    flat_offset, drag = 3.990e-3, 100.0
    for side in (1.0, -1.0):
        arc_center = (0.0 if side > 0.0 else math.pi) + attitude_rad
        fx, fy, _moment = _flat_tangential_on_piece(
            side, arc_center, flat_offset, 0.0, drag / FLAT_BOUNDARY_COEFF, slide_speed
        )
        # Compare DIRECTION: the magnitude carries the zero-speed regularisation, which is a
        # separate concern and is a fraction of a permille away from the nominal here.
        magnitude = math.hypot(fx, fy)
        assert magnitude == pytest.approx(drag, rel=1e-4)
        expected = _friction_direction_from_geometry(arc_center, slide_speed)
        assert fx / magnitude == pytest.approx(expected[0], rel=1e-9, abs=1e-12)
        assert fy / magnitude == pytest.approx(expected[1], rel=1e-9, abs=1e-12)
        # And the blunt statement of the same thing: it never drives the piece.
        assert fy * slide_speed < 0.0


def test_flat_friction_is_mirror_equivariant() -> None:
    """Mirror-symmetric *inputs* must give mirror-symmetric *outputs* (``x -> -x``).

    This is equivariance of the state->force map, not a physical symmetry of the solution:
    the pieces are independent bodies under asymmetric chamber pressures and the real orbit is
    nowhere near mirrored. Imposing the symmetry by hand is still enough to catch a mirror
    applied where none belongs.

    Attitude is world counter-clockwise, so the mirrored state is ``phi_OUT = -phi_IN``.
    """

    flat_offset, phi, tangential = 3.990e-3, 9.0e-4, -100.0
    out = {}
    for label, side, attitude in (("IN", 1.0, phi), ("OUT", -1.0, -phi)):
        arc_center = (0.0 if side > 0.0 else math.pi) + attitude
        out[label] = _flat_tangential_on_piece(side, arc_center, flat_offset, tangential, 0.0, 0.0)

    assert out["OUT"][0] == pytest.approx(-out["IN"][0], rel=1e-12)  # across the vane: flips
    assert out["OUT"][1] == pytest.approx(+out["IN"][1], rel=1e-12)  # along the vane: does not
    assert out["OUT"][2] == pytest.approx(-out["IN"][2], rel=1e-12)  # a mirror reverses spin


def test_flat_friction_moment_is_the_lever_cross_the_force() -> None:
    """The moment is not an independent formula -- it is ``r x F`` about O_p.

    ``r`` is the flat face at ``flat_offset`` along the piece's outward normal (the arc centre
    lies outside the segment, on the vane side, so this points away from the vane). Checking
    it against the cross product keeps the ``side`` in the moment tied to the one in the force.
    """

    flat_offset = 3.990e-3
    for side in (1.0, -1.0):
        for attitude in (0.0, 9.0e-4):
            arc_center = (0.0 if side > 0.0 else math.pi) + attitude
            fx, fy, moment = _flat_tangential_on_piece(
                side, arc_center, flat_offset, -100.0, 0.0, 0.0
            )
            rx = flat_offset * math.cos(arc_center)
            ry = flat_offset * math.sin(arc_center)
            assert moment == pytest.approx(rx * fy - ry * fx, rel=1e-9, abs=1e-15)


def test_open_film_interval_leaves_an_unclosed_arc_alone() -> None:
    """Below the closure eccentricity the arc is returned bit-for-bit.

    Narrowing must be inert wherever the film is open, so that this change cannot be blamed
    for a difference at the 96% of crank angles where nothing closes.
    """

    gap, min_film = 30.0e-6, 0.05e-6
    half = GROOVE_LAND_RAD / 2.0
    for ecc in (0.0, 0.5 * gap, 0.9 * gap):
        start, end = open_film_interval(0.0, ecc, gap, min_film, -half, half)
        assert start == -half
        assert end == half


def test_open_film_interval_ends_the_film_at_the_contact() -> None:
    """Where the surfaces close, the arc stops -- and stops exactly at ``h = min_film``.

    The endpoint is the physical statement: the film ends at the contact, not at the land
    edge. Checking ``h`` at the returned endpoint (rather than the angle) keeps the test on
    the claim rather than on the algebra used to reach it.
    """

    gap, min_film = 30.0e-6, 0.05e-6
    half = GROOVE_LAND_RAD / 2.0
    # Eccentric toward the start end, far enough that the land edge is inside the contact.
    ecc_x, ecc_y = 1.45 * gap * math.cos(-half), 1.45 * gap * math.sin(-half)
    start, end = open_film_interval(ecc_x, ecc_y, gap, min_film, -half, half)

    assert start > -half  # the film really was cut back
    assert end == half
    gap_at_start = gap - (ecc_x * math.cos(start) + ecc_y * math.sin(start))
    assert gap_at_start == pytest.approx(min_film, rel=1e-9)
    # ... and nothing inside the kept arc is thinner than that.
    beta = np.linspace(start, end, 401)
    assert (gap - (ecc_x * np.cos(beta) + ecc_y * np.sin(beta))).min() >= min_film * (1 - 1e-9)


def test_open_film_interval_refuses_to_hide_a_split_or_a_wipeout() -> None:
    """An interior closure splits the film and a total one leaves none; both must raise.

    Neither is handled by a single contiguous solve, and both would otherwise be papered over
    into a plausible-looking answer. The production orbit reaches neither -- its closure is
    always one node at the arc start -- so these are guards against a regime change, which is
    exactly when a silent fallback would do the most damage.
    """

    gap, min_film = 30.0e-6, 0.05e-6
    half = GROOVE_LAND_RAD / 2.0

    # Closed about beta = 0 but narrower than the arc, so both ends stay open. That needs
    # |e| between gap (any closure at all) and gap/cos(half) = 1.37 gap (closure wider than
    # the arc); 1.2 gap puts the closed half-width at 33.7 deg against the arc's 43.25.
    with pytest.raises(ValueError, match="interior"):
        open_film_interval(1.2 * gap, 0.0, gap, min_film, -half, half)

    with pytest.raises(ValueError, match="whole wetted arc"):  # closed everywhere
        open_film_interval(60.0 * gap, 0.0, gap, min_film, -half, half)


def test_the_contact_keeps_the_land_the_film_gives_up() -> None:
    """The asymmetry this change rests on: the film narrows, the contact does not.

    If both narrowed, the closed stretch would carry no load at all -- neither film nor
    asperity -- and the piece would fall through its own contact.
    """

    from mochi.common.contact import AsperityParams

    gap, radius, height, min_film = 30.0e-6, 7.970e-3, 13.0e-3, 0.05e-6
    half = GROOVE_LAND_RAD / 2.0
    ecc_x, ecc_y = 1.45 * gap * math.cos(-half), 1.45 * gap * math.sin(-half)

    film_start, film_end = open_film_interval(ecc_x, ecc_y, gap, min_film, -half, half)
    assert film_start > -half

    # The contact is still handed the full land, and finds load in the stretch the film shed.
    _fx, _fy, load_full = _curved_asperity_contact(
        ecc_x, ecc_y, -half, half, radius, height, gap, AsperityParams(), 121
    )
    _fx, _fy, load_open = _curved_asperity_contact(
        ecc_x, ecc_y, film_start, film_end, radius, height, gap, AsperityParams(), 121
    )
    assert load_full > load_open


def test_rigid_body_accelerations_close_newton_and_euler_about_an_offset_point() -> None:
    """With the CM off the reference point, the 3x3 solve must satisfy both balances.

    ``m (a_P + alpha z x r - spin^2 r) = F`` and ``I_P alpha + m (r x a_P)_z = M_P``; with
    ``r = 0`` it must collapse to the decoupled ``F/m``, ``M/I`` the model used before.
    """

    m, i_p, fx, fy, mz, rx, ry, spin = 0.006341, 2.7e-7, 3.0, -7.0, 0.05, 0.0056, 0.001, 20.0
    ax, ay, alpha = rigid_body_accelerations(m, i_p, fx, fy, mz, rx, ry, spin)
    assert m * (ax - alpha * ry - spin * spin * rx) == pytest.approx(fx, rel=1e-12)
    assert m * (ay + alpha * rx - spin * spin * ry) == pytest.approx(fy, rel=1e-12)
    assert i_p * alpha + m * (rx * ay - ry * ax) == pytest.approx(mz, rel=1e-12)
    assert rigid_body_accelerations(m, i_p, fx, fy, mz, 0.0, 0.0, spin) == (
        fx / m,
        fy / m,
        mz / i_p,
    )
