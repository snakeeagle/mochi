"""Coupled 9-DOF rotor + swing-bush dynamics (production orbit) and mass data.

One file per component (2026-10-04), from ``rotor_bush_dynamics``. The mass data and the
reference kinematics both bush models use moved to :mod:`mochi.common.rigid_body`
(2026-11-27).
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass, replace
from dataclasses import field as dc_field
from math import acos, atan2, copysign, cos, hypot, pi, sin

import numpy as np
from scipy.integrate import solve_ivp

from mochi.common import frames, inputs, preflight
from mochi.common.chamber import (
    DEFAULT_POLYTROPIC_EXPONENT,
    DISCHARGE_PORT_PRESSURE_PA,
    FULL_TURN_RAD,
    RECESS_PRESSURE_PA,
    SUCTION_PORT_PRESSURE_PA,
    build_cycle_trace,
    require_recess_pressure,
)
from mochi.common.contact import (
    BUSH_CURVED_ASPERITY,
    BUSH_FLAT_ASPERITY,
    COMPOSITE_ROUGHNESS_M,
    ROTOR_CYLINDER_FRICTION_COEFF,
    SEAL_PALMGREN_COEFF,
    AsperityParams,
    contact_sliding_speed_m_s,
    greenwood_tripp_pressure,
    hertz_line_contact_force_n,
)
from mochi.common.films import (
    AXIAL_CLEARANCE_M,
    arc_film_force,
    film_thicknesses_m,
    flat_contact_length_m,
    flat_slider_film,
    friction_power_cycle_w,
    full_flat_contact_length_m,
)
from mochi.common.geometry import (
    SwingBush,
    prescribed_state,
)
from mochi.common.journal import (
    _MAX_ECCENTRICITY_RATIO,
    JOURNAL_CLEARANCE_M,
    ROTOR_MASS_KG,
    _film_force_on_rotor,
    eccentric_friction_torque_nm,
    journal_relative_speed_rad_s,
)
from mochi.common.rigid_body import (
    _FRICTION_SLIDE_REF_M_S,
    _FRICTION_SPIN_REF_RAD_S,
    BUSH_PIECE_MASS_KG,
    FLAT_BOUNDARY_COEFF,
    ROTOR_CM_OFFSET_N_M,
    ROTOR_CM_OFFSET_TAU_M,
    ROTOR_POLAR_INERTIA_KG_M2,
    _piece_inertia_about_centre,
    _prescribe_gas,
    _reference_attitude,
    bush_piece_mass_properties,
    cycle_sample_times,
    piece_contour_points,
    rigid_body_accelerations,
    rotor_land_interval,
    uniform_pressure_segment,
)

# ================================================================================================
# rotor_bush_dynamics -- Nine-DOF rotor + two-piece swing-bush multibody dynamics (D2, Stage 5).
# ================================================================================================
# This extends the rotor lateral EOM (:mod:`mochi.common.journal`, Section 4.13) by
# making the **two swing-bush pieces independent bodies** and coupling them to the rotor
# through the curved (arc) and flat (slider) oil films rebuilt in the axial-uniform 1-D
# form (:mod:`mochi.common.films`, :mod:`mochi.common.films`, Section 4.11). The shaft
# axis is
# the cylinder axis throughout; the crank pin orbits, the shaft centreline does not.
#
# **Perturbation about the prescribed kinematics.** The prescribed kinematics
# (:func:`mochi.common.geometry.prescribed_state`) is the *rigid-film limit*: the bush glued
# to the vane axis and to the groove, giving the exact +/-10.37 deg rotor swing. With
# compliant ~10 um films the true motion is that reference plus small (um / mrad)
# deviations, so all nine DOF are modelled as **deviations about the reference** (like
# the rotor centre ``e_j = O_b - O_c`` already is in Section 4.13). Zeroing every
# deviation recovers the prescribed pose and the Section 4.11 10 um films exactly.
#
# **The nine DOF** (Section 3 of the spec): rotor bore centre ``e_j = O_b - O_c``
# (2), rotor attitude deviation ``dphi_r`` with ``phi_orient = phi_orient,ref +
# dphi_r`` (1), and each bush piece's global centre ``O_p,k`` (2) and attitude ``phi_k``
# (1) for ``k in {IN, OUT}`` -- 9 positions + 9 rates = an 18-state stiff ODE integrated
# with implicit BDF, exactly as Section 4.13.
#
# **Frames (two, deliberately).** The groove rides the rotor, so its position and the
# curved-film relative geometry use the *swinging* rotor frame ``n = (cos phi_orient,
# sin phi_orient)`` (the O_b->O_h direction) and ``tau = (-sin, cos)``. The vane is
# *fixed* in the world (along +y), so the flat film against it is treated in the
# **world** frame: the piece slides along world ``y`` and approaches the vane along
# world ``x``. (Expressing the flat film in the swinging frame -- as an early draft of
# the spec did -- would misstate the slide speed by the ~10 deg swing: at theta = 90 deg
# the world-y slide is 0.85 m/s while the tau-component is only 0.15 m/s.)
#
# **Curved-film clearance.** The arc film's ``clearance_m`` is the *concentric* radial
# gap ``r_cut - r_b = 30 um`` (the film thickness where the piece is centred in the
# groove); the reference ``piece_shift`` of 20 um toward the piece's own side then makes
# the minimum curved film ``30 - 20 = 10 um`` -- matching
# :func:`mochi.common.films.film_thicknesses_m`. (This corrects the spec Section 5 slip that
# listed 10 um as the arc clearance, which would drive the film straight into contact.)
#
# See PHYSICS.md Section 4.14.

# Every pressure in this module is ABSOLUTE. It used to be measured from the 4.0 MPa crank side
# the piece is immersed in (PHYSICS.md 3.3) and called "gauge", which it was not -- gauge
# means relative to atmosphere, forty times lower, and the wording caused real confusion.
#
# Dropping the reference is not only a naming fix. Reynolds is linear in pressure, so
# shifting the boundary values and the cavitation floor by one constant is exactly neutral
# -- but that rests on `|n dA = 0` over a CLOSED surface, and the piece surface was not
# closed: the gas-exposed strips of the cylindrical face, the two fillets and the dry end
# of the flat carried no term at all. Subtracting the crank side concealed the omission by
# making most of what was left out evaluate to zero. In absolute pressure it cannot hide,
# which is why the reference change and closing the surface are one commit.
# Mixed-lubrication asperity contact for the bush films uses the physical Greenwood-Tripp
# model (mochi.common.contact) -- surface parameters (sigma, beta, eta, E') rather than an
# arbitrary pressure scale -- applied to BOTH the flat (vane) pad and the curved (rotor
# groove) arc by load sharing with the hydrodynamic film. See docs/mixed_lubrication.md.

#: The six ways a bush film loses power, tracked separately and per piece.
#:
#: Three mechanisms x two films. Couette is entrainment shear (scales with sliding speed),
#: Poiseuille is the pressure-driven half of the wall shear (no sliding speed at all --
#: a squeeze film dissipates while barely moving), and boundary is asperity-borne and
#: LINEAR in FLAT_BOUNDARY_COEFF, so a calibration can be solved for directly.
#:
#: Reported per piece because IN and OUT are not variations on one another: IN faces
#: suction across the cycle while OUT faces compression to discharge, and the OUT arc
#: closes onto its land for ~40% of the revolution where IN never does. A bush total
#: conceals which side produced it.
FRICTION_COMPONENTS: tuple[str, ...] = (
    "curved_couette",
    "curved_poiseuille",
    "curved_boundary",
    "flat_couette",
    "flat_poiseuille",
    "flat_boundary",
)

#: Piece order everywhere below: index 0 is IN (+x, suction), 1 is OUT (-x, compression).
PIECE_NAMES: tuple[str, str] = ("in", "out")


# Gumbel cavitation floor for BOTH bush films, ABSOLUTE. Matches T02 (Tanaka, Nakahara,
# Kyogoku, Toyama 2002, Purdue ICEC 1534), the reference analysis of this exact bush/blade
# pair, which clamps the negative lobe at zero with discharge running to 5 MPa -- and J08
# (Trans. JSRAE 25(4) 375-382) is the measurement we validate against, so matching the
# reference's treatment removes a term from the residual that is method, not physics.
#
# It is also the only constant among the candidates. The rule this replaces,
# ``min(recess, chamber)``, varies with crank angle on the OUT piece (0.82 -> 3.24 MPa),
# which needs the film's dissolved-gas content to re-equilibrate within a revolution. It
# cannot: diffusion across a 30 um film is 0.9-9 s against a 33.3 ms cycle, so the oil
# carries the composition of wherever it last equilibrated and the floor must be a constant.
#
# ** This is a LOWER BOUND, not an estimate. ** Zero absolute is below the oil's vapour
# pressure (POE at 60-90 C is under 1 kPa), and the physically faithful value is the
# saturation pressure of the oil/R410A mixture, which is higher. The literature transfers
# only the DIRECTION -- Shen & Khonsari (Tribology Letters 2013) measured p_cav around 30 kPa
# against a 101 kPa ambient and attribute it to dissolved-gas supply rather than to the
# surroundings, i.e. p_cav < p_ambient -- not the magnitude, which was air in oil at
# atmosphere. Replace this if cavitation itself becomes the object of study.
BUSH_CAVITATION_PRESSURE_PA = inputs.current().lubricant.cavitation_pressure_pa  # lubricant.toml


# Reynolds is undefined once the surfaces close, so the film handed to it is held open
# **point by point** at this thickness -- and nowhere else is touched.
#
# This replaces two guards that constrained the STATE instead: the arc film scaled the whole
# eccentricity vector once |O_p - O_h| exceeded 0.99 of the gap, and the flat pad clamped its
# approach and tilt. Both asked the wrong question. What Reynolds needs is h > 0 on the
# domain it is solved over, and once the curved film was restricted to the sealing land those
# stopped being the same thing: the piece travels toward the groove's OPENINGS, so it sits
# 1.5 gaps off the groove centre while the land under it still carries 0.134 um of oil. The
# eccentricity guard fired on 98.3% of the cycle; the film was actually closed on 40%, and
# never by more than 0.144 um. On the flat pad the clamp never fired at all (thinnest 0.686
# um against a 0.2 um floor).
#
# Worse, both guards moved the geometry out from under the Greenwood-Tripp contact, which
# reads the unmodified state: the film solved one h and the contact another, for the same
# surfaces at the same instant. A point-wise floor leaves the geometry alone wherever the
# film is open, so the two now describe one surface pair.
#
# Now the **closure threshold**, not a floor on the solved film: the curved film's domain
# ends where the gap falls to this (:func:`open_film_interval`), because where the surfaces
# have touched there is no film for Reynolds to be about. Clamping the thickness instead --
# what this constant used to do -- left a fictitious film in the solve carrying pressure it
# cannot have, and that is the thing a "clamp at the cavitation pressure" would object to.
#
# 0.05 um is ~0.1 sigma. It has to be positive (the solver needs h > 0) and it should be far
# below where asperity contact takes over the load, so that the threshold decides only where
# the arithmetic stops, never how the load is shared. See docs section 6.6.
_MIN_FILM_M = 0.05e-6


@dataclass(frozen=True, slots=True)
class RotorBushOrbit:
    """Rotor + two-piece bush steady orbit over the final revolution (SI units)."""

    crank_angle_rad: tuple[float, ...]
    # Rotor bore eccentricity e_c = O_b - O_c and attitude deviation dphi_r.
    eccentricity_x_m: tuple[float, ...]
    eccentricity_y_m: tuple[float, ...]
    rotor_attitude_deviation_rad: tuple[float, ...]
    # Each piece's global centre and attitude deviation.
    in_piece_x_m: tuple[float, ...]
    in_piece_y_m: tuple[float, ...]
    in_piece_attitude_rad: tuple[float, ...]
    out_piece_x_m: tuple[float, ...]
    out_piece_y_m: tuple[float, ...]
    out_piece_attitude_rad: tuple[float, ...]
    # Minimum SOLVED film per piece at each crank angle. Where the surfaces have closed the
    # film's domain ends at _MIN_FILM_M (docs 6.10), so this saturates there and stops being
    # a gap: it says "in contact", not "0.05 um of oil". The true separation is below.
    in_curved_film_m: tuple[float, ...]
    in_flat_film_m: tuple[float, ...]
    out_curved_film_m: tuple[float, ...]
    out_flat_film_m: tuple[float, ...]
    # Scalars.
    peak_rotor_eccentricity_ratio: float
    peak_curved_eccentricity_ratio: float
    # Minimum of the film actually SOLVED, i.e. after the _MIN_FILM_M floor. Once the
    # surfaces close this saturates at the floor and stops being a measurement.
    minimum_curved_film_m: float
    minimum_flat_film_m: float
    # Minimum TRUE separation, before the floor. Negative means the surfaces closed and the
    # asperity contact carried the load there -- this is the wear-margin number.
    minimum_curved_separation_m: float
    minimum_flat_separation_m: float
    bush_friction_power_w: float
    quasi_static_bush_friction_power_w: float
    curved_friction_power_w: float  # bush-rotor (curved film) component of bush_friction
    flat_friction_power_w: float  # bush-vane (flat film) component of bush_friction
    rotor_mass_kg: float
    rotor_inertia_kg_m2: float
    piece_mass_kg: float
    piece_inertia_kg_m2: float
    journal_clearance_m: float
    revolutions: int
    frequency_hz: float
    # Optional rotor-cylinder sealing contact (populated only when seal_contact=True;
    # otherwise these stay at their empty/zero defaults so the decoupled run is unchanged).
    seal_normal_force_n: tuple[float, ...] = ()
    seal_penetration_m: tuple[float, ...] = ()
    seal_contact_friction_power_w: float = 0.0
    mean_seal_normal_force_n: float = 0.0
    peak_seal_normal_force_n: float = 0.0
    max_seal_penetration_m: float = 0.0
    # Cycle-mean radial (outward, along O_b/|O_b|) force breakdown on the rotor:
    # (gas, journal film, bush reaction, seal contact, centrifugal), in newtons.
    mean_radial_force_breakdown_n: tuple[float, ...] = ()
    # Per-crank-angle raw force/moment channels for .dat export (aligned with
    # crank_angle_rad): name -> tuple of per-sample values (forces N, moments N*m). Rotor
    # forces (world x, y) per source, rotor moments about O_b, and each bush piece's film
    # force/moment. None on constructions that do not populate it.
    sample_channels: dict | None = None
    # Flat-film friction split: boundary (asperity-borne, LINEAR in FLAT_BOUNDARY_COEFF) vs
    # viscous (shear over the film), plus the cycle-mean asperity load carrying the pad. Zero
    # unless flat_mixed_lubrication is on. ``flat_viscous`` is the COUETTE half ONLY: the
    # pressure-driven half was broken out into ``flat_poiseuille_friction_power_w`` below and
    # was never folded back in here, so the identity is
    # boundary + viscous + poiseuille == flat_friction_power_w. This note used to claim
    # boundary + viscous == flat_friction_power_w, which was true before that split.
    #: TRUE separation per piece at each crank angle, before the closure threshold and over
    #: the whole land -- negative where the surfaces have closed. This is what the contact
    #: model reads and what a wear margin is measured on; the films above cannot go below
    #: the threshold and so cannot show contact at all.
    in_curved_separation_m: tuple[float, ...] = ()
    out_curved_separation_m: tuple[float, ...] = ()
    in_flat_separation_m: tuple[float, ...] = ()
    out_flat_separation_m: tuple[float, ...] = ()
    flat_boundary_friction_power_w: float = 0.0
    flat_viscous_friction_power_w: float = 0.0
    #: Pressure-driven (Poiseuille) half of the viscous loss, reported apart from the Couette
    #: half so an A-B can see which one moved. It carries no sliding speed: a squeeze-driven
    #: film dissipates while barely sliding. Both are included in the channels above.
    curved_poiseuille_friction_power_w: float = 0.0
    flat_poiseuille_friction_power_w: float = 0.0
    #: The curved film split the same way the flat one already was. Its boundary term is
    #: the larger part by far -- the arc runs in contact while barely sliding -- so a
    #: curved total on its own reads as viscous loss when it is mostly rubbing.
    curved_couette_friction_power_w: float = 0.0
    curved_boundary_friction_power_w: float = 0.0
    #: Every component above, per piece: ``{'in_curved_couette': W, ...}`` over
    #: :data:`FRICTION_COMPONENTS` x :data:`PIECE_NAMES`. The totals above are summed
    #: FROM this, so a total and its breakdown cannot disagree.
    piece_friction_power_w: dict[str, float] = dc_field(default_factory=dict)
    #: Cycle-mean flat asperity load per piece, keyed ``in`` / ``out``.
    piece_asperity_load_n: dict[str, float] = dc_field(default_factory=dict)
    mean_flat_asperity_load_n: float = 0.0
    #: The run's ``inputs`` stamp (docs/INPUT_REGISTRY_SPEC.md 5): version, case, overrides and
    #: the values actually used. Write it into every result made from this orbit.
    inputs_stamp: dict = dc_field(default_factory=dict)
    # Crank-pin journal loss on THIS orbit's own eccentricity.
    # `mochi.common.journal` reports
    # the same quantity from a standalone 4-state free rotor, but that rotor never feels the
    # bush reaction, and the bush is what lifts it off the bore -- so the two disagree by more
    # than rounding and only this one can be added to the bush and seal channels for a total.
    journal_friction_power_w: float = 0.0


# ---------------------------------------------------------------------------
# Coupling helpers (states -> film inputs) with contact safety rails
# ---------------------------------------------------------------------------


def open_film_interval(
    ecc_x: float,
    ecc_y: float,
    gap: float,
    min_film: float,
    beta_start: float,
    beta_end: float,
) -> tuple[float, float]:
    """Narrow an arc to where the film is actually open, ``h >= min_film``.

    ``h(beta) = gap - |e| cos(beta - beta_e)`` closes on a single arc centred on the
    eccentricity direction, of half-width ``acos((gap - min_film) / |e|)``. Where the surfaces
    have closed there is no film, so Reynolds has no domain there -- the film **ends** at the
    contact, exactly as it ends at a cavitation boundary. Clamping the thickness instead keeps
    a fictitious film in the solve and lets it carry pressure it cannot have.

    Only the FILM's domain narrows. Greenwood-Tripp is defined at and below zero separation and
    keeps the full land, which is the whole point: the load the film gives up is the load the
    contact takes. Callers must not reuse the returned interval for the contact.

    Measured on the production orbit the closure is always a single grid node at the arc's
    start (the chamber-side opening-edge capture of section 6.2), so the open region stays
    contiguous. An
    interior closure would split the film in two and is rejected rather than silently mangled.
    """

    magnitude = hypot(ecc_x, ecc_y)
    reach = gap - min_film
    if magnitude <= reach:
        return beta_start, beta_end  # never closes: h >= min_film over the whole arc
    half_closed = acos(max(reach, 0.0) / magnitude)
    beta_e = atan2(ecc_y, ecc_x)
    # Put beta_e on the same branch as the arc; the arc is well under a full turn.
    centre = 0.5 * (beta_start + beta_end)
    beta_e += 2.0 * pi * round((centre - beta_e) / (2.0 * pi))
    closed_lo, closed_hi = beta_e - half_closed, beta_e + half_closed
    if closed_hi <= beta_start or closed_lo >= beta_end:
        return beta_start, beta_end  # closure misses this arc entirely
    if closed_lo <= beta_start and closed_hi >= beta_end:
        raise ValueError(
            "The curved film has closed over its whole wetted arc; no open film remains."
        )
    if closed_lo > beta_start and closed_hi < beta_end:
        raise ValueError(
            "The curved film has closed in the interior of its arc, splitting it in two. "
            "The solver assumes one contiguous film; this regime needs the split handled."
        )
    if closed_lo <= beta_start:
        return closed_hi, beta_end
    return beta_start, closed_lo


def _curved_film_on_piece(
    ecc_x,
    ecc_y,
    ecc_dot_x,
    ecc_dot_y,
    entrainment,
    beta_start,
    beta_end,
    radius,
    height,
    gap,
    n_beta,
    shear_speed=0.0,
    pressure_start_pa=0.0,
    pressure_end_pa=0.0,
    cavitation_pressure_pa=0.0,
    return_field=False,
):
    """Arc-film reaction on a piece, on the true eccentricity with a point-wise film floor.

    The eccentricity is passed through untouched, so ``_curved_asperity_contact`` -- which
    reads the same ``ecc`` over the same arc on the same grid -- computes an identical
    ``h(beta)``. Only the film handed to Reynolds is floored, and only where it has closed.
    """

    # ``min_film_m=0`` on purpose: the caller has already ended the arc at the contact
    # (:func:`open_film_interval`), so a non-positive film here is a bug in that narrowing and
    # must raise rather than be quietly floored away.
    return arc_film_force(
        ecc_x,
        ecc_y,
        ecc_dot_x,
        ecc_dot_y,
        entrainment,
        beta_start_rad=beta_start,
        beta_end_rad=beta_end,
        radius_m=radius,
        length_m=height,
        clearance_m=gap,
        n_beta=n_beta,
        shear_speed_rad_s=shear_speed,
        pressure_start_pa=pressure_start_pa,
        pressure_end_pa=pressure_end_pa,
        cavitation_pressure_pa=cavitation_pressure_pa,
        min_film_m=0.0,
        return_field=return_field,
    )


def _flat_film_on_piece(
    approach,
    tilt,
    approach_rate,
    tilt_rate,
    slide_speed,
    length,
    height,
    clearance,
    n_s,
    *,
    pressure_start_pa=0.0,
    pressure_end_pa=0.0,
    cavitation_pressure_pa=0.0,
    return_field=False,
    pad_centre=0.0,
):
    """Flat-slider reaction on a piece, on the true approach/tilt with a point-wise floor.

    ``approach`` is taken at the flat centre and ``pad_centre`` is the wetted-pad centre ``w``
    from it (``s`` from the flat centre, 2026-12-03); 0 for a pad centred on the flat.

    Approach and tilt pass through untouched, so ``_flat_asperity_contact`` -- which builds
    ``h(s)`` from the same pair over the same pad -- sees the same geometry. Measured over a
    converged cycle this pad never closes at all (thinnest 0.686 um), so the floor is a
    safety net here rather than a modelling choice.
    """

    return flat_slider_film(
        approach,
        tilt,
        approach_rate,
        tilt_rate,
        slide_speed,
        length_m=length,
        height_m=height,
        clearance_m=clearance,
        n_s=n_s,
        pressure_start_pa=pressure_start_pa,
        pressure_end_pa=pressure_end_pa,
        cavitation_pressure_pa=cavitation_pressure_pa,
        min_film_m=_MIN_FILM_M,
        return_field=return_field,
        pad_moves=True,  # slide_speed is the piece's own v_y on the fixed vane
        pad_centre_m=pad_centre,
    )


def _flat_asperity_contact(approach, tilt, clearance, asperity, length, height, n, pad_centre=0.0):
    """Distributed Greenwood-Tripp asperity contact on the flat (vane) pad.

    Local gap ``h(s) = (clearance - approach) + s*tilt`` (the same convention as
    :func:`mochi.common.films.flat_slider_film`); the physical asperity pressure
    (:func:`mochi.common.contact.greenwood_tripp_pressure`) is integrated over the pad for
    the normal force (off the vane) and the restoring moment about the pad centre.
    Distributing it lets the contact resist the piece *tilt*, not just the approach.

    ``n`` is the pad grid and has **no default on purpose**: it must be the same ``n_s`` the
    film solver gets. The two share the load on one pair of surfaces, so putting them on
    different grids samples the same ``h(s)`` at different places -- the curved side has
    always shared ``n_beta``, and this used to be hardcoded at 31 against a film on 81.
    """

    s = pad_centre + np.linspace(-0.5 * length, 0.5 * length, n)  # from the flat centre
    h = (clearance - approach) + s * tilt  # may be <= 0 (deep contact); GT handles it
    p = greenwood_tripp_pressure(h, asperity)
    ds = length / (n - 1)
    force = height * float(np.trapezoid(p, dx=ds))
    moment = height * float(np.trapezoid(p * s, dx=ds))
    return force, moment


def _flat_tangential_on_piece(
    side: float,
    arc_center: float,
    flat_offset: float,
    shear_force_n: float,
    asperity_load_n: float,
    slide_speed: float,
) -> tuple[float, float, float]:
    """Friction the flat pad puts on one piece: ``(force_x, force_y, moment about O_p)``.

    Both terms -- the film's Couette drag and the asperity-borne boundary friction -- oppose
    the slide, so they add into one signed magnitude before being pointed anywhere.

    **The direction is where the two bush pieces stop being interchangeable.** The mirror
    between them is ``x -> -x``, so a quantity along the vane (+y) is NOT mirrored while one
    across it is. ``slide_speed`` is world y and both pieces slide on the fixed vane the same
    way, so the magnitude below is world-signed; but the tangent read off ``arc_center``,
    ``(-sin, cos)``, points +y on IN and -y on OUT because ``arc_center`` carries the 0/pi
    base. Multiplying the two without ``side`` makes the OUT piece's friction *drive* it.
    ``side *`` points both tangents at +y -- the same convention ``piece_contour_points`` uses
    for ``mouth_along = side * flat_half_length``.

    The moment carries the same ``side`` for the same reason: the lever ``flat_offset * u`` is
    mirrored, the force is not, and ``r x F`` reduces to ``flat_offset * side * F_t``.

    Coulomb friction is discontinuous at zero sliding speed and the pad reverses twice a
    revolution, which stalls the stiff integrator outright; ``_FRICTION_SLIDE_REF_M_S``
    regularises that step at ~0.1% of the peak slide.
    """

    tangential = shear_force_n - FLAT_BOUNDARY_COEFF * asperity_load_n * (
        slide_speed / hypot(slide_speed, _FRICTION_SLIDE_REF_M_S)
    )
    tan_x, tan_y = side * -sin(arc_center), side * cos(arc_center)
    return tangential * tan_x, tangential * tan_y, flat_offset * side * tangential


def _curved_asperity_contact(
    ecc_x, ecc_y, beta_start, beta_end, radius, height, gap, asperity, n_beta
):
    """Distributed Greenwood-Tripp asperity contact on the curved (rotor-groove) arc.

    Runs over the wetted arc ``beta_start -> beta_end``, the same interval the film gets:
    beyond the sealing land the rotor groove is open, so there is nothing there to contact.
    Local gap ``h(beta) = gap - (ecc_x cos beta + ecc_y sin beta)`` from the *real*
    (unclamped) eccentricity; the asperity pressure acts radially inward on the piece over
    ``dA = r H dbeta``, giving a contact reaction that resists the eccentricity by load
    sharing with the arc-film hydrodynamic force (replacing the hard eccentricity clamp).
    Radial pressure passes through the piece centre O_p, so it adds no moment about O_p.

    Returns ``(force_x, force_y, load_n)``. The third value is the **distributed** normal load
    ``integral(p dA)``, which is not the magnitude of the first two: the radial directions
    partly cancel over an 86.5 deg arc, so ``|F| <= load``. Boundary friction is carried by
    every element of that contact regardless of which way its normal points, so it is the
    distributed load -- not the resultant -- that scales the friction traction and its power.
    """

    beta = np.linspace(beta_start, beta_end, n_beta)
    cos_b, sin_b = np.cos(beta), np.sin(beta)
    h = gap - (ecc_x * cos_b + ecc_y * sin_b)  # real gap, may be <= 0
    p = greenwood_tripp_pressure(h, asperity)
    d_beta = (beta_end - beta_start) / (n_beta - 1)
    force_x = -radius * height * float(np.trapezoid(p * cos_b, dx=d_beta))
    force_y = -radius * height * float(np.trapezoid(p * sin_b, dx=d_beta))
    load = radius * height * float(np.trapezoid(p, dx=d_beta))
    return force_x, force_y, load


# ---------------------------------------------------------------------------
# The 18-state right-hand side and the integrator
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class LoadModel:
    """The 9-DOF load model, set up exactly as :func:`integrate_rotor_bush_orbit` sets it up.

    ``environment(theta)`` -> :class:`frames.LoadEnvironment`; ``kinematic_state(theta, state)``
    -> (:class:`frames.KinematicState`, phi_ref''); ``evaluate_state(ks, env, *, phi_ddot_ref,
    want_films, ledger, totals)`` -> accelerations; ``evaluate(theta, state, ...)`` the same from
    the 18-entry orbit state. The audit tests (docs/DIRECTION_AUDIT_SPEC.md §5) put states here
    that are not on the prescribed motion (mirrored, rotated, moving vane).
    """

    environment: Callable
    kinematic_state: Callable
    evaluate_state: Callable
    evaluate: Callable
    inputs_stamp: dict


def film9_load_model(geometry, **kwargs) -> LoadModel:
    """:class:`LoadModel` for ``geometry`` with the keyword arguments of the orbit integrator.

    Runs the same setup and preflight as :func:`integrate_rotor_bush_orbit` and stops before
    integrating.
    """

    return integrate_rotor_bush_orbit(geometry, _return_load_model=True, **kwargs)


def integrate_rotor_bush_orbit(
    geometry,
    *,
    rotor_mass_kg: float = ROTOR_MASS_KG,
    rotor_inertia_kg_m2: float = ROTOR_POLAR_INERTIA_KG_M2,
    piece_mass_kg: float = BUSH_PIECE_MASS_KG,
    piece_inertia_kg_m2: float | None = None,
    journal_clearance_m: float = JOURNAL_CLEARANCE_M,
    bush: SwingBush | None = None,
    revolutions: int = 4,
    samples: int = 360,
    grid_samples: int = 360,
    n_beta: int = 181,
    n_s: int = 101,
    trace=None,
    rtol: float = 1.0e-5,
    atol=None,
    velocity_atol: float = 1.0e-6,
    seal_contact: bool = True,
    seal_friction_coefficient: float = ROTOR_CYLINDER_FRICTION_COEFF,
    contact_smoothing_m: float = 3.0e-8,
    recess_pressure_pa: float = RECESS_PRESSURE_PA,
    suction_port_pressure_pa: float = SUCTION_PORT_PRESSURE_PA,
    discharge_port_pressure_pa: float = DISCHARGE_PORT_PRESSURE_PA,
    polytropic_exponent: float = DEFAULT_POLYTROPIC_EXPONENT,
    cavitation_pressure_pa: float | None = BUSH_CAVITATION_PRESSURE_PA,
    curved_shear_moment: bool = False,
    flat_mixed_lubrication: bool = False,
    roughness_m: float = COMPOSITE_ROUGHNESS_M,
    curved_asperity: bool = True,
    asperity_params: AsperityParams | None = None,
    flat_asperity_params: AsperityParams | None = None,
    film_probe: Callable[[dict[str, object]], None] | None = None,
    cm_coupling: bool = True,
    inputs_declared: inputs.Resolved | None = None,
    declare_reason: str | None = None,
    allow_stale: bool = False,
    label: str = "integrate_rotor_bush_orbit",
    ledger: Callable[[float, list, dict], None] | None = None,
    _return_load_model: bool = False,
) -> RotorBushOrbit:
    """Integrate the 9-DOF rotor + two-piece bush EOM to its steady periodic orbit.

    Runs ``revolutions`` crank turns from the prescribed reference (all deviations
    zero, piece velocities set to the reference groove velocity so the stiff squeeze
    films start unloaded) and returns the final revolution sampled at ``samples``
    points. Uses the implicit stiff integrator (BDF) -- the squeeze films are very
    stiff. ``n_beta`` / ``n_s`` set the arc / slider line-grid resolution.

    ``seal_contact`` (default **True**) adds the rotor-cylinder sealing-line contact
    (compliant Hertz line contact + boundary friction, Section 4.15) to the rotor
    lateral and attitude EOM, so the crank-pin journal, the swing bush, and the cylinder
    contact share the load by their true stiffnesses. This is the **full methodology**:
    the seal engagement is driven by the centrifugal ``m_r omega^2 e``, so it scales with
    ``omega^2`` -- any operating-speed sweep MUST keep it on or the (speed-dependent)
    rotor-cylinder loss is missing entirely. Because the bush ties the rotor to the fixed
    vane, the free-floating reduced model
    (:func:`mochi.common.contact.integrate_sealing_contact`)
    under-predicts ``N_c`` ~2x; here the vane constraint loads the journal, which presses
    the rotor ~1 um deeper onto the bore. Set ``seal_contact=False`` only to isolate the
    bush films (no cylinder reaction); the seal diagnostics then stay empty/zero.

    ``suction_port_pressure_pa`` / ``discharge_port_pressure_pa`` / ``polytropic_exponent``
    set the port-timed chamber pressures (absolute) behind the gas load and the film
    boundaries; they default to the :mod:`mochi.common.chamber` constants, so a run at another
    operating condition passes them here together with ``recess_pressure_pa``. The gas
    load and the default chamber trace use the same ``bush`` as the films.

    The chamber and crank-side gas pressures are imposed as the bush-film boundary conditions
    (Section 4.11) UNCONDITIONALLY, in ABSOLUTE pressure. This was the opt-in
    ``gas_film_boundary`` flag until it was removed: defaulting to False, omitting it selected
    a model with no gas boundary -- and therefore no sealing land and no wetted region at all
    -- which is not a configuration of this machine, only of an earlier draft of it. The
    flat (vane-sealing) film runs a crank side->chamber drop (crank end at ``recess_pressure_pa``,
    outer end at the piece's own chamber -- IN=suction, OUT=compression), adding the Poiseuille
    gas bias and its throughflow leakage. The curved film runs the same way, one end on the
    crank-side channel and the other on the chamber-side opening, so it carries a drop too -- an
    earlier note here
    claiming it "stays in the bore region" predated the groove gas boundary and was wrong.

    The rest of the piece boundary comes with it: the gas-exposed strips of the cylindrical
    face, the two fillets and the dry end of the flat, each at the pressure of the opening it
    faces. Those close the surface, which absolute pressure requires -- with
    4.0 MPa subtracted they mostly evaluated to zero and the omission was invisible; in
    absolute pressure it is a ~90 N error on a 367 N gas load.

    ``cavitation_pressure_pa`` is the Gumbel floor for both bush films, absolute, defaulting to
    ``BUSH_CAVITATION_PRESSURE_PA`` (zero -- see there for the reasoning and for why it is a
    lower bound rather than an estimate). The journal film is untouched by this and keeps its
    own ambient floor.

    Passing ``None`` selects the **superseded** rule instead: the lowest pressure each film is
    connected to, ``min(recess, chamber)``, which varies with crank angle on the OUT piece.
    It is kept only so the two can be compared on one footing -- section 6.8 records why a
    constant is the defensible choice, and nothing should default to this.
    """

    geometry.validate()
    bush = SwingBush() if bush is None else bush
    bush.validate(geometry)
    if not (
        rotor_mass_kg > 0.0
        and rotor_inertia_kg_m2 > 0.0
        and piece_mass_kg > 0.0
        and journal_clearance_m > 0.0
    ):
        raise ValueError("Masses, inertia, and clearance must be positive.")
    if revolutions < 1 or samples < 8 or grid_samples < 16:
        raise ValueError("Need revolutions >= 1, samples >= 8, grid_samples >= 16.")
    require_recess_pressure(recess_pressure_pa)

    trace = build_cycle_trace(geometry, bush=bush) if trace is None else trace
    omega = geometry.angular_speed_rad_s
    throw = geometry.eccentricity_m
    lever = geometry.cutout_offset_m  # groove-centre lever from the rotor bore, l_g
    radius = bush.piece_outer_radius_m
    half_arc = bush.half_arc_rad()
    height = geometry.cylinder_height_m - 2.0 * AXIAL_CLEARANCE_M
    flat_gap, _ = film_thicknesses_m(geometry, bush)  # 10 um flat clearance c_f
    curved_gap = geometry.cutout_radius_m - radius  # 30 um concentric radial gap
    shift = bush.piece_shift_m
    full_flat = full_flat_contact_length_m(bush)  # 11.940 mm straight flat, fillet to fillet
    flat_half = 0.5 * full_flat
    flat_offset = bush.flat_offset_m
    cyl_height = geometry.cylinder_height_m  # Hertz line-contact length (full rotor axial)
    rotor_radius = geometry.rotor_radius_m  # lever for the seal-friction moment about O_b
    m_r, i_r, m_p = rotor_mass_kg, rotor_inertia_kg_m2, piece_mass_kg
    i_p = (
        _piece_inertia_about_centre(geometry, bush, piece_mass_kg)
        if piece_inertia_kg_m2 is None
        else piece_inertia_kg_m2
    )
    # Centre-of-mass offsets from the two reference points the EOMs are written about.
    # Rotor: CAD CM 0.074 mm from O_b, taken along -n_hat (ROTOR_CM_OFFSET_N_M / _TAU_M,
    # 2026-11-26); the simplified-section integral gave 2.1 mm and is no longer used.
    # Piece: the half-moon's CM sits ~5.6 mm outside the arc centre O_p, away from the vane.
    # Both are carried under ``cm_coupling`` (production); switching it off treats the
    # reference point as the CM, which is what the model did before 2026-09.
    if cm_coupling:
        rotor_cm_n, rotor_cm_tau = ROTOR_CM_OFFSET_N_M, ROTOR_CM_OFFSET_TAU_M
        piece_cm_out = (
            hypot(*bush_piece_mass_properties(geometry, 1.0, bush=bush).cg_offset_m) - shift
        )
    else:
        rotor_cm_n = rotor_cm_tau = piece_cm_out = 0.0

    # Greenwood-Tripp asperity parameters, one per bush face: the composite modulus E' is the
    # contact pair's (curved: SKH51 bush on the SKD11 roller groove, flat: SKH51 on the STS 440C
    # vane; mochi.common.contact, 2026-11-26). ``asperity_params`` / ``flat_asperity_params`` override
    # them for sensitivity runs only; production passes neither.
    asperity_curved = (
        asperity_params
        if asperity_params is not None
        else replace(BUSH_CURVED_ASPERITY, roughness_m=roughness_m)
    )
    asperity_flat = (
        flat_asperity_params
        if flat_asperity_params is not None
        else replace(BUSH_FLAT_ASPERITY, roughness_m=roughness_m)
    )
    asperity_curved.validate()
    asperity_flat.validate()

    # Preflight (docs/INPUT_REGISTRY_SPEC.md 6): the values this run is about to use, against
    # the registry for the declared (or inferred) case plus the declared overrides. Stops on an
    # undeclared deviation unless ``allow_stale``; the stamp goes onto the result.
    inputs_stamp = preflight.check(
        "film9",
        preflight.film9_used(
            geometry,
            bush,
            rotor_mass_kg=m_r,
            rotor_inertia_kg_m2=i_r,
            piece_mass_kg=m_p,
            piece_inertia_kg_m2=piece_inertia_kg_m2,
            journal_clearance_m=journal_clearance_m,
            seal_friction_coefficient=seal_friction_coefficient,
            recess_pressure_pa=recess_pressure_pa,
            suction_port_pressure_pa=suction_port_pressure_pa,
            discharge_port_pressure_pa=discharge_port_pressure_pa,
            polytropic_exponent=polytropic_exponent,
            cavitation_pressure_pa=cavitation_pressure_pa,
            asperity_curved=asperity_curved,
            asperity_flat=asperity_flat,
            rotor_cm_n_m=rotor_cm_n,
            rotor_cm_tau_m=rotor_cm_tau,
        ),
        declared=inputs_declared,
        declare_reason=declare_reason,
        allow_stale=allow_stale,
        label=label,
        recorded={
            "rpm": geometry.frequency_hz * 60.0,
            "revolutions": revolutions,
            "samples": samples,
            "grid_samples": grid_samples,
            "n_beta": n_beta,
            "n_s": n_s,
            "seal_contact": seal_contact,
            "curved_shear_moment": curved_shear_moment,
            "flat_mixed_lubrication": flat_mixed_lubrication,
            "curved_asperity": curved_asperity,
            "cm_coupling": cm_coupling,
        },
    )

    # What the film/contact solvers below actually take, handed to every probe record so an
    # offline re-solve uses these and never builds its own (spec 5).
    probe_params = preflight.probe_params(inputs_stamp, asperity_curved, asperity_flat)

    grid, gas_x, gas_y, gas_m, speed, suc_p, comp_p = _prescribe_gas(
        geometry,
        grid_samples,
        trace,
        bush,
        {
            "suction_port_pressure_pa": suction_port_pressure_pa,
            "discharge_port_pressure_pa": discharge_port_pressure_pa,
            "polytropic_exponent": polytropic_exponent,
        },
        recess_pressure_pa=recess_pressure_pa,
        land_mode="film",  # the curved film below carries the wetted land to the rotor
    )

    def gas_at(theta):
        wrapped = theta % FULL_TURN_RAD
        return (
            float(np.interp(wrapped, grid, gas_x)),
            float(np.interp(wrapped, grid, gas_y)),
            float(np.interp(wrapped, grid, gas_m)),
        )

    def journal_entrainment_at(theta):
        return float(np.interp(theta % FULL_TURN_RAD, grid, speed))

    def chamber_pressures_at(theta):
        """(suction, compression) absolute gas pressures bounding the vane at ``theta``."""
        wrapped = theta % FULL_TURN_RAD
        return (
            float(np.interp(wrapped, grid, suc_p)),
            float(np.interp(wrapped, grid, comp_p)),
        )

    # side, and index offsets of (x, y, phi) in the position block
    pieces = ((1.0, 3, 4, 5), (-1.0, 6, 7, 8))

    def environment_at(theta):
        """The prescribed, non-kinematic inputs at ``theta`` (:class:`frames.LoadEnvironment`)."""

        suction_pa, compression_pa = chamber_pressures_at(theta)
        return frames.LoadEnvironment(
            rotor_gas=gas_at(theta),
            suction_pa=suction_pa,
            compression_pa=compression_pa,
            flat_length_m=flat_contact_length_m(geometry, theta, bush),
            journal_entrainment_m_s=journal_entrainment_at(theta),
            journal_relative_speed_rad_s=journal_relative_speed_rad_s(geometry, theta),
            seal_slide_speed_m_s=(
                contact_sliding_speed_m_s(geometry, theta) if seal_contact else 0.0
            ),
        )

    def kinematic_state(theta, state):
        """The orbit state at ``theta`` as :class:`frames.KinematicState`, and phi_ref''."""

        e_jx, e_jy, dphi_r = state[0], state[1], state[2]
        ve_jx, ve_jy, dphi_r_dot = state[9], state[10], state[11]
        phi_ref, phi_dot_ref, phi_ddot_ref = _reference_attitude(geometry, theta)
        pin_b = frames.pin_body(throw, theta, omega)
        rotor = frames.BodyState(
            pin_b.x + e_jx,
            pin_b.y + e_jy,
            phi_ref + dphi_r,
            pin_b.vx + ve_jx,
            pin_b.vy + ve_jy,
            phi_dot_ref + dphi_r_dot,
        )
        bodies = {
            side: frames.BodyState(
                state[ix], state[iy], state[ip], state[ix + 9], state[iy + 9], state[ip + 9]
            )
            for side, ix, iy, ip in pieces
        }
        ks = frames.KinematicState(
            theta=theta,
            rotor=rotor,
            pieces=bodies,
            pin=pin_b,
            journal=((e_jx, e_jy), (ve_jx, ve_jy)),
        )
        return ks, phi_ddot_ref

    def evaluate(theta, state, *, want_films=False, ledger=None, totals=None):
        """Return the 9 accelerations (and optionally per-piece film diagnostics)."""

        ks, phi_ddot_ref = kinematic_state(theta, state)
        return evaluate_state(
            ks,
            environment_at(theta),
            phi_ddot_ref=phi_ddot_ref,
            want_films=want_films,
            ledger=ledger,
            totals=totals,
        )

    def evaluate_state(
        ks, env, *, phi_ddot_ref=0.0, want_films=False, ledger=None, totals=None
    ):
        """Loads and accelerations at any :class:`frames.KinematicState` (spec §3.2).

        ``ledger`` (a list) receives every load as a :class:`frames.LoadTerm` at the point
        where it is added to an equation of motion; ``totals`` (a dict) receives the per-body
        force and moment the equations actually got (``{on: (Fx, Fy, M)}``). Neither changes
        the result.
        """

        theta = ks.theta
        rotor, pin_b, vane, cyl = ks.rotor, ks.pin, ks.vane, ks.cylinder
        (e_jx, e_jy), (ve_jx, ve_jy) = ks.journal_offset()
        phi = rotor.phi
        phi_dot = rotor.omega
        n_hat, tau_hat = frames.roller_axes(phi)

        pin = pin_b.position
        bore = rotor.position
        groove, groove_dot = frames.groove_centre(rotor, lever)

        gx, gy = frames.vector_to_world(cyl, env.rotor_gas[:2])
        gm = env.rotor_gas[2]
        # The crank pin turns CLOCKWISE (theta advances clockwise) and the Ocvirk mapping is
        # counter-clockwise-positive, so the mean surface speed enters with a minus sign.
        entrain_j = -env.journal_entrainment_m_s
        f_jx, f_jy = _film_force_on_rotor(e_jx, e_jy, ve_jx, ve_jy, entrain_j, journal_clearance_m)

        flat_length = env.flat_length_m

        # Chamber gas pressures at the vane (for the flat-film gas boundary condition).
        # The piece is immersed in the crank-side gas (recess_pressure_pa) so the film pressures
        # are referenced to it; only the flat (vane-sealing) film sees a bore->chamber
        # drop, with the outer end at the piece's own chamber (IN=+x=suction,
        # OUT=-x=compression) and the inner end at the bore. Gauge-relative-to-bore, so
        # the uniform bore pressure drops out of the net piece force (divergence theorem).
        suction_pa, compression_pa = env.suction_pa, env.compression_pa

        def record(name, source, on, partner, fx, fy, moment, segment=None):
            ledger.append(
                frames.LoadTerm(
                    name, source, on, partner, (float(fx), float(fy)), float(moment), segment
                )
            )

        def record_reaction(name, source, on, on_point, partner, partner_point, fx, fy, moment):
            term = frames.LoadTerm(name, source, on, partner, (float(fx), float(fy)), float(moment))
            ledger.append(frames.reaction(term, partner_point, on_point))

        curved_reaction_x = 0.0
        curved_reaction_y = 0.0
        rotor_curved_moment = 0.0
        piece_accels = []
        films = []
        piece_detail = []  # per-piece (curved F, flat N, moments) for the sample diagnostics
        for side, piece in ks.pieces.items():
            x_k, y_k, phi_k = piece.x, piece.y, piece.phi
            vx_k, vy_k, vphi_k = piece.vx, piece.vy, piece.omega
            name = frames.body_name(side)

            # Curved film (piece OD in the rotor groove); ecc = O_p - O_h (world).
            ecc_x, ecc_y = x_k - groove[0], y_k - groove[1]
            ecc_dot_x, ecc_dot_y = vx_k - groove_dot[0], vy_k - groove_dot[1]
            arc_center = frames.face_centre_angle(side, phi_k)
            (u_x, u_y), _ = frames.face_axes(arc_center)
            # mean groove+piece spin about O_h
            entrainment_c = frames.mean_spin(rotor, piece)
            # Groove-relative-to-piece rotation shears the curved film (rotor swing drag).
            # Always the true relative spin: the film dissipates whether or not the model
            # couples that shear into the dynamics. ``curved_shear_moment`` gates the
            # COUPLING below, which is what it has always meant -- the friction loop
            # already counted curved loss with the flag off.
            shear_c = frames.relative_spin(of=rotor, relative_to=piece)

            # Curved-film gas boundary: the film lives on the sealing LAND, the full-height
            # rotor material between the groove's two openings -- the crank-side channel (4.0 MPa,
            # the reference) and the chamber-side blend (the piece's own chamber). Beyond the land
            # the arc faces gas, not oil, so restricting the film to the land IS the geometry.
            #
            # The land is defined in the PIECE-LOCAL frame with +local toward the chamber,
            # then mapped to world by `to_world`. Because the two pieces are mirror images
            # about the vane, that single mapping reproduces the mirror automatically -- and
            # it is also why the two ends swap which gas they open to: in world-ascending
            # order the IN piece meets the channel first, the OUT piece the chamber-side opening.
            face_start_c, face_end_c = arc_center - half_arc, arc_center + half_arc
            channel_first = side > 0.0  # IN: the channel is the ascending-order start
            chamber_c = suction_pa if side > 0.0 else compression_pa
            # ABSOLUTE pressure everywhere. Reynolds is linear in p, so subtracting a
            # constant from the boundary values AND the cavitation floor together is exactly
            # neutral -- but only over a CLOSED surface, and the piece surface was not closed
            # (the chamber-side opening and crank-side strips and the fillets were missing).
            # Subtracting the
            # 4.0 MPa crank side used to hide that, by zeroing most of what was left out. Working
            # in absolute pressure removes the hiding place, so the surface has to close.
            cav_c = (
                min(recess_pressure_pa, chamber_c)
                if cavitation_pressure_pa is None
                else cavitation_pressure_pa
            )
            # Wetted arc = rotor land AND piece face. The land turns with the rotor
            # (+-10.37 deg); the piece does not, so the overlap breathes over the cycle.
            # The intersection handles both mismatches at once: the land running off the
            # end of the piece (rotor material with no bush under it) and the piece face
            # running past the land (bush over a groove opening).
            land_start_c, land_end_c = rotor_land_interval(phi, side)
            beta_start_c = max(land_start_c, face_start_c)
            beta_end_c = min(land_end_c, face_end_c)
            if beta_end_c <= beta_start_c:
                raise ValueError(
                    "The sealing land no longer overlaps the piece face: the piece has left "
                    "the groove, which no film or contact in this model can represent."
                )
            gas_start_c = recess_pressure_pa if channel_first else chamber_c
            gas_end_c = chamber_c if channel_first else recess_pressure_pa

            # The FILM stops where the surfaces touch; the CONTACT below keeps the full
            # land. Narrowing here and not there is the whole change: the load the film gives
            # up at the closure is the load Greenwood-Tripp picks up.
            film_start_c, film_end_c = open_film_interval(
                ecc_x, ecc_y, curved_gap, _MIN_FILM_M, beta_start_c, beta_end_c
            )
            arc = _curved_film_on_piece(
                ecc_x,
                ecc_y,
                ecc_dot_x,
                ecc_dot_y,
                entrainment_c,
                film_start_c,
                film_end_c,
                radius,
                height,
                curved_gap,
                n_beta,
                shear_speed=shear_c,
                pressure_start_pa=gas_start_c,
                pressure_end_pa=gas_end_c,
                cavitation_pressure_pa=cav_c,
            )
            fc_x, fc_y = arc.force_x_n, arc.force_y_n  # on the piece

            # Flat film (piece flat on the vane) in the vane's axes: approach across the vane,
            # slide along it, both relative to the vane (frames.across_vane /
            # flat_slide_along_vane; the vane is fixed in every analysis, so these are the
            # piece's own x, v_x and v_y). The pad's ``s`` runs from -L/2 (inner, radially
            # toward O, the crank end) to +L/2 (outer, toward the chamber), so pressure_start
            # is the crank side and pressure_end the chamber.
            x_across, vx_across = frames.across_vane(piece, vane)
            slide = frames.flat_slide_along_vane(of=piece, relative_to=vane)
            approach = frames.flat_approach(side, x_across, shift)  # 0 at x_k = side * shift
            approach_rate = frames.flat_approach_rate(side, vx_across)
            outer_pa = chamber_c
            # Gumbel floor, absolute -- BUSH_CAVITATION_PRESSURE_PA, see there for why it
            # is a constant and why zero is a lower bound rather than an estimate.
            #
            # The rule this replaced read the floor off the film's own boundary,
            # min(crank side, chamber), on the argument that refrigerant-saturated oil cannot
            # hold a pressure below its feed. That argument needs the dissolved-gas
            # content to track the boundary within a revolution, and the diffusion time
            # across the film is two to three orders above the cycle. The journal film
            # keeps its ambient floor and is NOT changed here: both of its ends sit at the
            # 4.0 MPa crank side, so "the pressure it is connected to" is unambiguous there
            # (PHYSICS.md 4.10). For the bush films it never was -- one end faces the
            # crank side and the other the chamber -- which is what made the old rule vary
            # with crank angle.
            cav_f = (
                min(recess_pressure_pa, chamber_c)
                if cavitation_pressure_pa is None
                else cavitation_pressure_pa
            )
            # The wetted flat is not centred on the piece flat: near BDC its bottom overhangs
            # the vane's tip round and goes dry. ``s`` is measured from the centre of the
            # WHOLE flat (2026-12-03), so the approach stays the one at the flat centre and
            # the pad sits at ``wet_offset -+ L_f(theta)/2``; the film and asperity moments
            # come back about the flat centre, which is O_p's foot along v.
            dry_flat = frames.dry_flat_length(full_flat, flat_length)
            wet_offset = frames.wet_offset(full_flat, flat_length)
            # The pad tilt is piece-local and mirrored, like the approach (frames.flat_tilt).
            # The film moment H*int(p s ds) is about that local tilt, so it maps back to the
            # world (counter-clockwise) piece moment with the same factor -side. Before
            # 2026-10-10 both pieces passed +phi_k and added the moment unmirrored, which is
            # right on OUT and inverted the wedge and its moment on IN.
            flat_tilt = frames.flat_tilt(side, phi_k - vane.phi)
            flat_tilt_rate = frames.flat_tilt(side, vphi_k - vane.omega)
            slider = _flat_film_on_piece(
                approach,
                flat_tilt,
                approach_rate,
                flat_tilt_rate,
                slide,
                flat_length,
                height,
                flat_gap,
                n_s,
                pressure_start_pa=recess_pressure_pa,
                pressure_end_pa=outer_pa,
                cavitation_pressure_pa=cav_f,
                pad_centre=wet_offset,
            )
            # Exactly along the flat's outward normal ``u``, not along world x: at the
            # piece attitude phi_k that is the difference between a closed surface and one
            # that leaks a small transverse force.
            #
            # ** The mirror is x -> -x, so `cos(arc_center)` here IS the side factor. **
            # `arc_center` is 0 on IN and pi on OUT, so u = (cos, sin)(arc_center) comes out
            # +x_hat and -x_hat -- and "away from the vane" genuinely is mirrored, because the
            # pieces sit on opposite faces of it. No explicit `side` is needed, and the
            # original `f_flat = side * N` was replaced by this for exactly that reason.
            #
            # It does NOT generalise to the tangential direction. "Along the vane toward the
            # chamber-side opening" is +y on BOTH pieces -- it is not mirrored -- while the tangent
            # read off
            # the same angle, t = (-sin, cos)(arc_center), is +y on IN and -y on OUT. Anything
            # along t therefore needs `side` to undo a mirror that does not belong there.
            f_flat_x = slider.normal_force_n * u_x
            f_flat_y = slider.normal_force_n * u_y
            # The film moment is about the flat centre; a normal force along u has no arm
            # from O_p across the flat (O_p and the flat centre differ only along u), so it
            # is also the moment about O_p.
            flat_film_moment = frames.flat_moment_to_world(side, slider.moment_nm)

            # Mixed lubrication (both films): Greenwood-Tripp asperity contact carries part of
            # the load by SHARING with the hydrodynamic film, from the *real* (unclamped)
            # separation -- a compliant contact replacing the hard clamps. Flat pad: acts off
            # the vane (+ tilt-restoring moment). Curved arc: acts radially inward on the piece
            # (resists the eccentricity), with an equal-opposite reaction on the rotor groove.
            asp_force = asp_moment = 0.0
            asp_fx = asp_fy = 0.0
            asp_c_x = asp_c_y = asp_c_load = 0.0
            if flat_mixed_lubrication:
                asp_force, asp_moment = _flat_asperity_contact(
                    approach,
                    flat_tilt,
                    flat_gap,
                    asperity_flat,
                    flat_length,
                    height,
                    n_s,
                    pad_centre=wet_offset,
                )
                asp_fx = asp_force * u_x
                asp_fy = asp_force * u_y
                asp_moment = frames.flat_moment_to_world(side, asp_moment)  # as the film
                if curved_asperity:
                    # On the wetted arc, not the whole face: outside the land the rotor has
                    # an opening, and there is no material there to touch.
                    asp_c_x, asp_c_y, asp_c_load = _curved_asperity_contact(
                        ecc_x,
                        ecc_y,
                        beta_start_c,
                        beta_end_c,
                        radius,
                        height,
                        curved_gap,
                        asperity_curved,
                        n_beta,
                    )

            # ---- Tangential (friction) forces on the piece -------------------------------
            # These were computed for POWER and thrown away, never fed back as forces. That
            # left the piece with no in-plane resistance along the vane at all -- which is the
            # one axis it actually travels on, out to the land's chamber-side edge (Section 6.5).
            # All four use the same expressions as the friction loop below, so power and force
            # cannot drift apart.
            #
            # Flat pad: the vane is fixed, so both the Couette drag and the asperity-borne
            # boundary friction oppose the piece's slide. They act on the flat face, a lever
            # ``flat_offset`` from O_p along the outward normal u, so each also torques the
            # piece; with the tangent perpendicular to u, r x F reduces to ``flat_offset * F_t``.
            #
            # ``asp_force`` is zero unless mixed lubrication is on, so this covers both.
            fric_fx, fric_fy, fric_moment = _flat_tangential_on_piece(
                side, arc_center, flat_offset, slider.shear_force_n, asp_force, slide
            )
            # Curved land: the rotor swings past the piece at ``shear_c``. The film's Couette
            # traction is a force here, not just a moment, because the land is a partial arc.
            # Boundary friction scales with the DISTRIBUTED asperity load (see
            # _curved_asperity_contact); its resultant is the normal resultant turned 90 deg
            # into the drag direction, while its moment does not cancel at all.
            shear_fx = arc.shear_force_x_n if curved_shear_moment else 0.0
            shear_fy = arc.shear_force_y_n if curved_shear_moment else 0.0
            shear_m = arc.shear_moment_nm if curved_shear_moment else 0.0
            # Poiseuille part of that shear: the groove wall takes it in the SAME direction as
            # the piece (see the rotor reaction below).
            pois_fx = arc.poiseuille_force_x_n if curved_shear_moment else 0.0
            pois_fy = arc.poiseuille_force_y_n if curved_shear_moment else 0.0
            pois_m = arc.poiseuille_moment_nm if curved_shear_moment else 0.0
            fric_fx += shear_fx
            fric_fy += shear_fy
            fric_moment += shear_m
            drag = shear_c / hypot(shear_c, _FRICTION_SPIN_REF_RAD_S)
            curved_boundary_x = drag * FLAT_BOUNDARY_COEFF * asp_c_y
            curved_boundary_y = -drag * FLAT_BOUNDARY_COEFF * asp_c_x
            fric_fx += curved_boundary_x
            fric_fy += curved_boundary_y
            fric_moment += drag * FLAT_BOUNDARY_COEFF * asp_c_load * radius

            # The rest of the piece surface: the two gas-exposed strips of the cylindrical
            # face, the two fillets, and the dry end of the flat. None of them carries a
            # film, so each sits at the pressure of the opening it faces, and each is one
            # call to uniform_pressure_segment -- endpoints only, no discretisation.
            #
            # Leaving them out is what a relative-pressure field concealed: with 4.0 MPa
            # subtracted, most of them evaluated to zero. In absolute pressure the omission
            # is a ~90 N force on a 367 N gas load, so this is not bookkeeping.
            corners = piece_contour_points(
                (x_k, y_k),
                arc_center,
                side,
                radius,
                half_arc,
                beta_start_c,
                beta_end_c,
                flat_offset,
                flat_half,
                dry_flat,
            )
            gas_fx = gas_fy = gas_moment = 0.0
            wet_first = channel_first  # IN walks the wetted flat before the dry strip
            for pressure_pa, start_key, end_key, segment in (
                # face strip, start end
                (gas_start_c, "face_start", "land_start",
                 (f"{name}:curved", face_start_c, beta_start_c)),
                # face strip, end end
                (gas_end_c, "land_end", "face_end", (f"{name}:curved", beta_end_c, face_end_c)),
                # fillet, end end / start end (each a whole fillet)
                (gas_end_c, "face_end", "flat_end", (f"{name}:fillet_end", 0.0, 1.0)),
                (gas_start_c, "flat_start", "face_start", (f"{name}:fillet_start", 0.0, 1.0)),
                (
                    recess_pressure_pa,  # dry flat, always the low-y crank end
                    "flat_dry" if wet_first else "flat_end",
                    "flat_start" if wet_first else "flat_dry",
                    # along the vane toward the chamber (+y), from the flat centre
                    (f"{name}:flat", -flat_half, -flat_half + dry_flat),
                ),
            ):  # fmt: skip
                seg_fx, seg_fy, seg_m = uniform_pressure_segment(
                    pressure_pa, height, corners[start_key], corners[end_key], (x_k, y_k)
                )
                gas_fx += seg_fx
                gas_fy += seg_fy
                gas_moment += seg_m
                if ledger is not None:
                    record(
                        f"piece_gas_{start_key}_{end_key}", "gas", name, None,
                        seg_fx, seg_fy, seg_m, segment,
                    )  # fmt: skip

            # Piece equations of motion (absolute world frame). Every stretch of the piece
            # boundary is now accounted for -- curved film on the land, flat film on the
            # wetted flat, prescribed gas on the five strips between them -- so a uniform
            # pressure over the whole surface produces exactly zero net load, which is the
            # test this assembly has to pass.
            piece_fx = fc_x + asp_c_x + f_flat_x + asp_fx + gas_fx + fric_fx
            piece_fy = fc_y + asp_c_y + f_flat_y + asp_fy + gas_fy + fric_fy
            piece_m = flat_film_moment + asp_moment + gas_moment + fric_moment
            piece_accels.append(
                rigid_body_accelerations(
                    m_p,
                    i_p,
                    piece_fx,
                    piece_fy,
                    piece_m,
                    piece_cm_out * u_x,
                    piece_cm_out * u_y,
                    vphi_k,
                )
            )
            if totals is not None:
                totals[name] = (piece_fx, piece_fy, piece_m)

            # Rotor reaction on the groove at O_h, lever (O_h - O_b) = l_g * n. The film pressure,
            # the Couette shear and the asperity contact act equally and oppositely on the
            # groove: the film shear and the boundary friction are the rotor dragging the
            # piece, so the piece drags the rotor back. The Poiseuille shear does NOT: the
            # pressure-driven flow drags both walls down the gradient, with the same traction
            # -(h/2) dp/dx, and the end gas pushing on the film supplies the difference
            # (2026-11-26; before, the rotor took it with the opposite sign). So the groove
            # takes -(everything else) + the Poiseuille part. (The flat pad's tangential terms
            # have no rotor reaction: they land on the vane, which is fixed in the cylinder.)
            curved_x = fc_x + asp_c_x + shear_fx + curved_boundary_x
            curved_y = fc_y + asp_c_y + shear_fy + curved_boundary_y
            react_x = -(curved_x - pois_fx) + pois_fx
            react_y = -(curved_y - pois_fy) + pois_fy
            curved_reaction_x += react_x
            curved_reaction_y += react_y
            rotor_curved_moment += (lever * n_hat[0]) * react_y - (lever * n_hat[1]) * react_x
            rotor_curved_moment += -(shear_m - pois_m) + pois_m
            rotor_curved_moment -= drag * FLAT_BOUNDARY_COEFF * asp_c_load * radius

            if ledger is not None:
                lx, ly = lever * n_hat[0], lever * n_hat[1]  # O_h - O_b

                def on_rotor(term_name, source, fx, fy, couple, segment=None, _p=name, _l=(lx, ly)):
                    # applied at the groove centre O_h, plus a couple
                    record(
                        term_name, source, "rotor", _p, fx, fy, _l[0] * fy - _l[1] * fx + couple,
                        segment,
                    )  # fmt: skip

                curved_seg = (f"{name}:curved", film_start_c, film_end_c)
                rotor_seg = ("rotor:groove", film_start_c, film_end_c)
                land_seg = (f"{name}:curved", beta_start_c, beta_end_c)
                record("curved_film_pressure", "film_pressure", name, "rotor",
                       fc_x, fc_y, 0.0, curved_seg)
                on_rotor("curved_film_pressure", "film_pressure", -fc_x, -fc_y, 0.0, rotor_seg)
                record("curved_asperity", "asperity", name, "rotor",
                       asp_c_x, asp_c_y, 0.0, land_seg)
                on_rotor("curved_asperity", "asperity", -asp_c_x, -asp_c_y, 0.0,
                         ("rotor:groove", beta_start_c, beta_end_c))
                cou_x, cou_y, cou_m = shear_fx - pois_fx, shear_fy - pois_fy, shear_m - pois_m
                record("curved_couette", "couette", name, "rotor", cou_x, cou_y, cou_m, curved_seg)
                on_rotor("curved_couette", "couette", -cou_x, -cou_y, -cou_m, rotor_seg)
                record("curved_poiseuille", "poiseuille", name, "rotor",
                       pois_fx, pois_fy, pois_m, curved_seg)
                # same direction on the groove wall (the end gas supplies the difference)
                on_rotor("curved_poiseuille", "poiseuille", pois_fx, pois_fy, pois_m, rotor_seg)
                cb_m = drag * FLAT_BOUNDARY_COEFF * asp_c_load * radius
                record("curved_boundary_friction", "friction", name, "rotor",
                       curved_boundary_x, curved_boundary_y, cb_m, land_seg)
                on_rotor("curved_boundary_friction", "friction",
                         -curved_boundary_x, -curved_boundary_y, -cb_m,
                         ("rotor:groove", beta_start_c, beta_end_c))

                # Flat face: wetted pad along the vane toward the chamber (+y), from the flat
                # centre.
                flat_seg = (
                    f"{name}:flat", wet_offset - 0.5 * flat_length, wet_offset + 0.5 * flat_length
                )
                vane_seg = ("vane:side" + ("+1" if side > 0.0 else "-1"),) + flat_seg[1:]
                op, vp = (x_k, y_k), vane.position
                record("flat_film_pressure", "film_pressure", name, "vane",
                       f_flat_x, f_flat_y, flat_film_moment, flat_seg)
                record_reaction("flat_film_pressure", "film_pressure", name, op, "vane", vp,
                                f_flat_x, f_flat_y, flat_film_moment)
                record("flat_asperity", "asperity", name, "vane",
                       asp_fx, asp_fy, asp_moment, flat_seg)
                record_reaction("flat_asperity", "asperity", name, op, "vane", vp,
                                asp_fx, asp_fy, asp_moment)
                (_, _), (v_x, v_y) = frames.face_axes(arc_center)
                tan_x, tan_y = side * v_x, side * v_y
                bnd_t = -FLAT_BOUNDARY_COEFF * asp_force * (
                    slide / hypot(slide, _FRICTION_SLIDE_REF_M_S)
                )
                for term_name, source, f_t in (
                    ("flat_couette", "couette", slider.couette_force_n),
                    ("flat_poiseuille", "poiseuille", slider.poiseuille_force_n),
                    ("flat_boundary_friction", "friction", bnd_t),
                ):
                    fx, fy, m = f_t * tan_x, f_t * tan_y, flat_offset * side * f_t
                    record(term_name, source, name, "vane", fx, fy, m, flat_seg)
                    if source == "poiseuille":
                        # same direction on the vane wall
                        record(term_name, source, "vane", name, fx, fy,
                               frames.transfer_moment(m, (fx, fy), op, vp), vane_seg)
                    else:
                        record_reaction(term_name, source, name, op, "vane", vp, fx, fy, m)
            # fmt: skip

            if want_films:
                # The film's own ``min_separation_m`` is now the minimum over the NARROWED
                # arc, so it saturates at the closure threshold and stops being a measurement.
                # The wear-margin number is the true gap over the whole land, closure included,
                # which is what the contact sees -- take it from there.
                curved_separation = float(
                    np.min(
                        frames.curved_gap(
                            np.linspace(beta_start_c, beta_end_c, n_beta), ecc_x, ecc_y, curved_gap
                        )
                    )
                )
                films.append(
                    (
                        arc.min_film_thickness_m,
                        slider.min_film_thickness_m,
                        curved_separation,
                        slider.min_separation_m,
                    )
                )
                piece_detail.append(
                    (
                        fc_x,  # curved-film force on the piece, x (world)
                        fc_y,  # curved-film force on the piece, y (world)
                        slider.normal_force_n,  # flat-film normal force (off the vane)
                        flat_film_moment,  # flat-film (slider) moment about O_p, world
                        shear_m,  # curved-film shear moment about O_p (as applied)
                        asp_force,  # asperity contact normal force (mixed lubrication)
                        asp_moment,  # asperity contact moment about O_p
                        # The friction loop reads these instead of re-deriving them. It used
                        # to re-derive all three, and all three had drifted: the viscous loss
                        # from mu*u^2/h_min instead of the solvers' integral(dx/h), and the
                        # asperity load from an approach missing the wetted-pad shift the EOM
                        # applies. One film cannot have two force laws and one energy.
                        arc.couette_dissipation_w,
                        arc.poiseuille_dissipation_w,
                        slider.couette_dissipation_w,
                        slider.poiseuille_dissipation_w,
                        asp_c_load,
                    )
                )
                if film_probe is not None:
                    # Exact solver inputs for this piece at this crank angle, so an offline
                    # study (e.g. re-solving under a different cavitation floor) reproduces
                    # the production code path instead of re-deriving the state and risking a
                    # sign slip. See scripts/export_cavitation_study.py.
                    film_probe(
                        {
                            "theta_rad": theta,
                            "params": probe_params,
                            "side": side,
                            # Rotor attitude, so an offline study can rebuild the sealing
                            # land (``rotor_land_interval``) rather than back it out of the
                            # narrowed interval below -- which is impossible on the frames
                            # where the land does not bind.
                            "phi_rotor": phi,
                            "flat": {
                                # Exactly as handed to the solver, so an offline study
                                # reproduces the production call: the approach at the flat
                                # centre and the wetted-pad centre ``pad_centre`` (s from the
                                # flat centre, 2026-12-03). Records made before that carry the
                                # approach shifted to the pad centre and no ``pad_centre``;
                                # replaying them with pad_centre = 0 reproduces them too.
                                "approach": approach,
                                "pad_centre": wet_offset,
                                "tilt": flat_tilt,
                                "approach_rate": approach_rate,
                                "tilt_rate": flat_tilt_rate,
                                "slide_speed": slide,
                                "length": flat_length,
                                "height": height,
                                "clearance": flat_gap,
                                "n_s": n_s,
                                "pressure_start_pa": recess_pressure_pa,
                                "pressure_end_pa": outer_pa,
                                "cavitation_pressure_pa": cav_f,
                            },
                            "curved": {
                                "ecc_x": ecc_x,
                                "ecc_y": ecc_y,
                                "ecc_dot_x": ecc_dot_x,
                                "ecc_dot_y": ecc_dot_y,
                                "entrainment": entrainment_c,
                                # The interval actually handed to the FILM solver -- the
                                # land narrowed to where the surfaces are still apart. An
                                # offline study must re-solve on this one; re-solving on the
                                # land raises, because the film really has ended before it.
                                "beta_start": film_start_c,
                                "beta_end": film_end_c,
                                # The sealing land itself, before that narrowing: the interval
                                # the CONTACT runs on, and the extent any land-referenced plot
                                # axis should use. Equal to the pair above wherever the film
                                # has not closed, which is most of the cycle.
                                "land_start": beta_start_c,
                                "land_end": beta_end_c,
                                # ... and the piece's own arc centre, which is the origin
                                # any exported relative coordinate should use: it does not
                                # move with the land, so a plot axis built on it stays put.
                                "piece_center": arc_center,
                                "radius": radius,
                                "height": height,
                                "gap": curved_gap,
                                "n_beta": n_beta,
                                "shear_speed": shear_c,
                                "pressure_start_pa": gas_start_c,
                                "pressure_end_pa": gas_end_c,
                                "cavitation_pressure_pa": cav_c,
                            },
                            # The strips of the piece boundary that carry gas rather than
                            # oil: the two exposed ends of the cylindrical face, the two
                            # fillets, and the dry end of the flat. Recorded so their size
                            # can be read off directly -- they are the term that closing
                            # the surface added, and the one the land sweep will move.
                            "gas": {
                                "force_x_n": gas_fx,
                                "force_y_n": gas_fy,
                                "moment_nm": gas_moment,
                                "chamber_pressure_pa": chamber_c,
                                "mouth_patch_rad": max(face_end_c - beta_end_c, 0.0)
                                if channel_first
                                else max(beta_start_c - face_start_c, 0.0),
                                "channel_patch_rad": max(beta_start_c - face_start_c, 0.0)
                                if channel_first
                                else max(face_end_c - beta_end_c, 0.0),
                                "wetted_rad": beta_end_c - beta_start_c,
                                "dry_flat_m": dry_flat,
                            },
                            # Every force on the piece, world frame, exactly as summed into
                            # its equation of motion above -- so an offline balance closes
                            # to m_p * accel without re-deriving any term.
                            "forces": {
                                "curved_film": (fc_x, fc_y),
                                "curved_asperity": (asp_c_x, asp_c_y),
                                "flat_film": (f_flat_x, f_flat_y),
                                "flat_asperity": (asp_fx, asp_fy),
                                "gas": (gas_fx, gas_fy),
                                "flat_tangential": (
                                    fric_fx - shear_fx - curved_boundary_x,
                                    fric_fy - shear_fy - curved_boundary_y,
                                ),
                                "curved_shear": (shear_fx, shear_fy),
                                "curved_boundary": (curved_boundary_x, curved_boundary_y),
                                "mass_kg": m_p,
                                "accel": piece_accels[-1][:2],
                                "velocity": (vx_k, vy_k),
                                "position": (x_k, y_k),
                                "groove": groove,
                            },
                        }
                    )

        # Optional rotor-cylinder sealing contact (compliant Hertz line contact + boundary
        # friction), ported from mochi.common.contact. The OD touches the bore where the
        # rotor is farthest out: penetration = |O_b - O| - throw (R_cyl - R_r = throw), normal
        # along u = (O_b - O)/|O_b - O| (radially inward reaction), friction tangential at
        # O_b + R_r u.
        seal_fx = seal_fy = seal_moment = seal_load = 0.0
        if seal_contact:
            bore_rel = (bore[0] - cyl.x, bore[1] - cyl.y)
            bore_r = hypot(bore_rel[0], bore_rel[1])
            u_sx, u_sy = bore_rel[0] / bore_r, bore_rel[1] / bore_r
            overlap = bore_r - throw
            softened = 0.5 * (overlap + hypot(overlap, contact_smoothing_m))  # smooth max(.,0)
            seal_load = hertz_line_contact_force_n(softened, cyl_height, coeff=SEAL_PALMGREN_COEFF)
            # v_slide is the rotor surface speed along t = z x u (the cylinder is fixed), so the
            # friction on the rotor is -mu N sgn(v) t and its moment -R_r mu N sgn(v): it opposes
            # the slide. Until 2026-11-23 the sign here was reversed (+mu N sgn(v) t), so the
            # friction did positive work on the rotor at every crank angle (PHYSICS.md 4.14).
            # v_slide is the PRESCRIBED sliding speed (LoadEnvironment), not the state's.
            fric = seal_friction_coefficient * seal_load * copysign(1.0, env.seal_slide_speed_m_s)
            seal_fx = -seal_load * u_sx - fric * (-u_sy)
            seal_fy = -seal_load * u_sy - fric * u_sx
            seal_moment = -rotor_radius * fric  # friction lever R_r about O_b (normal: 0)
            if ledger is not None:
                cp = cyl.position
                record("seal_normal", "seal", "rotor", "cylinder",
                       -seal_load * u_sx, -seal_load * u_sy, 0.0)
                record_reaction("seal_normal", "seal", "rotor", bore, "cylinder", cp,
                                -seal_load * u_sx, -seal_load * u_sy, 0.0)
                record("seal_friction", "friction", "rotor", "cylinder",
                       -fric * (-u_sy), -fric * u_sx, seal_moment)
                record_reaction("seal_friction", "friction", "rotor", bore, "cylinder", cp,
                                -fric * (-u_sy), -fric * u_sx, seal_moment)
        # fmt: skip

        # Rotor EOMs about the bore centre O_b, solved for the ABSOLUTE bore acceleration
        # and attitude acceleration (coupled through the CM offset under ``cm_coupling``):
        #   m_r a_B = F_gas + F_journal + sum(-F_c) + F_seal          (+ CM terms)
        #   I_r phi'' = M_gas + M_fric + curved + seal                 (+ CM terms)
        # then back to the deviation states: e_c'' = a_B - O_c'' = a_B + omega^2 O_c (constant
        # crank speed), dphi_r'' = phi'' - phi_ddot_ref.
        eps_j = min(hypot(e_jx, e_jy) / journal_clearance_m, _MAX_ECCENTRICITY_RATIO)
        # PRESCRIBED pin-rotor relative spin (LoadEnvironment), not the state's.
        omega_rel = env.journal_relative_speed_rad_s
        # The pin slides clockwise relative to the bore at every crank angle (shaft speed >>
        # rotor swing), so the journal shear drags the rotor clockwise: a fixed sign, not
        # one that follows the rotor's own swing direction.
        m_fric = -eccentric_friction_torque_nm(eps_j, omega_rel)
        rotor_fx = gx + f_jx + curved_reaction_x + seal_fx
        rotor_fy = gy + f_jy + curved_reaction_y + seal_fy
        rotor_m = gm + m_fric + rotor_curved_moment + seal_moment
        a_bx, a_by, phi_ddot = rigid_body_accelerations(
            m_r,
            i_r,
            rotor_fx,
            rotor_fy,
            rotor_m,
            rotor_cm_n * n_hat[0] + rotor_cm_tau * tau_hat[0],
            rotor_cm_n * n_hat[1] + rotor_cm_tau * tau_hat[1],
            phi_dot,
        )
        if totals is not None:
            totals["rotor"] = (rotor_fx, rotor_fy, rotor_m)
        if ledger is not None:
            record("rotor_gas", "gas", "rotor", None, gx, gy, gm)
            record("journal_film_pressure", "journal", "rotor", "pin", f_jx, f_jy, 0.0)
            record_reaction("journal_film_pressure", "journal", "rotor", bore, "pin", pin,
                            f_jx, f_jy, 0.0)
            record("journal_friction", "friction", "rotor", "pin", 0.0, 0.0, m_fric)
            record_reaction("journal_friction", "friction", "rotor", bore, "pin", pin,
                            0.0, 0.0, m_fric)
        # fmt: skip
        acc_e_jx = a_bx + omega * omega * pin[0]
        acc_e_jy = a_by + omega * omega * pin[1]
        acc_dphi_r = phi_ddot - phi_ddot_ref

        accels = [
            acc_e_jx,
            acc_e_jy,
            acc_dphi_r,
            piece_accels[0][0],
            piece_accels[0][1],
            piece_accels[0][2],
            piece_accels[1][0],
            piece_accels[1][1],
            piece_accels[1][2],
        ]
        if want_films:
            # Force breakdown for the seal-coupling diagnostics: gas, journal film, bush
            # reaction sum(-F_c), seal contact (vector + N_c magnitude), centrifugal.
            forces = (
                gx,
                gy,
                f_jx,
                f_jy,
                curved_reaction_x,
                curved_reaction_y,
                seal_fx,
                seal_fy,
                seal_load,
                m_r * omega * omega * pin[0],
                m_r * omega * omega * pin[1],
            )
            # Rotor moments about O_b: gas, eccentric journal friction, curved bush
            # reaction, seal-contact friction (all N*m, same sign convention as the EOM).
            moments = (gm, m_fric, rotor_curved_moment, seal_moment)
            return accels, films, forces, moments, piece_detail
        return accels

    def rhs(t, state):
        theta = omega * t
        accels = evaluate(theta, state)
        return list(state[9:]) + accels

    if _return_load_model:
        return LoadModel(environment_at, kinematic_state, evaluate_state, evaluate, inputs_stamp)

    # --- Initial condition: the prescribed reference at the start angle ---

    start_theta = grid[1]  # first separated angle after the seal-over seam
    ref = prescribed_state(geometry, start_theta)
    groove_y0 = ref.cutout_center_m[1]
    phi0, ref_rate, _ = _reference_attitude(geometry, start_theta)
    # Reference groove velocity O_h' = O_c' + l_g phi_ref' tau, computed with the SAME
    # expression the RHS uses; the pieces start matching it so the stiff squeeze films
    # begin unloaded (ecc_dot = O_p' - O_h' = 0 at t_start).
    pin0 = frames.pin_body(throw, start_theta, omega)
    _, (groove_vx0, groove_vy0) = frames.groove_centre(
        frames.BodyState(pin0.x, pin0.y, phi0, pin0.vx, pin0.vy, ref_rate), lever
    )

    # Warm-start the flat-film mixed contact: without it the gas load slowly drains the
    # 10 um film to its near-contact equilibrium over ~15 revolutions (a squeeze-limited
    # transient). The Greenwood-Tripp contact stiffens steeply near ~sigma, so a gas-loaded
    # pad settles at h ~ 1-2 sigma; start each loaded piece at 1.5 sigma to skip the slow
    # transient (the integration refines the exact value). Reference (unloaded) IC otherwise.
    x_in0, x_out0 = shift, -shift
    if flat_mixed_lubrication:
        suc0, comp0 = chamber_pressures_at(start_theta)
        h_eq = min(max(1.5 * asperity_flat.roughness_m, _MIN_FILM_M), flat_gap)

        def _approach_eq(chamber_pa):
            dp = abs(chamber_pa - recess_pressure_pa)
            return 0.0 if dp <= 0.0 else (flat_gap - h_eq)

        x_in0 = shift - _approach_eq(suc0)
        x_out0 = -(shift - _approach_eq(comp0))

    state0 = [
        0.0,  # e_jx
        0.0,  # e_jy
        0.0,  # dphi_r
        x_in0,  # x_IN (warm-started under the gas load when flat mixed)
        groove_y0,  # y_IN
        0.0,  # phi_IN
        x_out0,  # x_OUT
        groove_y0,  # y_OUT
        0.0,  # phi_OUT
        0.0,  # e_jx'
        0.0,  # e_jy'
        0.0,  # dphi_r'
        groove_vx0,  # x_IN'
        groove_vy0,  # y_IN'
        0.0,  # phi_IN'
        groove_vx0,  # x_OUT'
        groove_vy0,  # y_OUT'
        0.0,  # phi_OUT'
    ]

    t_start = start_theta / omega
    period = 1.0 / geometry.frequency_hz
    t_end = t_start + revolutions * period
    t_eval = cycle_sample_times(t_end, period, samples, t_start)

    # The squeeze films make the piece velocity modes extremely stiff (a fast,
    # overdamped ~3e-8 s eigenvalue). A uniformly tight ``atol`` pins BDF to that
    # timescale forever; a *loose* absolute tolerance on the 9 velocity states (they
    # are only a means to the positions) lets BDF step over the decayed fast mode,
    # while the positions -- the eccentricities and films we report -- stay tight.
    if atol is None:
        atol = np.full(18, 1.0e-10)
        atol[0:2] = 1.0e-11  # rotor bore eccentricity (sub-nm)
        atol[9:18] = velocity_atol  # loose on all 9 velocities
    solution = solve_ivp(
        rhs,
        (t_start, t_end),
        state0,
        method="BDF",
        t_eval=t_eval,
        rtol=rtol,
        atol=atol,
    )
    if not solution.success:
        raise RuntimeError(f"Rotor-bush orbit integration failed: {solution.message}")

    y = solution.y
    angles = (omega * t_eval) % FULL_TURN_RAD

    # Re-evaluate the films at each output sample for the min-film / friction diagnostics.
    in_curved = np.empty(samples)
    in_flat = np.empty(samples)
    out_curved = np.empty(samples)
    out_flat = np.empty(samples)
    # True separations (pre-floor); the solved films above saturate at _MIN_FILM_M.
    in_curved_sep = np.empty(samples)
    in_flat_sep = np.empty(samples)
    out_curved_sep = np.empty(samples)
    out_flat_sep = np.empty(samples)
    curved_ecc_ratio = np.empty(samples)
    # Every friction aggregate is derived from this one table after the loop, so no total
    # can drift from the parts it is supposed to be made of.
    piece_loss = {name: np.zeros((samples, 2)) for name in FRICTION_COMPONENTS}
    piece_asperity = np.zeros((samples, 2))
    # Flat-film friction split into its boundary (asperity-borne, linear in mu_b) and viscous
    # (shear over the film) parts, plus the asperity load itself -- the calibration handles.
    journal_friction = np.zeros(samples)
    seal_normal = np.zeros(samples)
    seal_pen = np.zeros(samples)
    seal_fric = np.zeros(samples)
    # Radial (along u = O_b/|O_b|) force breakdown for the seal-coupling attribution:
    # columns = gas, journal film, bush reaction, seal contact, centrifugal.
    radial_breakdown = np.zeros((samples, 5))
    # Per-crank-angle force/moment channels for raw-data (.dat) export. Rotor forces (world
    # x, y) per source, rotor moments about O_b, and each bush piece's film force/moment.
    _channel_names = (
        "gas_force_x_n",
        "gas_force_y_n",
        "journal_force_x_n",
        "journal_force_y_n",
        "bush_reaction_x_n",
        "bush_reaction_y_n",
        "seal_force_x_n",
        "seal_force_y_n",
        "centrifugal_x_n",
        "centrifugal_y_n",
        "gas_moment_nm",
        "journal_friction_moment_nm",
        "bush_curved_moment_nm",
        "seal_moment_nm",
        "in_curved_force_x_n",
        "in_curved_force_y_n",
        "in_flat_normal_n",
        "in_flat_moment_nm",
        "in_curved_shear_moment_nm",
        "in_asperity_force_n",
        "in_asperity_moment_nm",
        "out_curved_force_x_n",
        "out_curved_force_y_n",
        "out_flat_normal_n",
        "out_flat_moment_nm",
        "out_curved_shear_moment_nm",
        "out_asperity_force_n",
        "out_asperity_moment_nm",
    )
    channels = {name: np.zeros(samples) for name in _channel_names}
    # `mu` and the `wetted_arc` helper used to live here, for a friction loop that
    # re-derived the viscous loss from mu*u^2/h_min over that arc. The loop now reads the
    # film solvers' own dissipation, which already integrates 1/h over the interval they
    # were actually solved on -- so both the constant and the helper are gone rather than
    # left around to be picked up again.

    for j in range(samples):
        theta = float(omega * t_eval[j])
        state = y[:, j]
        terms, totals = ([], {}) if ledger is not None else (None, None)
        _, films, forces, moments, piece_detail = evaluate(
            theta, state, want_films=True, ledger=terms, totals=totals
        )
        if ledger is not None:
            ledger(theta, terms, totals)
        in_curved[j], in_flat[j], in_curved_sep[j], in_flat_sep[j] = films[0]
        out_curved[j], out_flat[j], out_curved_sep[j], out_flat_sep[j] = films[1]

        phi_ref, phi_dot_ref, _ = _reference_attitude(geometry, theta)
        phi = phi_ref + state[2]
        phi_dot = phi_dot_ref + state[11]
        (pin_x, pin_y), _, _ = frames.crank_pin(throw, theta, omega)
        bore = (pin_x + state[0], pin_y + state[1])
        groove, _ = frames.groove_centre(
            frames.BodyState(bore[0], bore[1], phi, 0.0, 0.0, 0.0), lever
        )
        ecc_in = hypot(state[3] - groove[0], state[4] - groove[1])
        ecc_out = hypot(state[6] - groove[0], state[7] - groove[1])
        curved_ecc_ratio[j] = max(ecc_in, ecc_out) / curved_gap

        if seal_contact:
            overlap = hypot(bore[0], bore[1]) - throw
            softened = 0.5 * (overlap + hypot(overlap, contact_smoothing_m))
            seal_normal[j] = hertz_line_contact_force_n(
                softened, cyl_height, coeff=SEAL_PALMGREN_COEFF
            )
            seal_pen[j] = overlap
            seal_fric[j] = (
                seal_friction_coefficient
                * seal_normal[j]
                * abs(contact_sliding_speed_m_s(geometry, theta))
            )

        # Radial force breakdown (project each rotor force onto u = O_b/|O_b|, outward).
        bore_r = hypot(bore[0], bore[1])
        u_rx, u_ry = bore[0] / bore_r, bore[1] / bore_r
        gx_f, gy_f, fjx_f, fjy_f, brx_f, bry_f, sfx_f, sfy_f, _sl, cfx_f, cfy_f = forces
        radial_breakdown[j, 0] = gx_f * u_rx + gy_f * u_ry  # gas
        radial_breakdown[j, 1] = fjx_f * u_rx + fjy_f * u_ry  # journal film
        radial_breakdown[j, 2] = brx_f * u_rx + bry_f * u_ry  # bush reaction sum(-F_c)
        radial_breakdown[j, 3] = sfx_f * u_rx + sfy_f * u_ry  # seal contact
        radial_breakdown[j, 4] = cfx_f * u_rx + cfy_f * u_ry  # centrifugal

        # Crank-pin journal friction, same expression as mochi.common.journal: the
        # eccentric
        # short-bearing torque at the journal's relative speed, dissipated over the cycle.
        eps_journal = min(hypot(state[0], state[1]) / journal_clearance_m, _MAX_ECCENTRICITY_RATIO)
        speed_rel = journal_relative_speed_rad_s(geometry, theta)
        journal_friction[j] = eccentric_friction_torque_nm(eps_journal, speed_rel) * abs(speed_rel)

        # Raw per-angle force/moment channels (world frame) for the .dat export.
        gm_f, mfric_f, mcurved_f, mseal_f = moments
        (in_fcx, in_fcy, in_fn, in_mfl, in_msh, in_fasp, in_masp) = piece_detail[0][:7]
        (out_fcx, out_fcy, out_fn, out_mfl, out_msh, out_fasp, out_masp) = piece_detail[1][:7]
        channels["gas_force_x_n"][j] = gx_f
        channels["gas_force_y_n"][j] = gy_f
        channels["journal_force_x_n"][j] = fjx_f
        channels["journal_force_y_n"][j] = fjy_f
        channels["bush_reaction_x_n"][j] = brx_f
        channels["bush_reaction_y_n"][j] = bry_f
        channels["seal_force_x_n"][j] = sfx_f
        channels["seal_force_y_n"][j] = sfy_f
        channels["centrifugal_x_n"][j] = cfx_f
        channels["centrifugal_y_n"][j] = cfy_f
        channels["gas_moment_nm"][j] = gm_f
        channels["journal_friction_moment_nm"][j] = mfric_f
        channels["bush_curved_moment_nm"][j] = mcurved_f
        channels["seal_moment_nm"][j] = mseal_f
        channels["in_curved_force_x_n"][j] = in_fcx
        channels["in_curved_force_y_n"][j] = in_fcy
        channels["in_flat_normal_n"][j] = in_fn
        channels["in_flat_moment_nm"][j] = in_mfl
        channels["in_curved_shear_moment_nm"][j] = in_msh
        channels["in_asperity_force_n"][j] = in_fasp
        channels["in_asperity_moment_nm"][j] = in_masp
        channels["out_curved_force_x_n"][j] = out_fcx
        channels["out_curved_force_y_n"][j] = out_fcy
        channels["out_flat_normal_n"][j] = out_fn
        channels["out_flat_moment_nm"][j] = out_mfl
        channels["out_curved_shear_moment_nm"][j] = out_msh
        channels["out_asperity_force_n"][j] = out_fasp
        channels["out_asperity_moment_nm"][j] = out_masp

        # Bush-film friction, READ from the film solvers rather than re-derived here.
        #
        # It used to be re-derived, and every re-derivation had drifted from the EOM:
        #   * viscous loss as ``mu u^2 / h_min`` over the whole span, while the solvers (and
        #     so the EOM) integrate ``1/h`` across the wedge -- ~16% apart on the flat film,
        #     and far more on the curved one, where h_min sits at the closure floor;
        #   * the flat asperity load recomputed from ``shift - side*x`` on a pad centred on
        #     the flat, not on the wetted pad the EOM uses;
        #   * the curved asperity load integrated a second time.
        # A film has one force law and one energy. Taking both from one evaluation is the only
        # structure in which they cannot disagree; keeping them in step by hand is what failed
        # twice before (docs section 6.9, and the OUT piece's flat friction sign).
        for k, (iy, ip, detail) in enumerate(((4, 5, piece_detail[0]), (7, 8, piece_detail[1]))):
            f_asp = detail[5]
            arc_couette, arc_poiseuille, flat_couette, flat_poiseuille, asp_c_load_f = detail[7:]
            u_curved = abs(phi_dot - state[ip + 9]) * radius
            u_flat = abs(state[iy + 9])
            # Viscous loss, both halves of the wall shear on both films.
            piece_loss["curved_couette"][j, k] = arc_couette
            piece_loss["curved_poiseuille"][j, k] = arc_poiseuille
            piece_loss["flat_couette"][j, k] = flat_couette
            piece_loss["flat_poiseuille"][j, k] = flat_poiseuille
            if flat_mixed_lubrication:
                # Boundary friction, on the asperity load the EOM used.
                piece_loss["flat_boundary"][j, k] = FLAT_BOUNDARY_COEFF * f_asp * u_flat
                piece_asperity[j, k] = f_asp
                # Curved boundary friction: scales with the DISTRIBUTED asperity load, not the
                # resultant -- every element of the contact rubs whichever way its normal
                # points, so the radial cancellation that shrinks the resultant says nothing
                # about how much friction there is. (Measured, the two nearly coincide anyway:
                # GT's steep falloff confines the contact to a patch far narrower than the
                # land.) Same load the piece EOM turns into a tangential force.
                if curved_asperity:
                    piece_loss["curved_boundary"][j, k] = (
                        FLAT_BOUNDARY_COEFF * asp_c_load_f * u_curved
                    )

    # Every aggregate below is SUMMED from the per-piece table, never accumulated beside it.
    # Cycle mean first, then sum: both are linear, so the order is free, and taking the mean
    # of the table once keeps one definition of "cycle average" for the total and the parts.
    mean_loss = {name: piece_loss[name].mean(axis=0) for name in FRICTION_COMPONENTS}
    piece_friction = {
        f"{piece}_{name}": float(mean_loss[name][k])
        for name in FRICTION_COMPONENTS
        for k, piece in enumerate(PIECE_NAMES)
    }
    piece_asperity_mean = {
        piece: float(piece_asperity[:, k].mean()) for k, piece in enumerate(PIECE_NAMES)
    }
    curved_couette_w = float(mean_loss["curved_couette"].sum())
    curved_poiseuille_w = float(mean_loss["curved_poiseuille"].sum())
    curved_boundary_w = float(mean_loss["curved_boundary"].sum())
    flat_couette_w = float(mean_loss["flat_couette"].sum())
    flat_poiseuille_w = float(mean_loss["flat_poiseuille"].sum())
    flat_boundary_w = float(mean_loss["flat_boundary"].sum())
    curved_total_w = curved_couette_w + curved_poiseuille_w + curved_boundary_w
    flat_total_w = flat_couette_w + flat_poiseuille_w + flat_boundary_w

    bush_friction = curved_total_w + flat_total_w
    quasi_static = friction_power_cycle_w(geometry, trace=trace)

    peak_rotor_ecc = float(np.max(np.hypot(y[0], y[1])) / journal_clearance_m)

    sample_channels = {name: tuple(float(v) for v in arr) for name, arr in channels.items()}

    return RotorBushOrbit(
        crank_angle_rad=tuple(float(a) for a in angles),
        eccentricity_x_m=tuple(float(v) for v in y[0]),
        eccentricity_y_m=tuple(float(v) for v in y[1]),
        rotor_attitude_deviation_rad=tuple(float(v) for v in y[2]),
        in_piece_x_m=tuple(float(v) for v in y[3]),
        in_piece_y_m=tuple(float(v) for v in y[4]),
        in_piece_attitude_rad=tuple(float(v) for v in y[5]),
        out_piece_x_m=tuple(float(v) for v in y[6]),
        out_piece_y_m=tuple(float(v) for v in y[7]),
        out_piece_attitude_rad=tuple(float(v) for v in y[8]),
        in_curved_film_m=tuple(float(v) for v in in_curved),
        in_flat_film_m=tuple(float(v) for v in in_flat),
        out_curved_film_m=tuple(float(v) for v in out_curved),
        out_flat_film_m=tuple(float(v) for v in out_flat),
        peak_rotor_eccentricity_ratio=peak_rotor_ecc,
        peak_curved_eccentricity_ratio=float(np.max(curved_ecc_ratio)),
        minimum_curved_film_m=float(min(in_curved.min(), out_curved.min())),
        minimum_flat_film_m=float(min(in_flat.min(), out_flat.min())),
        in_curved_separation_m=tuple(float(v) for v in in_curved_sep),
        out_curved_separation_m=tuple(float(v) for v in out_curved_sep),
        in_flat_separation_m=tuple(float(v) for v in in_flat_sep),
        out_flat_separation_m=tuple(float(v) for v in out_flat_sep),
        minimum_curved_separation_m=float(min(in_curved_sep.min(), out_curved_sep.min())),
        minimum_flat_separation_m=float(min(in_flat_sep.min(), out_flat_sep.min())),
        bush_friction_power_w=bush_friction,
        quasi_static_bush_friction_power_w=quasi_static,
        curved_friction_power_w=curved_total_w,
        flat_friction_power_w=flat_total_w,
        rotor_mass_kg=m_r,
        rotor_inertia_kg_m2=i_r,
        piece_mass_kg=m_p,
        piece_inertia_kg_m2=i_p,
        journal_clearance_m=journal_clearance_m,
        revolutions=revolutions,
        frequency_hz=geometry.frequency_hz,
        seal_normal_force_n=tuple(float(v) for v in seal_normal) if seal_contact else (),
        seal_penetration_m=tuple(float(v) for v in seal_pen) if seal_contact else (),
        seal_contact_friction_power_w=float(np.mean(seal_fric)) if seal_contact else 0.0,
        mean_seal_normal_force_n=float(np.mean(seal_normal)) if seal_contact else 0.0,
        peak_seal_normal_force_n=float(np.max(seal_normal)) if seal_contact else 0.0,
        max_seal_penetration_m=float(np.max(seal_pen)) if seal_contact else 0.0,
        mean_radial_force_breakdown_n=(
            tuple(float(v) for v in radial_breakdown.mean(axis=0)) if seal_contact else ()
        ),
        sample_channels=sample_channels,
        flat_boundary_friction_power_w=flat_boundary_w,
        flat_viscous_friction_power_w=flat_couette_w,
        curved_poiseuille_friction_power_w=curved_poiseuille_w,
        curved_couette_friction_power_w=curved_couette_w,
        curved_boundary_friction_power_w=curved_boundary_w,
        piece_friction_power_w=piece_friction,
        piece_asperity_load_n=piece_asperity_mean,
        flat_poiseuille_friction_power_w=flat_poiseuille_w,
        mean_flat_asperity_load_n=float(piece_asperity.sum(axis=1).mean()),
        journal_friction_power_w=float(np.mean(journal_friction)),
        inputs_stamp=inputs_stamp,
    )
