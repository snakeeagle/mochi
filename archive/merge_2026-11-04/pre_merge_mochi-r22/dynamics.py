"""Coupled 9-DOF rotor + swing-bush dynamics (production orbit) and mass data.

One file per component (2026-10-04). Merged from: ``mass_properties``, ``rotor_bush_dynamics``.
Each section below starts with that module's original documentation.
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass
from dataclasses import field as dc_field
from math import acos, atan2, copysign, cos, hypot, pi, sin

import numpy as np
from scipy.integrate import solve_ivp

from mochi.chamber import (
    FULL_TURN_RAD,
    RECESS_PRESSURE_PA,
    build_cycle_trace,
    require_recess_pressure,
    seal_over_half_angle_rad,
    true_gas_load,
)
from mochi.contact import (
    ROTOR_CYLINDER_FRICTION_COEFF,
    AsperityParams,
    contact_sliding_speed_m_s,
    greenwood_tripp_pressure,
    hertz_line_contact_force_n,
)
from mochi.films import (
    AXIAL_CLEARANCE_M,
    arc_film_force,
    film_thicknesses_m,
    flat_contact_length_m,
    flat_slider_film,
    friction_power_cycle_w,
    full_flat_contact_length_m,
)
from mochi.geometry import (
    DEFAULT_GRID_STEP_M,
    RotaryGeometry,
    SwingBush,
    _mouth_cavity_polygon,
    _points_in_polygon,
    prescribed_state,
)
from mochi.journal import (
    _MAX_ECCENTRICITY_RATIO,
    JOURNAL_CLEARANCE_M,
    JOURNAL_RADIUS_M,
    ROTOR_MASS_KG,
    _film_force_on_rotor,
    crank_pin_entrainment_speed_rad_s,
    eccentric_friction_torque_nm,
    journal_relative_speed_rad_s,
)

# ================================================================================================
# mass_properties -- Solid-body mass and moment of inertia from the modelled cross-sections.
# ================================================================================================
# The rotor and swing-bush **material is not confirmed**, so the density is an
# **editable assumption**: change ``ROTOR_DENSITY_KG_M3`` / ``BUSH_DENSITY_KG_M3`` (or
# pass ``density_kg_m3``) and the mass and moment of inertia **rescale linearly** --
# both are ``rho * integral dA * H`` and ``rho * integral r^2 dA * H``, so a density
# edit changes them immediately, with no other input to touch.
#
# The cross-sections are the *same solid regions the pressure/volume model already
# classifies* (:mod:`mochi.geometry`, :mod:`mochi.geometry`): the rotor OD
# disc minus the mouth cavity minus the central crank-pin bore, and the two swing-bush
# pieces. They are integrated on the same raster as
# :func:`mochi.geometry.true_chamber_volumes` (mass/inertia are intrinsic body
# properties, so they are evaluated once at ``theta = 0``).
#
# This is the inertia data the D2 rotordynamics rung needs: the rotor/bush **lateral**
# equations of motion and the orbital inertial load ``m_r e omega^2`` that the
# quasi-static model dropped. See PHYSICS.md Section 4.8.

# EDITABLE assumed densities -- the rotor/bush material is not confirmed. Change
# these (or pass ``density_kg_m3``) and every mass/inertia rescales linearly.
ROTOR_DENSITY_KG_M3 = 7200.0  # grey cast iron (typical rolling-piston rotor)
BUSH_DENSITY_KG_M3 = 7850.0  # steel swing bush


@dataclass(frozen=True, slots=True)
class MassProperties:
    """Mass and polar moment of inertia of a solid body (SI units)."""

    mass_kg: float
    inertia_kg_m2: float  # polar (about +z) through the reference point named per function
    area_m2: float  # solid cross-section area
    height_m: float
    density_kg_m3: float
    grid_step_m: float


def _grid(geometry: RotaryGeometry, grid_step_m: float) -> tuple[np.ndarray, np.ndarray]:
    """Cell-centred square raster spanning the bore, matching `true_chamber_volumes`."""

    bore = geometry.cylinder_radius_m
    axis = np.arange(-bore, bore, grid_step_m) + 0.5 * grid_step_m
    return np.meshgrid(axis, axis)


def rotor_mass_properties(
    geometry: RotaryGeometry,
    *,
    density_kg_m3: float | None = None,
    bore_radius_m: float = JOURNAL_RADIUS_M,
    mouth=None,
    grid_step_m: float = DEFAULT_GRID_STEP_M,
) -> MassProperties:
    """Rotor solid mass and polar inertia **about the rotor centre O_r**.

    Solid = the OD disc (radius ``R_r`` about ``O_r``) minus the mouth cavity minus
    the central crank-pin bore (radius ``bore_radius_m``, default the journal radius
    ``r_j`` = 14.2 mm), at full cylinder height. ``density_kg_m3`` defaults to the
    editable :data:`ROTOR_DENSITY_KG_M3`; the polar inertia is the second area moment
    about ``O_r`` times ``rho * H`` (the axis the crank-pin journal and the D2 rotor
    tilt/whirl use).
    """

    geometry.validate()
    density = ROTOR_DENSITY_KG_M3 if density_kg_m3 is None else density_kg_m3
    if not (density > 0.0 and bore_radius_m > 0.0 and grid_step_m > 0.0):
        raise ValueError("Density, bore radius, and grid step must be positive.")
    if bore_radius_m >= geometry.rotor_radius_m:
        raise ValueError("Central bore must be smaller than the rotor outside diameter.")

    state = prescribed_state(geometry, 0.0)
    rotor_x, rotor_y = state.rotor_center_m
    grid_x, grid_y = _grid(geometry, grid_step_m)
    from_rotor = np.hypot(grid_x - rotor_x, grid_y - rotor_y)
    inside_od = from_rotor <= geometry.rotor_radius_m
    inside_bore = from_rotor <= bore_radius_m

    cavity = _mouth_cavity_polygon(geometry, 0.0, mouth)
    window = (
        (grid_x >= cavity[:, 0].min())
        & (grid_x <= cavity[:, 0].max())
        & (grid_y >= cavity[:, 1].min())
        & (grid_y <= cavity[:, 1].max())
    )
    in_cavity = np.zeros(grid_x.shape, dtype=bool)
    in_cavity[window] = _points_in_polygon(grid_x[window], grid_y[window], cavity)

    solid = inside_od & ~in_cavity & ~inside_bore
    cell_area = grid_step_m * grid_step_m
    height = geometry.cylinder_height_m
    area = float(solid.sum()) * cell_area
    r_squared = (grid_x - rotor_x) ** 2 + (grid_y - rotor_y) ** 2
    inertia = float((solid * r_squared).sum()) * cell_area * height * density
    return MassProperties(
        mass_kg=area * height * density,
        inertia_kg_m2=inertia,
        area_m2=area,
        height_m=height,
        density_kg_m3=density,
        grid_step_m=grid_step_m,
    )


def bush_mass_properties(
    geometry: RotaryGeometry,
    *,
    density_kg_m3: float | None = None,
    bush: SwingBush | None = None,
    grid_step_m: float = DEFAULT_GRID_STEP_M,
) -> MassProperties:
    """Swing-bush (both pieces) mass and polar inertia **about the groove centre**.

    Height = cylinder height minus twice the axial running clearance (the bush runs
    0.0085 mm short per side, PHYSICS.md 3.3). Both pieces via
    :meth:`mochi.geometry.SwingBush.occupies`. ``density_kg_m3`` defaults to the
    editable :data:`BUSH_DENSITY_KG_M3`.
    """

    geometry.validate()
    density = BUSH_DENSITY_KG_M3 if density_kg_m3 is None else density_kg_m3
    if not (density > 0.0 and grid_step_m > 0.0):
        raise ValueError("Density and grid step must be positive.")
    bush = SwingBush() if bush is None else bush
    bush.validate(geometry)

    state = prescribed_state(geometry, 0.0)
    groove_x, groove_y = state.cutout_center_m
    grid_x, grid_y = _grid(geometry, grid_step_m)
    occupied = bush.occupies(grid_x, grid_y, state.cutout_center_m)

    cell_area = grid_step_m * grid_step_m
    height = geometry.cylinder_height_m - 2.0 * AXIAL_CLEARANCE_M
    area = float(occupied.sum()) * cell_area
    r_squared = (grid_x - groove_x) ** 2 + (grid_y - groove_y) ** 2
    inertia = float((occupied * r_squared).sum()) * cell_area * height * density
    return MassProperties(
        mass_kg=area * height * density,
        inertia_kg_m2=inertia,
        area_m2=area,
        height_m=height,
        density_kg_m3=density,
        grid_step_m=grid_step_m,
    )


@dataclass(frozen=True, slots=True)
class PieceMassProperties:
    """One swing-bush piece: mass, centre of mass, and inertia about the CM (SI)."""

    mass_kg: float
    inertia_about_cg_kg_m2: float
    cg_offset_m: tuple[float, float]  # piece centre of mass relative to the groove centre
    height_m: float
    density_kg_m3: float


def rotor_centre_of_mass_offset_m(
    geometry: RotaryGeometry,
    *,
    bore_radius_m: float = JOURNAL_RADIUS_M,
    mouth=None,
    grid_step_m: float = DEFAULT_GRID_STEP_M,
) -> tuple[float, float]:
    """Rotor centre of mass relative to the bore centre, in the **rotor frame** (m).

    Returned as ``(along n_hat, along tau_hat)`` with ``n_hat`` the bore->groove direction
    and ``tau_hat`` its counter-clockwise perpendicular, so the offset can be rotated with
    the rotor attitude. The mouth cavity removes material on the groove side, so the CM
    sits a couple of millimetres *away* from the groove (negative along ``n_hat``). Same
    solid mask as :func:`rotor_mass_properties`.
    """

    geometry.validate()
    state = prescribed_state(geometry, 0.0)
    rotor_x, rotor_y = state.rotor_center_m
    grid_x, grid_y = _grid(geometry, grid_step_m)
    from_rotor = np.hypot(grid_x - rotor_x, grid_y - rotor_y)
    cavity = _mouth_cavity_polygon(geometry, 0.0, mouth)
    window = (
        (grid_x >= cavity[:, 0].min())
        & (grid_x <= cavity[:, 0].max())
        & (grid_y >= cavity[:, 1].min())
        & (grid_y <= cavity[:, 1].max())
    )
    in_cavity = np.zeros(grid_x.shape, dtype=bool)
    in_cavity[window] = _points_in_polygon(grid_x[window], grid_y[window], cavity)
    solid = (from_rotor <= geometry.rotor_radius_m) & ~in_cavity & ~(from_rotor <= bore_radius_m)
    count = float(solid.sum())
    dx = float((solid * (grid_x - rotor_x)).sum()) / count
    dy = float((solid * (grid_y - rotor_y)).sum()) / count
    # At theta = 0 the rotor frame is n_hat = (cos phi, sin phi), tau_hat = (-sin, cos).
    phi = state.rotor_orientation_rad
    along_n = dx * np.cos(phi) + dy * np.sin(phi)
    along_tau = -dx * np.sin(phi) + dy * np.cos(phi)
    return float(along_n), float(along_tau)


def bush_piece_mass_properties(
    geometry: RotaryGeometry,
    side: float,
    *,
    density_kg_m3: float | None = None,
    bush: SwingBush | None = None,
    grid_step_m: float = DEFAULT_GRID_STEP_M,
) -> PieceMassProperties:
    """One bush piece's mass, CM, and polar inertia **about its own centre of mass**.

    ``side = +1`` selects the IN piece (``x > groove_x``), ``-1`` the OUT piece; the two
    pieces lie on opposite sides of the vane, so an ``x`` split isolates one. Returns
    the inertia about the piece CM (the axis the D2 piece-attitude EOM uses), the CM
    offset from the groove centre, and the mass -- the piece mass is editable /
    overridable by the confirmed 6.341 g (Section 4.11).
    """

    geometry.validate()
    if side not in (1.0, -1.0):
        raise ValueError("side must be +1 (IN) or -1 (OUT).")
    density = BUSH_DENSITY_KG_M3 if density_kg_m3 is None else density_kg_m3
    if not (density > 0.0 and grid_step_m > 0.0):
        raise ValueError("Density and grid step must be positive.")
    bush = SwingBush() if bush is None else bush
    bush.validate(geometry)

    state = prescribed_state(geometry, 0.0)
    groove_x, groove_y = state.cutout_center_m
    grid_x, grid_y = _grid(geometry, grid_step_m)
    occupied = bush.occupies(grid_x, grid_y, state.cutout_center_m) & (
        (grid_x > groove_x) if side > 0.0 else (grid_x < groove_x)
    )

    count = float(occupied.sum())
    if count <= 0.0:
        raise ValueError("No piece cells found; check the grid step and geometry.")
    cell_area = grid_step_m * grid_step_m
    height = geometry.cylinder_height_m - 2.0 * AXIAL_CLEARANCE_M
    cg_x = float((occupied * grid_x).sum()) / count
    cg_y = float((occupied * grid_y).sum()) / count
    r_squared = (grid_x - cg_x) ** 2 + (grid_y - cg_y) ** 2
    inertia = float((occupied * r_squared).sum()) * cell_area * height * density
    return PieceMassProperties(
        mass_kg=count * cell_area * height * density,
        inertia_about_cg_kg_m2=inertia,
        cg_offset_m=(cg_x - groove_x, cg_y - groove_y),
        height_m=height,
        density_kg_m3=density,
    )


# ================================================================================================
# rotor_bush_dynamics -- Nine-DOF rotor + two-piece swing-bush multibody dynamics (D2, Stage 5).
# ================================================================================================
# This extends the rotor lateral EOM (:mod:`mochi.journal`, Section 4.13) by
# making the **two swing-bush pieces independent bodies** and coupling them to the rotor
# through the curved (arc) and flat (slider) oil films rebuilt in the axial-uniform 1-D
# form (:mod:`mochi.films`, :mod:`mochi.films`, Section 4.11). The shaft
# axis is
# the cylinder axis throughout; the crank pin orbits, the shaft centreline does not.
#
# **Perturbation about the prescribed kinematics.** The prescribed kinematics
# (:func:`mochi.geometry.prescribed_state`) is the *rigid-film limit*: the bush glued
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
# :func:`mochi.films.film_thicknesses_m`. (This corrects the spec Section 5 slip that
# listed 10 um as the arc clearance, which would drive the film straight into contact.)
#
# See PHYSICS.md Section 4.14.

# Confirmed rotor polar inertia about its centre (user, 2026-07); paired with the
# confirmed rotor mass ``ROTOR_MASS_KG`` reused from Section 4.13.
ROTOR_POLAR_INERTIA_KG_M2 = 2.11e-4
# Confirmed single swing-bush piece mass (user, 2026-07); the raster estimate is ~6.33 g.
BUSH_PIECE_MASS_KG = 6.341e-3
# Every pressure in this module is ABSOLUTE. It used to be measured from the 4.0 MPa recess
# the piece is immersed in (PHYSICS.md 3.3) and called "gauge", which it was not -- gauge
# means relative to atmosphere, forty times lower, and the wording caused real confusion.
#
# Dropping the reference is not only a naming fix. Reynolds is linear in pressure, so
# shifting the boundary values and the cavitation floor by one constant is exactly neutral
# -- but that rests on `|n dA = 0` over a CLOSED surface, and the piece surface was not
# closed: the gas-exposed strips of the cylindrical face, the two fillets and the dry end
# of the flat carried no term at all. Subtracting the recess concealed the omission by
# making most of what was left out evaluate to zero. In absolute pressure it cannot hide,
# which is why the reference change and closing the surface are one commit.
# Mixed-lubrication asperity contact for the bush films uses the physical Greenwood-Tripp
# model (mochi.contact) -- surface parameters (sigma, beta, eta, E') rather than an
# arbitrary pressure scale -- applied to BOTH the flat (vane) pad and the curved (rotor
# groove) arc by load sharing with the hydrodynamic film. See docs/mixed_lubrication.md.
# Steel-on-steel boundary coefficient for the asperity-borne (boundary) friction.
FLAT_BOUNDARY_COEFF = 0.10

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

# The rotor groove's two openings, from PHYSICS.md 3.3, as half-angles about the groove
# axis. Radially outward the MOUTH lets the groove see the chamber; radially inward the
# recess CHANNEL lets it see the 4.0 MPa recess. What is left between them is full-height
# rotor material -- the sealing land the curved film runs on:
#
#     360 - 2*48.5 - 2*45.0 = 2 * 86.5 deg      (two lands, hence two pieces)
#
# Both openings are cut in the ROTOR, so the land turns with the rotor's +-10.37 deg swing
# while the pieces stay put in the vane. Angles here are therefore measured from the rotor
# orientation phi, not from a piece:
#
#     IN  land = [phi - (180 - CHANNEL), phi - MOUTH]
#     OUT land = [phi + MOUTH,           phi + (180 - CHANNEL)]
#
# At the reference attitude phi = 90 deg those give [-45.00, +41.50] and [+138.50, +225.00],
# which is exactly what this module used to hard-code -- the old GROOVE_LAND_* pair (41.5
# and 45.0 deg from the piece's own centre) was this formula frozen at phi = 90 deg. The
# 41.5 is 90 - 48.5; nothing about it was independent.
GROOVE_MOUTH_HALF_RAD = pi * 48.5 / 180.0  # groove mouth (to the chamber)
GROOVE_CHANNEL_HALF_RAD = pi * 45.0 / 180.0  # recess channel (to the 4.0 MPa recess)
GROOVE_LAND_RAD = pi - GROOVE_MOUTH_HALF_RAD - GROOVE_CHANNEL_HALF_RAD  # 86.5 deg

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
BUSH_CAVITATION_PRESSURE_PA = 0.0

# Coulomb friction is discontinuous at zero sliding speed, and both bush sliding pairs reverse
# twice a revolution. Handed that step, the stiff BDF integrator stalls outright -- the piece
# carries ~870 N of asperity load, so the flat pad's boundary friction jumps by 2 mu_b F_asp
# ~ 175 N across the reversal and the step size collapses below machine spacing. Regularise
# with v / hypot(v, v_ref): equal to sign(v) to within v_ref/|v|, linear through zero, and the
# same shape as the seal contact's Hertz smoothing. The reference speeds are ~0.1% of each
# pair's peak, so away from the reversals this is not a model change.
_FRICTION_SLIDE_REF_M_S = 1.0e-3  # flat pad slides along the vane at up to ~0.86 m/s
_FRICTION_SPIN_REF_RAD_S = 1.0e-2  # groove sweeps the land at up to ~34 rad/s

# Central-difference step for the reference attitude rate/acceleration (analytic pose).
_REF_STEP_RAD = 1.0e-4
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
    # Crank-pin journal loss on THIS orbit's own eccentricity.
    # `mochi.journal` reports
    # the same quantity from a standalone 4-state free rotor, but that rotor never feels the
    # bush reaction, and the bush is what lifts it off the bore -- so the two disagree by more
    # than rounding and only this one can be added to the bush and seal channels for a total.
    journal_friction_power_w: float = 0.0


# ---------------------------------------------------------------------------
# Reference kinematics (analytic pose, cheap; differenced for rates)
# ---------------------------------------------------------------------------


def _reference_attitude(geometry, theta: float) -> tuple[float, float, float]:
    """Reference rotor orientation and its time rate/acceleration at crank angle theta.

    ``phi_orient,ref`` is :attr:`PrescribedState.rotor_orientation_rad`; the rate and
    acceleration follow from the constant drive speed, ``d/dt = omega d/dtheta`` and
    ``d2/dt2 = omega^2 d2/dtheta2``, by central differences on the analytic pose.
    """

    from mochi.geometry import prescribed_state

    omega = geometry.angular_speed_rad_s
    h = _REF_STEP_RAD
    minus = prescribed_state(geometry, theta - h).rotor_orientation_rad
    mid = prescribed_state(geometry, theta).rotor_orientation_rad
    plus = prescribed_state(geometry, theta + h).rotor_orientation_rad
    rate = omega * (plus - minus) / (2.0 * h)
    accel = omega * omega * (plus - 2.0 * mid + minus) / (h * h)
    return mid, rate, accel


def rotor_land_interval(rotor_orientation_rad: float, side: float) -> tuple[float, float]:
    """The sealing land of one groove, in world angles, at this rotor orientation.

    The land is the full-height rotor material between the groove's two openings, so it is
    a **rotor** feature: it turns with the rotor's +-10.37 deg swing. The pieces do not --
    they are gripped by the fixed vane and hold their attitude to within 0.055 deg. What
    the curved film actually sees is the intersection of the two, which is why this returns
    the land alone and leaves the intersection to the caller.

    Returned ascending, so the first end is the recess channel on the IN piece and the
    mouth on the OUT piece -- the mirror, again.
    """

    if side > 0.0:
        return (
            rotor_orientation_rad - (pi - GROOVE_CHANNEL_HALF_RAD),
            rotor_orientation_rad - GROOVE_MOUTH_HALF_RAD,
        )
    return (
        rotor_orientation_rad + GROOVE_MOUTH_HALF_RAD,
        rotor_orientation_rad + (pi - GROOVE_CHANNEL_HALF_RAD),
    )


def uniform_pressure_segment(
    pressure_pa: float,
    height_m: float,
    start_xy_m: tuple[float, float],
    end_xy_m: tuple[float, float],
    origin_xy_m: tuple[float, float],
) -> tuple[float, float, float]:
    """In-plane force and moment on a piece from **uniform** pressure on one contour segment.

    A piece cross-section is a closed contour: the cylindrical face, a fillet, the flat, and
    the second fillet. Walk it counter-clockwise; the outward normal is then
    ``n ds = (dy, -dx)`` and the load on the body is ``dF = -p n ds``, so for constant ``p``

        F = -p H (dy, -dx),      M_about_origin = (p H / 2) (|B - O|^2 - |A - O|^2)

    with ``A``/``B`` the segment ends. Both depend on the **endpoints only**, never on the
    path between them -- which is what makes the fillets tractable: their R0.5 profile never
    has to be discretised, only their two ends located. It is also why a closed contour under
    one pressure gives exactly zero: the displacements and the squared radii both telescope.

    That zero is the point. ``|n dA = 0`` over a closed surface is a geometric identity, so
    subtracting any constant from the pressure field is free -- but **only once the surface
    is closed**. Leaving the gas-exposed patches out and integrating absolute pressure over
    what remains puts a spurious force on the piece (about 90 N here, a quarter of the
    curved-film gas load).
    """

    ax = start_xy_m[0] - origin_xy_m[0]
    ay = start_xy_m[1] - origin_xy_m[1]
    bx = end_xy_m[0] - origin_xy_m[0]
    by = end_xy_m[1] - origin_xy_m[1]
    scale = pressure_pa * height_m
    return (
        -scale * (by - ay),
        scale * (bx - ax),
        0.5 * scale * ((bx * bx + by * by) - (ax * ax + ay * ay)),
    )


def piece_contour_points(
    centre_xy_m: tuple[float, float],
    arc_centre_rad: float,
    side: float,
    radius_m: float,
    half_arc_rad: float,
    land_start_rad: float,
    land_end_rad: float,
    flat_offset_m: float,
    flat_half_length_m: float,
    dry_length_m: float,
) -> dict[str, tuple[float, float]]:
    """Locate the corners of one bush piece's cross-section, walked counter-clockwise.

    A piece is the minor segment of a circle cut by a chord, with both corners rounded
    (:class:`mochi.geometry.SwingBush`). Its boundary is therefore closed by four
    stretches -- cylindrical face, fillet, flat, fillet -- and only the **corners** are
    needed, because a uniform pressure on any stretch depends on its endpoints alone
    (:func:`uniform_pressure_segment`).

    The face is split where the film actually lives. The rotor groove opens twice, radially
    outward to the chamber (the mouth) and radially inward to the recess, and the full-height
    material between those openings is the sealing land the curved film runs on. Outside the
    land the face meets gas, not oil, so the two leftover strips are pressure boundaries
    rather than films.

    The flat is split too: near BDC the groove centre drops far enough that the bottom of
    the flat overhangs the vane's tip round and stops carrying a film (up to 0.470 mm of the
    11.940 mm flat, on 16% of the cycle -- :func:`mochi.films.flat_contact_length_m`).
    That strip sits at the low-y, recess end on both pieces, and the film's own boundary
    condition at that end is already the recess pressure, so the two join continuously.

    Walking the face in ascending world angle gives a counter-clockwise contour on **both**
    pieces: they are mirror images about the vane, and the mirror flips the sense of the
    piece-local frame exactly once. Returns the corners by name:

    ``face_start``/``face_end``    ends of the cylindrical face (ascending world angle)
    ``land_start``/``land_end``    where the curved film begins and ends
    ``flat_end``/``flat_start``    ends of the flat, adjacent to ``face_end``/``face_start``
    ``flat_dry``                   where the wetted flat gives way to the dry strip
    """

    ox, oy = centre_xy_m
    cos_c, sin_c = cos(arc_centre_rad), sin(arc_centre_rad)
    # Piece-local axes in the world: ``u`` points out through the flat's normal (away from
    # the vane), ``v`` is its counter-clockwise perpendicular.
    ux, uy = cos_c, sin_c
    vx, vy = -sin_c, cos_c

    def on_face(angle_rad: float) -> tuple[float, float]:
        return (ox + radius_m * cos(angle_rad), oy + radius_m * sin(angle_rad))

    def on_flat(along_m: float) -> tuple[float, float]:
        return (
            ox + flat_offset_m * ux + along_m * vx,
            oy + flat_offset_m * uy + along_m * vy,
        )

    # The flat runs +flat_half_length -> -flat_half_length along ``v`` as the contour closes
    # back toward ``face_start``. The mouth end of the flat is the high-y one on both pieces,
    # so the dry strip -- at the low-y recess end -- is ``side`` steps from the far corner.
    mouth_along = side * flat_half_length_m
    recess_along = -mouth_along
    dry_edge_along = recess_along + side * dry_length_m

    return {
        "face_start": on_face(arc_centre_rad - half_arc_rad),
        "land_start": on_face(land_start_rad),
        "land_end": on_face(land_end_rad),
        "face_end": on_face(arc_centre_rad + half_arc_rad),
        "flat_end": on_flat(flat_half_length_m),
        "flat_start": on_flat(-flat_half_length_m),
        "flat_dry": on_flat(dry_edge_along),
        "flat_recess": on_flat(recess_along),
    }


def cycle_sample_times(
    end_time_s: float, period_s: float, samples: int, floor_time_s: float
) -> np.ndarray:
    """Sample the final period at ``samples`` **distinct** crank phases.

    ``np.linspace(end - period, end, samples)`` would put the same crank phase at both
    ends, and every cycle average in this module is a plain :func:`numpy.mean`, so that
    phase would carry twice its weight. It is also the worst phase to double: the run
    starts at the first angle clear of the seal-over seam, where the prescribed gas sits
    at its recompression peak and the films are at their most extreme.

    Dropping the repeat is what makes the average converge, not just what makes it fair --
    at 180 samples the cycle-mean curved-film loss lands within 0.07% of its
    ``samples -> infinity`` limit, against 0.55% with the repeat.

    ``floor_time_s`` guards floating-point underflow below the integration start when
    ``revolutions == 1``.
    """

    times = np.linspace(end_time_s - period_s, end_time_s, samples + 1)[:-1]
    times[0] = max(times[0], floor_time_s)
    return times


def _prescribe_gas(geometry, samples: int, trace):
    """Sample the gas force and rotor moment on a periodic grid (Section 4.13 style).

    The gas load is undefined in the small seal-over window (chambers merge); the grid
    runs over the separated range and the seam is bridged by a wrap point at 0 / 2*pi.
    Also carries the crank-pin journal entrainment speed, which is smooth everywhere.
    """

    half_angle = seal_over_half_angle_rad(geometry)
    inner = np.linspace(half_angle, FULL_TURN_RAD - half_angle, samples)
    gas_x = np.empty(samples)
    gas_y = np.empty(samples)
    moment = np.empty(samples)
    suction = np.empty(samples)
    compression = np.empty(samples)
    for index, angle in enumerate(inner):
        load = true_gas_load(geometry, float(angle), trace=trace)
        gas_x[index] = load.rotor_force_n[0]
        gas_y[index] = load.rotor_force_n[1]
        moment[index] = load.rotor_moment_about_center_nm
        suction[index] = load.suction_pressure_pa
        compression[index] = load.compression_pressure_pa
    bridge_x = 0.5 * (gas_x[0] + gas_x[-1])
    bridge_y = 0.5 * (gas_y[0] + gas_y[-1])
    bridge_m = 0.5 * (moment[0] + moment[-1])
    bridge_s = 0.5 * (suction[0] + suction[-1])
    bridge_c = 0.5 * (compression[0] + compression[-1])
    grid = np.concatenate(([0.0], inner, [FULL_TURN_RAD]))
    gx = np.concatenate(([bridge_x], gas_x, [bridge_x]))
    gy = np.concatenate(([bridge_y], gas_y, [bridge_y]))
    mz = np.concatenate(([bridge_m], moment, [bridge_m]))
    suc = np.concatenate(([bridge_s], suction, [bridge_s]))
    comp = np.concatenate(([bridge_c], compression, [bridge_c]))
    speed = np.array([crank_pin_entrainment_speed_rad_s(geometry, float(a)) for a in grid])
    return grid, gx, gy, mz, speed, suc, comp


def _piece_inertia_about_centre(geometry, bush, piece_mass_kg: float) -> float:
    """Polar inertia of one bush piece about the piece centre O_p (the arc centre).

    Uses the raster CM inertia (:func:`mochi.dynamics.bush_piece_mass_properties`)
    rescaled to the confirmed piece mass, then the parallel-axis shift from the CM to
    the piece centre. The two pieces are mirror images, so one side suffices.
    """

    props = bush_piece_mass_properties(geometry, 1.0, bush=bush)
    mass_scale = piece_mass_kg / props.mass_kg
    inertia_cg = props.inertia_about_cg_kg_m2 * mass_scale
    # CM offset from the groove centre; the piece centre sits piece_shift toward the
    # same (own) side, so the CM->centre distance is their difference.
    cg_from_groove = hypot(*props.cg_offset_m)
    cg_to_centre = abs(cg_from_groove - bush.piece_shift_m)
    return inertia_cg + piece_mass_kg * cg_to_centre * cg_to_centre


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
    start (the mouth-edge capture of section 6.2), so the open region stays contiguous. An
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
):
    """Flat-slider reaction on a piece, on the true approach/tilt with a point-wise floor.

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
    )


def _flat_asperity_contact(approach, tilt, clearance, asperity, length, height, n):
    """Distributed Greenwood-Tripp asperity contact on the flat (vane) pad.

    Local gap ``h(s) = (clearance - approach) + s*tilt`` (the same convention as
    :func:`mochi.films.flat_slider_film`); the physical asperity pressure
    (:func:`mochi.contact.greenwood_tripp_pressure`) is integrated over the pad for
    the normal force (off the vane) and the restoring moment about the pad centre.
    Distributing it lets the contact resist the piece *tilt*, not just the approach.

    ``n`` is the pad grid and has **no default on purpose**: it must be the same ``n_s`` the
    film solver gets. The two share the load on one pair of surfaces, so putting them on
    different grids samples the same ``h(s)`` at different places -- the curved side has
    always shared ``n_beta``, and this used to be hardcoded at 31 against a film on 81.
    """

    s = np.linspace(-0.5 * length, 0.5 * length, n)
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


def rigid_body_accelerations(
    mass: float,
    inertia_about_p: float,
    force_x: float,
    force_y: float,
    moment_p: float,
    cm_offset_x: float,
    cm_offset_y: float,
    spin: float,
) -> tuple[float, float, float]:
    """Accelerations of a rigid body's reference point P and its spin, for a CM off P.

    The equations of motion are written about a body-fixed reference point ``P`` that is
    NOT the centre of mass ``G`` (the rotor's bore centre, a piece's arc centre). With
    ``r = G - P`` (world frame) and the body's angular velocity ``spin``, Newton at ``G`` and
    the moment balance about the accelerating point ``P`` couple:

        m (a_P + alpha z x r - spin^2 r) = F
        I_P alpha + m (r x a_P)_z          = M_P

    a symmetric 3x3 system in ``(a_Px, a_Py, alpha)``. With ``r = 0`` it collapses to the
    decoupled ``a_P = F/m``, ``alpha = M_P/I_P`` the model used before the CM offset was
    carried (2026-09). ``inertia_about_p`` must be the polar inertia about ``P``.
    """

    if cm_offset_x == 0.0 and cm_offset_y == 0.0:
        return force_x / mass, force_y / mass, moment_p / inertia_about_p
    rx, ry = cm_offset_x, cm_offset_y
    matrix = np.array(
        [
            [mass, 0.0, -mass * ry],
            [0.0, mass, mass * rx],
            [-mass * ry, mass * rx, inertia_about_p],
        ]
    )
    rhs = np.array([force_x + mass * spin * spin * rx, force_y + mass * spin * spin * ry, moment_p])
    ax, ay, alpha = np.linalg.solve(matrix, rhs)
    return float(ax), float(ay), float(alpha)


# ---------------------------------------------------------------------------
# The 18-state right-hand side and the integrator
# ---------------------------------------------------------------------------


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
    cavitation_pressure_pa: float | None = BUSH_CAVITATION_PRESSURE_PA,
    curved_shear_moment: bool = False,
    flat_mixed_lubrication: bool = False,
    roughness_m: float = 0.53e-6,
    curved_asperity: bool = True,
    asperity_params: AsperityParams | None = None,
    film_probe: Callable[[dict[str, object]], None] | None = None,
    cm_coupling: bool = True,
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
    (:func:`mochi.contact.integrate_sealing_contact`)
    under-predicts ``N_c`` ~2x; here the vane constraint loads the journal, which presses
    the rotor ~1 um deeper onto the bore. Set ``seal_contact=False`` only to isolate the
    bush films (no cylinder reaction); the seal diagnostics then stay empty/zero.

    The chamber and recess gas pressures are imposed as the bush-film boundary conditions
    (Section 4.11) UNCONDITIONALLY, in ABSOLUTE pressure. This was the opt-in
    ``gas_film_boundary`` flag until it was removed: defaulting to False, omitting it selected
    a model with no gas boundary -- and therefore no sealing land and no wetted region at all
    -- which is not a configuration of this machine, only of an earlier draft of it. The
    flat (vane-sealing) film runs a recess->chamber drop (recess end at ``recess_pressure_pa``,
    outer end at the piece's own chamber -- IN=suction, OUT=compression), adding the Poiseuille
    gas bias and its throughflow leakage. The curved film runs the same way, one end on the
    recess channel and the other on the mouth, so it carries a drop too -- an earlier note here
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

    trace = build_cycle_trace(geometry) if trace is None else trace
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
    # Rotor: the mouth cavity leaves the CM ~2.1 mm away from the groove (rotor frame).
    # Piece: the half-moon's CM sits ~5.6 mm outside the arc centre O_p, away from the vane.
    # Both are carried under ``cm_coupling`` (production); switching it off treats the
    # reference point as the CM, which is what the model did before 2026-09.
    if cm_coupling:
        rotor_cm_n, rotor_cm_tau = rotor_centre_of_mass_offset_m(geometry)
        piece_cm_out = (
            hypot(*bush_piece_mass_properties(geometry, 1.0, bush=bush).cg_offset_m) - shift
        )
    else:
        rotor_cm_n = rotor_cm_tau = piece_cm_out = 0.0

    # Greenwood-Tripp asperity parameters for the mixed-lubrication films (both bush films).
    asperity = (
        asperity_params if asperity_params is not None else AsperityParams(roughness_m=roughness_m)
    )
    asperity.validate()

    grid, gas_x, gas_y, gas_m, speed, suc_p, comp_p = _prescribe_gas(geometry, grid_samples, trace)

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

    def evaluate(theta, state, *, want_films=False):
        """Return the 9 accelerations (and optionally per-piece film diagnostics)."""

        e_jx, e_jy, dphi_r = state[0], state[1], state[2]
        ve_jx, ve_jy, dphi_r_dot = state[9], state[10], state[11]

        phi_ref, phi_dot_ref, phi_ddot_ref = _reference_attitude(geometry, theta)
        phi = phi_ref + dphi_r
        phi_dot = phi_dot_ref + dphi_r_dot
        n_hat = (cos(phi), sin(phi))
        tau_hat = (-sin(phi), cos(phi))

        pin = (throw * sin(theta), throw * cos(theta))
        pin_dot = (throw * omega * cos(theta), -throw * omega * sin(theta))
        bore = (pin[0] + e_jx, pin[1] + e_jy)
        bore_dot = (pin_dot[0] + ve_jx, pin_dot[1] + ve_jy)
        groove = (bore[0] + lever * n_hat[0], bore[1] + lever * n_hat[1])
        groove_dot = (
            bore_dot[0] + lever * phi_dot * tau_hat[0],
            bore_dot[1] + lever * phi_dot * tau_hat[1],
        )

        gx, gy, gm = gas_at(theta)
        # The crank pin turns CLOCKWISE (theta advances clockwise) and the Ocvirk mapping is
        # counter-clockwise-positive, so the mean surface speed enters with a minus sign.
        entrain_j = -journal_entrainment_at(theta)
        f_jx, f_jy = _film_force_on_rotor(e_jx, e_jy, ve_jx, ve_jy, entrain_j, journal_clearance_m)

        flat_length = flat_contact_length_m(geometry, theta, bush)

        # Chamber gas pressures at the vane (for the flat-film gas boundary condition).
        # The piece is immersed in the recess gas (recess_pressure_pa) so the film pressures
        # are referenced to it; only the flat (vane-sealing) film sees a bore->chamber
        # drop, with the outer end at the piece's own chamber (IN=+x=suction,
        # OUT=-x=compression) and the inner end at the bore. Gauge-relative-to-bore, so
        # the uniform bore pressure drops out of the net piece force (divergence theorem).
        suction_pa, compression_pa = chamber_pressures_at(theta)

        curved_reaction_x = 0.0
        curved_reaction_y = 0.0
        rotor_curved_moment = 0.0
        piece_accels = []
        films = []
        piece_detail = []  # per-piece (curved F, flat N, moments) for the sample diagnostics
        for side, ix, iy, ip in pieces:
            x_k, y_k, phi_k = state[ix], state[iy], state[ip]
            vx_k, vy_k, vphi_k = state[ix + 9], state[iy + 9], state[ip + 9]

            # Curved film (piece OD in the rotor groove); ecc = O_p - O_h (world).
            ecc_x, ecc_y = x_k - groove[0], y_k - groove[1]
            ecc_dot_x, ecc_dot_y = vx_k - groove_dot[0], vy_k - groove_dot[1]
            arc_center = (0.0 if side > 0.0 else pi) + phi_k
            entrainment_c = 0.5 * (phi_dot + vphi_k)  # mean groove+piece spin about O_h
            # Groove-relative-to-piece rotation shears the curved film (rotor swing drag).
            # Always the true relative spin: the film dissipates whether or not the model
            # couples that shear into the dynamics. ``curved_shear_moment`` gates the
            # COUPLING below, which is what it has always meant -- the friction loop
            # already counted curved loss with the flag off.
            shear_c = phi_dot - vphi_k

            # Curved-film gas boundary: the film lives on the sealing LAND, the full-height
            # rotor material between the groove's two openings -- the recess channel (4.0 MPa,
            # the reference) and the mouth blend (the piece's own chamber). Beyond the land the
            # arc faces gas, not oil, so restricting the film to the land IS the geometry.
            #
            # The land is defined in the PIECE-LOCAL frame with +local toward the mouth,
            # then mapped to world by `to_world`. Because the two pieces are mirror images
            # about the vane, that single mapping reproduces the mirror automatically -- and
            # it is also why the two ends swap which gas they open to: in world-ascending
            # order the IN piece meets the channel first, the OUT piece the mouth.
            face_start_c, face_end_c = arc_center - half_arc, arc_center + half_arc
            channel_first = side > 0.0  # IN: the channel is the ascending-order start
            chamber_c = suction_pa if side > 0.0 else compression_pa
            # ABSOLUTE pressure everywhere. Reynolds is linear in p, so subtracting a
            # constant from the boundary values AND the cavitation floor together is exactly
            # neutral -- but only over a CLOSED surface, and the piece surface was not closed
            # (the mouth and recess strips and the fillets were missing). Subtracting the
            # 4.0 MPa recess used to hide that, by zeroing most of what was left out. Working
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

            # Flat film (piece flat on the fixed vane) in the world frame: approach
            # along world x (toward the vane), slide along world y. The pad's ``s`` runs
            # from -L/2 (inner, radially toward O, the recess end) to +L/2 (outer, toward
            # the chamber), so pressure_start is the recess and pressure_end the chamber.
            approach = shift - side * x_k  # 0 at the reference x_k = side * shift
            approach_rate = -side * vx_k
            outer_pa = chamber_c
            # Gumbel floor, absolute -- BUSH_CAVITATION_PRESSURE_PA, see there for why it
            # is a constant and why zero is a lower bound rather than an estimate.
            #
            # The rule this replaced read the floor off the film's own boundary,
            # min(recess, chamber), on the argument that refrigerant-saturated oil cannot
            # hold a pressure below its feed. That argument needs the dissolved-gas
            # content to track the boundary within a revolution, and the diffusion time
            # across the film is two to three orders above the cycle. The journal film
            # keeps its ambient floor and is NOT changed here: both of its ends sit at the
            # 4.0 MPa recess, so "the pressure it is connected to" is unambiguous there
            # (PHYSICS.md 4.10). For the bush films it never was -- one end faces the
            # recess and the other the chamber -- which is what made the old rule vary
            # with crank angle.
            cav_f = (
                min(recess_pressure_pa, chamber_c)
                if cavitation_pressure_pa is None
                else cavitation_pressure_pa
            )
            # The wetted flat is not centred on the piece flat: near BDC its bottom overhangs
            # the vane's tip round and goes dry. The solver builds its pad about s = 0 from
            # ``film = (clearance - approach) + s * tilt``, so putting s = 0 on the WETTED
            # centre is exactly a shift of the approach (and of its rate) -- pure algebra
            # from that formula, needing nothing about what the tilt sign means.
            dry_flat = max(full_flat - flat_length, 0.0)
            wet_offset = 0.5 * dry_flat
            # The pad tilt is piece-local and mirrored, like the approach. A counter-clockwise
            # phi_k moves the flat point at s (world +y on both pieces) by -phi_k*s in x:
            # toward the vane on IN (+x side), away from it on OUT, so h = h_c - side*phi_k*s.
            # The film moment H*int(p s ds) is about that local tilt, so it maps back to the
            # world (counter-clockwise) piece moment with the same factor -side. Before
            # 2026-10-10 both pieces passed +phi_k and added the moment unmirrored, which is
            # right on OUT and inverted the wedge and its moment on IN.
            flat_tilt = -side * phi_k
            flat_tilt_rate = -side * vphi_k
            slider = _flat_film_on_piece(
                approach - wet_offset * flat_tilt,
                flat_tilt,
                approach_rate - wet_offset * flat_tilt_rate,
                flat_tilt_rate,
                vy_k,
                flat_length,
                height,
                flat_gap,
                n_s,
                pressure_start_pa=recess_pressure_pa,
                pressure_end_pa=outer_pa,
                cavitation_pressure_pa=cav_f,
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
            # mouth" is +y on BOTH pieces -- it is not mirrored -- while the tangent read off
            # the same angle, t = (-sin, cos)(arc_center), is +y on IN and -y on OUT. Anything
            # along t therefore needs `side` to undo a mirror that does not belong there.
            f_flat_x = slider.normal_force_n * cos(arc_center)
            f_flat_y = slider.normal_force_n * sin(arc_center)
            # Transfer the film resultant from the wetted centre to O_p. r x F with
            # r = wet_offset * (side * v) and F = N * u gives -wet_offset * side * N.
            f_flat_moment = -wet_offset * side * slider.normal_force_n
            flat_film_moment = -side * slider.moment_nm  # local tilt moment -> world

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
                    approach - wet_offset * flat_tilt,
                    flat_tilt,
                    flat_gap,
                    asperity,
                    flat_length,
                    height,
                    n_s,
                )
                asp_fx = asp_force * cos(arc_center)
                asp_fy = asp_force * sin(arc_center)
                asp_moment = -side * asp_moment  # local tilt moment -> world, as the film
                asp_moment -= wet_offset * side * asp_force  # same transfer as the film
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
                        asperity,
                        n_beta,
                    )

            # ---- Tangential (friction) forces on the piece -------------------------------
            # These were computed for POWER and thrown away, never fed back as forces. That
            # left the piece with no in-plane resistance along the vane at all -- which is the
            # one axis it actually travels on, out to the land's mouth edge (Section 6.5). All
            # four use the same expressions as the friction loop below, so power and force
            # cannot drift apart.
            #
            # Flat pad: the vane is fixed, so both the Couette drag and the asperity-borne
            # boundary friction oppose the piece's slide. They act on the flat face, a lever
            # ``flat_offset`` from O_p along the outward normal u, so each also torques the
            # piece; with the tangent perpendicular to u, r x F reduces to ``flat_offset * F_t``.
            #
            # ``asp_force`` is zero unless mixed lubrication is on, so this covers both.
            fric_fx, fric_fy, fric_moment = _flat_tangential_on_piece(
                side, arc_center, flat_offset, slider.shear_force_n, asp_force, vy_k
            )
            # Curved land: the rotor swings past the piece at ``shear_c``. The film's Couette
            # traction is a force here, not just a moment, because the land is a partial arc.
            # Boundary friction scales with the DISTRIBUTED asperity load (see
            # _curved_asperity_contact); its resultant is the normal resultant turned 90 deg
            # into the drag direction, while its moment does not cancel at all.
            shear_fx = arc.shear_force_x_n if curved_shear_moment else 0.0
            shear_fy = arc.shear_force_y_n if curved_shear_moment else 0.0
            shear_m = arc.shear_moment_nm if curved_shear_moment else 0.0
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
            for pressure_pa, start_key, end_key in (
                (gas_start_c, "face_start", "land_start"),  # face strip, start end
                (gas_end_c, "land_end", "face_end"),  # face strip, end end
                (gas_end_c, "face_end", "flat_end"),  # fillet, end end
                (gas_start_c, "flat_start", "face_start"),  # fillet, start end
                (
                    recess_pressure_pa,  # dry flat, always the low-y recess end
                    "flat_dry" if wet_first else "flat_end",
                    "flat_start" if wet_first else "flat_dry",
                ),
            ):
                seg_fx, seg_fy, seg_m = uniform_pressure_segment(
                    pressure_pa, height, corners[start_key], corners[end_key], (x_k, y_k)
                )
                gas_fx += seg_fx
                gas_fy += seg_fy
                gas_moment += seg_m

            # Piece equations of motion (absolute world frame). Every stretch of the piece
            # boundary is now accounted for -- curved film on the land, flat film on the
            # wetted flat, prescribed gas on the five strips between them -- so a uniform
            # pressure over the whole surface produces exactly zero net load, which is the
            # test this assembly has to pass.
            piece_accels.append(
                rigid_body_accelerations(
                    m_p,
                    i_p,
                    fc_x + asp_c_x + f_flat_x + asp_fx + gas_fx + fric_fx,
                    fc_y + asp_c_y + f_flat_y + asp_fy + gas_fy + fric_fy,
                    flat_film_moment + f_flat_moment + asp_moment + gas_moment + fric_moment,
                    piece_cm_out * cos(arc_center),
                    piece_cm_out * sin(arc_center),
                    vphi_k,
                )
            )

            # Rotor reaction on the groove at O_h, lever (O_h - O_b) = l_g * n. Everything the
            # curved land does to the piece it does equally and oppositely to the rotor, the
            # tangential terms included -- the film shear and the boundary friction are the
            # rotor dragging the piece, so the piece drags the rotor back. (The flat pad's
            # tangential terms have no rotor reaction: they land on the vane, which is fixed
            # in the cylinder, not on the rotor.)
            curved_x = fc_x + asp_c_x + shear_fx + curved_boundary_x
            curved_y = fc_y + asp_c_y + shear_fy + curved_boundary_y
            curved_reaction_x -= curved_x
            curved_reaction_y -= curved_y
            react_x, react_y = -curved_x, -curved_y
            rotor_curved_moment += (lever * n_hat[0]) * react_y - (lever * n_hat[1]) * react_x
            rotor_curved_moment -= shear_m
            rotor_curved_moment -= drag * FLAT_BOUNDARY_COEFF * asp_c_load * radius

            if want_films:
                # The film's own ``min_separation_m`` is now the minimum over the NARROWED
                # arc, so it saturates at the closure threshold and stops being a measurement.
                # The wear-margin number is the true gap over the whole land, closure included,
                # which is what the contact sees -- take it from there.
                curved_separation = float(
                    np.min(
                        curved_gap
                        - (
                            ecc_x * np.cos(np.linspace(beta_start_c, beta_end_c, n_beta))
                            + ecc_y * np.sin(np.linspace(beta_start_c, beta_end_c, n_beta))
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
                            "side": side,
                            # Rotor attitude, so an offline study can rebuild the sealing
                            # land (``rotor_land_interval``) rather than back it out of the
                            # narrowed interval below -- which is impossible on the frames
                            # where the land does not bind.
                            "phi_rotor": phi,
                            "flat": {
                                # Shifted onto the WETTED pad centre, exactly as handed to
                                # the solver -- the point of this payload is that an offline
                                # study reproduces the production call, so it must carry the
                                # shifted value and not the one measured at the flat centre.
                                "approach": approach - wet_offset * flat_tilt,
                                "tilt": flat_tilt,
                                "approach_rate": approach_rate - wet_offset * flat_tilt_rate,
                                "tilt_rate": flat_tilt_rate,
                                "slide_speed": vy_k,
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
        # friction), ported from mochi.contact. The OD touches the bore where the
        # rotor is farthest out: penetration = |O_b| - throw (R_cyl - R_r = throw), normal
        # along u = O_b/|O_b| (radially inward reaction), friction tangential at O_b + R_r u.
        seal_fx = seal_fy = seal_moment = seal_load = 0.0
        if seal_contact:
            bore_r = hypot(bore[0], bore[1])
            u_sx, u_sy = bore[0] / bore_r, bore[1] / bore_r
            overlap = bore_r - throw
            softened = 0.5 * (overlap + hypot(overlap, contact_smoothing_m))  # smooth max(.,0)
            seal_load = hertz_line_contact_force_n(softened, cyl_height)
            tangent = -copysign(1.0, contact_sliding_speed_m_s(geometry, theta))
            fric = seal_friction_coefficient * seal_load * tangent
            seal_fx = -seal_load * u_sx - fric * (-u_sy)
            seal_fy = -seal_load * u_sy - fric * u_sx
            seal_moment = -rotor_radius * fric  # friction lever R_r about O_b (normal: 0)

        # Rotor EOMs about the bore centre O_b, solved for the ABSOLUTE bore acceleration
        # and attitude acceleration (coupled through the CM offset under ``cm_coupling``):
        #   m_r a_B = F_gas + F_journal + sum(-F_c) + F_seal          (+ CM terms)
        #   I_r phi'' = M_gas + M_fric + curved + seal                 (+ CM terms)
        # then back to the deviation states: e_c'' = a_B - O_c'' = a_B + omega^2 O_c (constant
        # crank speed), dphi_r'' = phi'' - phi_ddot_ref.
        eps_j = min(hypot(e_jx, e_jy) / journal_clearance_m, _MAX_ECCENTRICITY_RATIO)
        omega_rel = journal_relative_speed_rad_s(geometry, theta)
        # The pin slides clockwise relative to the bore at every crank angle (shaft speed >>
        # rotor swing), so the journal shear drags the rotor clockwise: a fixed sign, not
        # one that follows the rotor's own swing direction.
        m_fric = -eccentric_friction_torque_nm(eps_j, omega_rel)
        a_bx, a_by, phi_ddot = rigid_body_accelerations(
            m_r,
            i_r,
            gx + f_jx + curved_reaction_x + seal_fx,
            gy + f_jy + curved_reaction_y + seal_fy,
            gm + m_fric + rotor_curved_moment + seal_moment,
            rotor_cm_n * n_hat[0] + rotor_cm_tau * tau_hat[0],
            rotor_cm_n * n_hat[1] + rotor_cm_tau * tau_hat[1],
            phi_dot,
        )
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

    # --- Initial condition: the prescribed reference at the start angle ---
    from mochi.geometry import prescribed_state

    start_theta = grid[1]  # first separated angle after the seal-over seam
    ref = prescribed_state(geometry, start_theta)
    groove_y0 = ref.cutout_center_m[1]
    phi0, ref_rate, _ = _reference_attitude(geometry, start_theta)
    # Reference groove velocity O_h' = O_c' + l_g phi_ref' tau, computed with the SAME
    # expression the RHS uses; the pieces start matching it so the stiff squeeze films
    # begin unloaded (ecc_dot = O_p' - O_h' = 0 at t_start).
    groove_vx0 = throw * omega * cos(start_theta) + lever * ref_rate * (-sin(phi0))
    groove_vy0 = -throw * omega * sin(start_theta) + lever * ref_rate * cos(phi0)

    # Warm-start the flat-film mixed contact: without it the gas load slowly drains the
    # 10 um film to its near-contact equilibrium over ~15 revolutions (a squeeze-limited
    # transient). The Greenwood-Tripp contact stiffens steeply near ~sigma, so a gas-loaded
    # pad settles at h ~ 1-2 sigma; start each loaded piece at 1.5 sigma to skip the slow
    # transient (the integration refines the exact value). Reference (unloaded) IC otherwise.
    x_in0, x_out0 = shift, -shift
    if flat_mixed_lubrication:
        suc0, comp0 = chamber_pressures_at(start_theta)
        h_eq = min(max(1.5 * asperity.roughness_m, _MIN_FILM_M), flat_gap)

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
        _, films, forces, moments, piece_detail = evaluate(theta, state, want_films=True)
        in_curved[j], in_flat[j], in_curved_sep[j], in_flat_sep[j] = films[0]
        out_curved[j], out_flat[j], out_curved_sep[j], out_flat_sep[j] = films[1]

        phi_ref, phi_dot_ref, _ = _reference_attitude(geometry, theta)
        phi = phi_ref + state[2]
        phi_dot = phi_dot_ref + state[11]
        bore = (throw * sin(theta) + state[0], throw * cos(theta) + state[1])
        groove = (bore[0] + lever * cos(phi), bore[1] + lever * sin(phi))
        ecc_in = hypot(state[3] - groove[0], state[4] - groove[1])
        ecc_out = hypot(state[6] - groove[0], state[7] - groove[1])
        curved_ecc_ratio[j] = max(ecc_in, ecc_out) / curved_gap

        if seal_contact:
            overlap = hypot(bore[0], bore[1]) - throw
            softened = 0.5 * (overlap + hypot(overlap, contact_smoothing_m))
            seal_normal[j] = hertz_line_contact_force_n(softened, cyl_height)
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

        # Crank-pin journal friction, same expression as mochi.journal: the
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
        #   * the flat asperity load recomputed from ``shift - side*x``, without the
        #     wetted-pad shift ``- wet_offset*phi_k`` the EOM applies;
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
    )
