"""Rigid-body data and reference kinematics of the rotor and the two bush pieces.

Cut out of the 유막 9 자유도 module (:mod:`mochi.film9.dynamics`) on 2026-11-27 so that the
G-T contact model (:mod:`mochi.gt7.bush_contact6`) no longer imports the film model; the code
is unchanged. Holds: mass and moment of inertia from the modelled cross-sections
(``mass_properties``), the rotor / bush-piece inertia and centre-of-mass constants, the groove
openings and sealing land, the boundary-friction coefficient and its regularisation speeds,
the analytic reference attitude, the closed piece contour and its uniform-pressure loads, the
prescribed gas grid, and the rigid-body equations of motion about a point that is not the CM.
"""

from __future__ import annotations

from dataclasses import dataclass
from math import cos, hypot, pi, sin

import numpy as np

from mochi.common import inputs
from mochi.common.chamber import FULL_TURN_RAD, seal_over_half_angle_rad, true_gas_load
from mochi.common.films import AXIAL_CLEARANCE_M
from mochi.common.geometry import (
    DEFAULT_GRID_STEP_M,
    RotaryGeometry,
    SwingBush,
    _mouth_cavity_polygon,
    _points_in_polygon,
    prescribed_state,
)
from mochi.common.journal import (
    CAD_DEFAULT_DENSITY_KG_M3,
    JOURNAL_RADIUS_M,
    ROTOR_MATERIAL_DENSITY_KG_M3,
    crank_pin_entrainment_speed_rad_s,
)

# ================================================================================================
# mass_properties -- Solid-body mass and moment of inertia from the modelled cross-sections.
# ================================================================================================
# Materials (confirmed 2026-11-26): roller SKD11 (7700 kg/m^3), swing bush SKH51
# (8130 kg/m^3, the middle of the 8120-8140 M2-type range). The densities stay
# **editable**: change ``ROTOR_DENSITY_KG_M3`` / ``BUSH_DENSITY_KG_M3`` (or
# pass ``density_kg_m3``) and the mass and moment of inertia **rescale linearly** --
# both are ``rho * integral dA * H`` and ``rho * integral r^2 dA * H``, so a density
# edit changes them immediately, with no other input to touch.
#
# The cross-sections are the *same solid regions the pressure/volume model already
# classifies* (:mod:`mochi.common.geometry`, :mod:`mochi.common.geometry`): the rotor OD
# disc minus the chamber-side cavity minus the central crank-pin bore, and the two swing-bush
# pieces. They are integrated on the same raster as
# :func:`mochi.common.geometry.true_chamber_volumes` (mass/inertia are intrinsic body
# properties, so they are evaluated once at ``theta = 0``).
#
# This is the inertia data the D2 rotordynamics rung needs: the rotor/bush **lateral**
# equations of motion and the orbital inertial load ``m_r e omega^2`` that the
# quasi-static model dropped. See PHYSICS.md Section 4.8.

# EDITABLE material densities (PHYSICS.md 4.8). These drive the raster estimates below; the
# equations of motion use the CAD-based defaults ROTOR_MASS_KG / ROTOR_POLAR_INERTIA_KG_M2 /
# BUSH_PIECE_MASS_KG, which are rescaled from the CAD default density by the same ratio.
ROTOR_DENSITY_KG_M3 = ROTOR_MATERIAL_DENSITY_KG_M3  # SKD11 roller (7700)
_IN = inputs.current()
BUSH_DENSITY_KG_M3 = _IN.part_material("bush_piece").density_kg_m3  # SKH51 swing bush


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

    Solid = the OD disc (radius ``R_r`` about ``O_r``) minus the chamber-side cavity minus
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
    :meth:`mochi.common.geometry.SwingBush.occupies`. ``density_kg_m3`` defaults to the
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
    the rotor attitude. The chamber-side cavity removes material on the groove side, so the CM
    sits a couple of millimetres *away* from the groove (negative along ``n_hat``). Same
    solid mask as :func:`rotor_mass_properties`.

    Geometry check only; the equations of motion use ROTOR_CM_OFFSET_N_M / _TAU_M (CAD).
    The simplified section lacks the real roller's crank-side-channel steps and lightening, so
    this estimate (-2.13 mm) is far from the CAD offset (0.074 mm).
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
    overridable by the CAD-based ``BUSH_PIECE_MASS_KG`` (Section 4.8).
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


# Rotor polar inertia about its centre and single bush-piece mass (PHYSICS.md 4.8,
# 2026-11-26): CAD values at the CAD default steel density (7850 kg/m^3), rescaled by the
# density ratio of the confirmed materials (roller SKD11, bush SKH51). Uniform density, so
# the centres of mass do not move. Paired with ``ROTOR_MASS_KG`` (mochi.common.journal).
# Values: inputs/parts.toml [roller], [bush_piece].
ROTOR_CAD_POLAR_INERTIA_KG_M2 = _IN.parts.roller.cad_polar_inertia_kg_m2  # CAD at CAD default
ROTOR_POLAR_INERTIA_KG_M2 = (
    ROTOR_CAD_POLAR_INERTIA_KG_M2 * ROTOR_DENSITY_KG_M3 / CAD_DEFAULT_DENSITY_KG_M3
)  # 2.070e-4
BUSH_PIECE_CAD_MASS_KG = _IN.parts.bush_piece.cad_mass_kg  # CAD at CAD_DEFAULT_DENSITY_KG_M3
BUSH_PIECE_MASS_KG = (
    BUSH_PIECE_CAD_MASS_KG * BUSH_DENSITY_KG_M3 / CAD_DEFAULT_DENSITY_KG_M3
)  # 6.567e-3
# Rotor centre of mass relative to the bore centre O_b, rotor frame (n_hat = O_b -> groove,
# tau_hat = its CCW normal). CAD value (user, 2026-11-26): |r_G/B| = 0.074 mm. The CAD
# direction is not recorded; it is taken along -n_hat, the direction of the simplified-section
# estimate (-2.14 mm, +0.03 mm). Replace both components if the CAD direction becomes known.
# The simplified-section integral (rotor_centre_of_mass_offset_m) is kept as a geometry
# check only and is NOT used by any equation of motion.
ROTOR_CM_OFFSET_N_M = _IN.parts.roller.cm_offset_n_m
ROTOR_CM_OFFSET_TAU_M = _IN.parts.roller.cm_offset_tau_m

# Steel-on-steel boundary coefficient for the asperity-borne (boundary) friction.
FLAT_BOUNDARY_COEFF = _IN.contact.friction.bush_boundary  # inputs/contact.toml mu_b

# The rotor groove's two openings, from PHYSICS.md 3.3, as half-angles about the groove
# axis. Radially outward the MOUTH lets the groove see the chamber; radially inward the
# crank side CHANNEL lets it see the 4.0 MPa crank side. What is left between them is full-height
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
# Values: inputs/geometry.toml [groove].
GROOVE_MOUTH_HALF_RAD = pi * _IN.geometry.groove.mouth_half_angle_deg / 180.0  # to the chamber
GROOVE_CHANNEL_HALF_RAD = pi * _IN.geometry.groove.channel_half_angle_deg / 180.0  # to the crank
GROOVE_LAND_RAD = pi - GROOVE_MOUTH_HALF_RAD - GROOVE_CHANNEL_HALF_RAD  # 86.5 deg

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


# ---------------------------------------------------------------------------
# Reference kinematics (analytic pose, cheap; differenced for rates)
# ---------------------------------------------------------------------------


def _reference_attitude(geometry, theta: float) -> tuple[float, float, float]:
    """Reference rotor orientation and its time rate/acceleration at crank angle theta.

    ``phi_orient,ref`` is :attr:`PrescribedState.rotor_orientation_rad`; the rate and
    acceleration follow from the constant drive speed, ``d/dt = omega d/dtheta`` and
    ``d2/dt2 = omega^2 d2/dtheta2``, by central differences on the analytic pose.
    """

    from mochi.common.geometry import prescribed_state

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

    Returned ascending, so the first end is the crank-side channel on the IN piece and the
    chamber-side opening on the OUT piece -- the mirror, again.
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
    (:class:`mochi.common.geometry.SwingBush`). Its boundary is therefore closed by four
    stretches -- cylindrical face, fillet, flat, fillet -- and only the **corners** are
    needed, because a uniform pressure on any stretch depends on its endpoints alone
    (:func:`uniform_pressure_segment`).

    The face is split where the film actually lives. The rotor groove opens twice, radially
    outward to the chamber (the chamber-side opening) and radially inward to the crank side, and the
    full-height
    material between those openings is the sealing land the curved film runs on. Outside the
    land the face meets gas, not oil, so the two leftover strips are pressure boundaries
    rather than films.

    The flat is split too: near BDC the groove centre drops far enough that the bottom of
    the flat overhangs the vane's tip round and stops carrying a film (up to 0.470 mm of the
    11.940 mm flat, on 16% of the cycle -- :func:`mochi.common.films.flat_contact_length_m`).
    That strip sits at the low-y, crank end on both pieces, and the film's own boundary
    condition at that end is already the crank-side pressure, so the two join continuously.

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
    # back toward ``face_start``. The chamber end of the flat is the high-y one on both pieces,
    # so the dry strip -- at the low-y crank end -- is ``side`` steps from the far corner.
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


def _prescribe_gas(
    geometry,
    samples: int,
    trace,
    bush=None,
    port_conditions=None,
    *,
    recess_pressure_pa: float,
    land_mode: str,
):
    """Sample the gas force and rotor moment on a periodic grid (Section 4.13 style).

    The gas load is undefined in the small seal-over window (chambers merge); the grid
    runs over the separated range and the seam is bridged by a wrap point at 0 / 2*pi.
    Also carries the crank-pin journal entrainment speed, which is smooth everywhere.
    ``bush`` sets which rotor-contour spans the pieces cover; ``port_conditions`` is the
    keyword dict of port pressures and polytropic exponent for
    :func:`mochi.common.chamber.true_gas_load` (module constants when omitted).
    ``recess_pressure_pa`` and ``land_mode`` go to the groove-arc split of that load and are
    fixed by the calling model: ``"film"`` from :func:`integrate_rotor_bush_orbit`, ``"linear"``
    from the film-less contact model (:mod:`mochi.gt7.bush_contact6`).
    """

    half_angle = seal_over_half_angle_rad(geometry)
    inner = np.linspace(half_angle, FULL_TURN_RAD - half_angle, samples)
    gas_x = np.empty(samples)
    gas_y = np.empty(samples)
    moment = np.empty(samples)
    suction = np.empty(samples)
    compression = np.empty(samples)
    for index, angle in enumerate(inner):
        load = true_gas_load(
            geometry,
            float(angle),
            trace=trace,
            bush=bush,
            recess_pressure_pa=recess_pressure_pa,
            land_mode=land_mode,
            **(port_conditions or {}),
        )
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

    Uses the raster CM inertia (:func:`mochi.common.rigid_body.bush_piece_mass_properties`)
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
