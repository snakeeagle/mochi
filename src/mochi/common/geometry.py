"""Mechanism geometry: kinematics, rotor contour, ports, chamber volume, outlines.

One file per component (2026-10-04). Merged from: ``kinematics``, ``rotor_profile``, ``ports``,
``chamber_volume``, ``bush_outline``.
Each section below starts with that module's original documentation.
"""

from __future__ import annotations

from dataclasses import dataclass
from math import acos, atan2, cos, degrees, hypot, isfinite, pi, radians, sin, sqrt

import numpy as np
from numpy.typing import NDArray

from mochi.common import frames, inputs

# ================================================================================================
# kinematics -- Prescribed kinematics for the rotary-compressor test mechanism.
# ================================================================================================

MM = 1.0e-3

#: Geometry inputs (``inputs/geometry.toml``); drawing values in mm / deg, times MM here.
_GEOMETRY = inputs.current().geometry
_ROTARY, _PORTS = _GEOMETRY.rotary, _GEOMETRY.ports


@dataclass(frozen=True, slots=True)
class RotaryGeometry:
    """Geometry and physical speed in SI units."""

    cylinder_id_m: float
    rotor_od_m: float
    eccentricity_m: float
    cutout_radius_m: float
    cutout_offset_m: float
    vane_width_m: float
    vane_tip_distance_at_top_m: float
    frequency_hz: float
    # Axial cylinder height supplied by the collaborators (2026-07-16); used
    # to turn chamber cross-section areas into volumes.
    cylinder_height_m: float = _ROTARY.cylinder_height_mm * MM
    # Port timing supplied by the collaborators (2026-07-20), measured from
    # the vane centerline in the crank-angle sense (positive y toward
    # positive x). See PHYSICS.md section 3.4; these are independent supplied
    # numbers, not values derived from the vane width.
    suction_seal_angle_deg: float = _PORTS.suction_seal_angle_deg
    compression_start_angle_deg: float = _PORTS.compression_start_angle_deg
    discharge_port_span_deg: float = _PORTS.discharge_port_span_deg
    recompression_angle_deg: float = _PORTS.recompression_angle_deg
    # Stress-relief blend filleting each vane flank into the cylinder bore
    # (supplied 2026-07-23). See PHYSICS.md section 3.3.
    vane_cylinder_fillet_m: float = _ROTARY.vane_cylinder_fillet_mm * MM
    # Round on each corner of the fixed vane tip: the flank runs straight to
    # y_tip + this radius, then a quarter-circle to the tip flat. See
    # PHYSICS.md section 3.3.
    vane_tip_fillet_m: float = _ROTARY.vane_tip_fillet_mm * MM

    @classmethod
    def default(cls) -> RotaryGeometry:
        """Return the dimensions supplied for the first test mechanism.

        Dimensions from ``inputs/geometry.toml`` ``[rotary]``/``[ports]``; the rotation frequency
        from the default operating case (``inputs/registry.toml`` ``default_case``).
        """

        rotary, ports = _ROTARY, _PORTS
        return cls(
            cylinder_id_m=rotary.cylinder_id_mm * MM,  # nominal; tangency e = (ID - OD)/2 kept
            rotor_od_m=rotary.rotor_od_mm * MM,
            eccentricity_m=rotary.eccentricity_mm * MM,
            cutout_radius_m=0.5 * rotary.cutout_diameter_mm * MM,  # groove dia. (drawing)
            cutout_offset_m=rotary.cutout_offset_mm * MM,
            vane_width_m=rotary.vane_width_mm * MM,
            vane_tip_distance_at_top_m=rotary.vane_tip_distance_at_top_mm * MM,
            frequency_hz=float(inputs.current().case().data.frequency_hz),
            cylinder_height_m=rotary.cylinder_height_mm * MM,
            suction_seal_angle_deg=ports.suction_seal_angle_deg,
            compression_start_angle_deg=ports.compression_start_angle_deg,
            discharge_port_span_deg=ports.discharge_port_span_deg,
            recompression_angle_deg=ports.recompression_angle_deg,
            vane_cylinder_fillet_m=rotary.vane_cylinder_fillet_mm * MM,
            vane_tip_fillet_m=rotary.vane_tip_fillet_mm * MM,
        )

    @property
    def cylinder_radius_m(self) -> float:
        return 0.5 * self.cylinder_id_m

    @property
    def rotor_radius_m(self) -> float:
        return 0.5 * self.rotor_od_m

    @property
    def radial_clearance_m(self) -> float:
        return self.cylinder_radius_m - self.rotor_radius_m

    @property
    def angular_speed_rad_s(self) -> float:
        return 2.0 * 3.141592653589793 * self.frequency_hz

    @property
    def speed_rpm(self) -> float:
        return 60.0 * self.frequency_hz

    def validate(self) -> None:
        """Raise ``ValueError`` when the prescribed geometry is impossible."""

        values = (
            self.cylinder_id_m,
            self.rotor_od_m,
            self.eccentricity_m,
            self.cutout_radius_m,
            self.cutout_offset_m,
            self.vane_width_m,
            self.vane_tip_distance_at_top_m,
            self.frequency_hz,
            self.cylinder_height_m,
            self.suction_seal_angle_deg,
            self.compression_start_angle_deg,
            self.discharge_port_span_deg,
            self.recompression_angle_deg,
            self.vane_cylinder_fillet_m,
            self.vane_tip_fillet_m,
        )
        if not all(isfinite(value) for value in values):
            raise ValueError("All geometry and speed values must be finite.")
        if self.cylinder_id_m <= 0.0 or self.rotor_od_m <= 0.0:
            raise ValueError("Cylinder ID and rotor OD must be positive.")
        if self.rotor_radius_m >= self.cylinder_radius_m:
            raise ValueError("Rotor OD must be smaller than cylinder ID.")
        if self.eccentricity_m < 0.0:
            raise ValueError("Eccentricity cannot be negative.")
        if self.eccentricity_m > self.radial_clearance_m + 1.0e-12:
            raise ValueError("Eccentricity makes the rotor intersect the cylinder.")
        if self.cutout_radius_m <= 0.0:
            raise ValueError("Cutout radius must be positive.")
        if self.cutout_offset_m <= self.eccentricity_m:
            raise ValueError("Cutout offset must exceed the eccentricity.")
        if self.cutout_offset_m + self.cutout_radius_m > self.rotor_radius_m:
            raise ValueError("Circular cutout must fit inside the rotor OD.")
        if self.vane_width_m <= 0.0:
            raise ValueError("Vane width must be positive.")
        if self.vane_width_m >= 2.0 * self.cutout_radius_m:
            raise ValueError("Vane must be narrower than the circular cutout.")
        if not 0.0 < self.vane_tip_distance_at_top_m < self.cutout_offset_m:
            raise ValueError(
                "Top-position vane-tip distance must lie between the rotor and cutout centers."
            )
        if self.frequency_hz <= 0.0:
            raise ValueError("Frequency must be positive.")
        if self.cylinder_height_m <= 0.0:
            raise ValueError("Cylinder height must be positive.")
        port_angles = (
            self.suction_seal_angle_deg,
            self.compression_start_angle_deg,
            self.discharge_port_span_deg,
            self.recompression_angle_deg,
        )
        if any(angle <= 0.0 for angle in port_angles):
            raise ValueError("Port timing angles must be positive.")
        if self.suction_seal_angle_deg >= self.compression_start_angle_deg:
            raise ValueError("Suction must open before compression starts.")
        discharge_open_deg = 360.0 - self.recompression_angle_deg - self.discharge_port_span_deg
        if discharge_open_deg <= self.compression_start_angle_deg:
            raise ValueError("Discharge port must open after compression starts.")
        if self.vane_cylinder_fillet_m <= 0.0:
            raise ValueError("Vane-cylinder blend radius must be positive.")
        if 2.0 * self.vane_cylinder_fillet_m >= self.cylinder_radius_m - 0.5 * self.vane_width_m:
            raise ValueError("Vane-cylinder blend radius is too large to meet the bore.")
        if self.vane_tip_fillet_m <= 0.0:
            raise ValueError("Vane-tip round radius must be positive.")
        if 2.0 * self.vane_tip_fillet_m >= self.vane_width_m:
            raise ValueError("Vane-tip round radius is too large to leave a tip flat.")


@dataclass(frozen=True, slots=True)
class PrescribedState:
    """Position and orientation for one crank angle."""

    crank_angle_rad: float
    rotor_center_m: tuple[float, float]
    cutout_center_m: tuple[float, float]
    rotor_orientation_rad: float
    vane_tip_m: tuple[float, float]
    vane_length_m: float


def prescribed_state(geometry: RotaryGeometry, crank_angle_rad: float) -> PrescribedState:
    """Evaluate the constrained rotor and circular-cutout position.

    Angle zero (top dead center) places the rotor at the top of its orbit.
    Positive angle advances clockwise. The circular-cutout center remains on
    the fixed vertical vane axis. The stepped vane is integral with the
    cylinder, so its tip is fixed in the global frame; the supplied tip
    distance is the rotor-center-to-tip distance at top dead center, which
    places the tip at y = eccentricity + tip distance at every crank angle.
    The apparent planar overlap with the rotor silhouette is resolved by the
    axial stepped structure (PHYSICS.md section 3.3).
    """

    geometry.validate()
    eccentricity = geometry.eccentricity_m
    rotor_x, rotor_y = frames.crank_pin_position(eccentricity, crank_angle_rad)

    horizontal_to_axis = -rotor_x
    vertical_to_cutout = sqrt(max(geometry.cutout_offset_m**2 - horizontal_to_axis**2, 0.0))
    cutout_x = 0.0
    cutout_y = rotor_y + vertical_to_cutout
    orientation = atan2(vertical_to_cutout, horizontal_to_axis)

    vane_tip_y = eccentricity + geometry.vane_tip_distance_at_top_m
    vane_tip = (0.0, vane_tip_y)
    vane_length = geometry.cylinder_radius_m - vane_tip_y

    return PrescribedState(
        crank_angle_rad=crank_angle_rad,
        rotor_center_m=(rotor_x, rotor_y),
        cutout_center_m=(cutout_x, cutout_y),
        rotor_orientation_rad=orientation,
        vane_tip_m=vane_tip,
        vane_length_m=vane_length,
    )


def port_position(
    cylinder_radius_m: float,
    angle_from_positive_y_deg: float,
) -> tuple[float, float]:
    """Return a cylinder-wall point for an angle measured from positive y."""

    angle = radians(angle_from_positive_y_deg)
    return (
        cylinder_radius_m * sin(angle),
        cylinder_radius_m * cos(angle),
    )


def vane_fillet_geometry(
    geometry: RotaryGeometry,
) -> tuple[tuple[float, float], tuple[float, float], tuple[float, float]]:
    """Right-side vane-root blend: ``(centre, flank_tangent, bore_tangent)``.

    The blend of radius ``vane_cylinder_fillet_m`` is tangent to the vane
    flank at ``x = +vane_width / 2`` and internally tangent to the bore. Its
    centre therefore sits one blend radius outside the flank and one blend
    radius inside the bore. The left-side blend is the mirror image across
    the vane centreline. Points are global metres.
    """

    fillet_m = geometry.vane_cylinder_fillet_m
    half_width_m = 0.5 * geometry.vane_width_m
    bore_m = geometry.cylinder_radius_m
    centre_x = half_width_m + fillet_m
    centre_y = sqrt((bore_m - fillet_m) ** 2 - centre_x**2)
    flank_tangent = (half_width_m, centre_y)
    scale = bore_m / (bore_m - fillet_m)
    bore_tangent = (centre_x * scale, centre_y * scale)
    return (centre_x, centre_y), flank_tangent, bore_tangent


def vane_tip_round(
    geometry: RotaryGeometry,
) -> tuple[float, float, tuple[float, float], tuple[float, float]]:
    """Right-corner vane-tip round: ``(tip_y, flank_top, centre, tip_tangent)``.

    Each corner of the fixed vane tip is rounded by ``vane_tip_fillet_m``: the
    flank at ``x = +vane_width / 2`` runs straight down to ``flank_top = y_tip +
    R``, then a quarter-circle of radius ``R`` curves in to the tip flat at
    ``y_tip``, tangent there at ``x = +(vane_width / 2 - R)``. Returns the tip
    ``y`` (from :func:`prescribed_state`, fixed in the global frame), the straight
    flank's lowest ``y`` (``flank_top``), the arc centre, and the tip-flat tangent
    point. The left corner is the mirror across ``x = 0``. Global metres.
    """

    radius_m = geometry.vane_tip_fillet_m
    half_width_m = 0.5 * geometry.vane_width_m
    tip_y = geometry.eccentricity_m + geometry.vane_tip_distance_at_top_m
    flank_top = tip_y + radius_m
    centre = (half_width_m - radius_m, flank_top)
    tip_tangent = (half_width_m - radius_m, tip_y)
    return tip_y, flank_top, centre, tip_tangent


def distance(point_a: tuple[float, float], point_b: tuple[float, float]) -> float:
    """Return planar distance, primarily for validation and diagnostics."""

    return hypot(point_b[0] - point_a[0], point_b[1] - point_a[1])


# ================================================================================================
# rotor_profile -- Rotor boundary contour for the confirmed compressor geometry.
# ================================================================================================
# The rotor is not a plain disc: the inlet side of its outside diameter is cut
# by a straight, and the chamber-side opening that admits the vane is bounded by two
# tangent-continuous lips that differ between the inlet and outlet sides. This
# module turns those dimensions into drawable polylines; see PHYSICS.md
# section 3.3 for the dimensions and their provenance.

Point = tuple[float, float]


@dataclass(frozen=True, slots=True)
class MouthGeometry:
    """Chamber-side opening and lip dimensions, all angles at the rotor center."""

    flat_start_rad: float
    flat_end_rad: float
    flat_end_radius_m: float
    outlet_tangent_rad: float
    inlet_sweep_rad: float
    outlet_sweep_rad: float
    lip_radius_m: float
    blend_radius_m: float

    @classmethod
    def default(cls) -> MouthGeometry:
        """Return the confirmed chamber-side opening dimensions.

        2026-07-20; values in ``inputs/geometry.toml`` [mouth].
        """

        mouth = _GEOMETRY.mouth
        return cls(
            flat_start_rad=radians(mouth.flat_start_deg),
            flat_end_rad=radians(mouth.flat_end_deg),
            flat_end_radius_m=mouth.flat_end_radius_mm * MM,
            outlet_tangent_rad=radians(mouth.outlet_tangent_deg),
            inlet_sweep_rad=radians(mouth.inlet_sweep_deg),
            outlet_sweep_rad=radians(mouth.outlet_sweep_deg),
            lip_radius_m=mouth.lip_radius_mm * MM,
            blend_radius_m=mouth.blend_radius_mm * MM,
        )

    def validate(self, geometry: RotaryGeometry) -> None:
        """Raise ``ValueError`` when the chamber-side opening cannot sit on this rotor."""

        values = (
            self.flat_start_rad,
            self.flat_end_rad,
            self.flat_end_radius_m,
            self.outlet_tangent_rad,
            self.inlet_sweep_rad,
            self.outlet_sweep_rad,
            self.lip_radius_m,
            self.blend_radius_m,
        )
        if not all(isfinite(value) for value in values):
            raise ValueError("All chamber-side opening dimensions must be finite.")
        if not 0.0 < self.flat_end_rad < self.flat_start_rad < 0.5 * pi:
            raise ValueError("Inlet flat must run from a larger to a smaller angle.")
        if not 0.0 < self.outlet_tangent_rad < 0.5 * pi:
            raise ValueError("Outlet tangent angle must lie between 0 and 90 degrees.")
        if not 0.0 < self.flat_end_radius_m < geometry.rotor_radius_m:
            raise ValueError("Inlet flat must end inside the rotor outside diameter.")
        if self.lip_radius_m <= 0.0 or self.blend_radius_m <= 0.0:
            raise ValueError("Lip radii must be positive.")
        if self.inlet_sweep_rad <= 0.0 or self.outlet_sweep_rad <= 0.0:
            raise ValueError("Lip sweeps must be positive.")


@dataclass(frozen=True, slots=True)
class RotorContour:
    """Rotor boundary at one crank angle, in global metres.

    The three polylines are the real material edges and share endpoints:
    ``od_arc`` runs from the inlet flat start the long way round to the
    outlet tangent point, ``inlet_flat`` from that same start to the flat's
    end, and ``mouth_path`` from the flat's end through both lips and the
    groove back to the outlet tangent point. ``material`` closes them into a
    single filled outline.
    """

    od_arc: tuple[Point, ...]
    inlet_flat: tuple[Point, ...]
    mouth_path: tuple[Point, ...]
    material: tuple[Point, ...]


def _solve_lip(
    start: Point,
    direction: Point,
    sweep_rad: float,
    offset_m: float,
    groove_radius_m: float,
    lip_radius_m: float,
    blend_radius_m: float,
    arc_points: int = 41,
    blend_points: int = 31,
) -> tuple[list[Point], float]:
    """One lip in rotor-local (transverse, axial) metres.

    Travels from ``start`` along ``direction``: a ``lip_radius_m`` arc of
    ``sweep_rad``, a straight, then a ``blend_radius_m`` arc tangent to the
    groove circle. Returns the points and the groove-blend angle.
    """

    centre = (
        start[0] - lip_radius_m * direction[1],
        start[1] + lip_radius_m * direction[0],
    )
    start_az = atan2(start[1] - centre[1], start[0] - centre[0])
    arc = [
        (
            centre[0] + lip_radius_m * cos(start_az + sweep_rad * i / (arc_points - 1)),
            centre[1] + lip_radius_m * sin(start_az + sweep_rad * i / (arc_points - 1)),
        )
        for i in range(arc_points)
    ]
    heading = start_az + sweep_rad + 0.5 * pi
    along = (cos(heading), sin(heading))
    normal = (-along[1], along[0])
    end = arc[-1]
    to_groove_x = end[0] + blend_radius_m * normal[0]
    to_groove_y = end[1] + blend_radius_m * normal[1] - offset_m
    linear = 2.0 * (to_groove_x * along[0] + to_groove_y * along[1])
    constant = (
        to_groove_x * to_groove_x
        + to_groove_y * to_groove_y
        - (groove_radius_m + blend_radius_m) ** 2
    )
    discriminant = linear * linear - 4.0 * constant
    if discriminant < 0.0:
        raise ValueError("Lip cannot be blended into the circular groove.")
    straight = (-linear - sqrt(discriminant)) / 2.0
    joint = (end[0] + straight * along[0], end[1] + straight * along[1])
    blend_centre = (
        joint[0] + blend_radius_m * normal[0],
        joint[1] + blend_radius_m * normal[1],
    )
    span = hypot(blend_centre[0], blend_centre[1] - offset_m)
    touch = (
        groove_radius_m * blend_centre[0] / span,
        offset_m + groove_radius_m * (blend_centre[1] - offset_m) / span,
    )
    joint_az = atan2(joint[1] - blend_centre[1], joint[0] - blend_centre[0])
    touch_az = atan2(touch[1] - blend_centre[1], touch[0] - blend_centre[0])
    blend_sweep = (touch_az - joint_az) % (2.0 * pi)
    blend = [
        (
            blend_centre[0] + blend_radius_m * cos(joint_az + blend_sweep * i / (blend_points - 1)),
            blend_centre[1] + blend_radius_m * sin(joint_az + blend_sweep * i / (blend_points - 1)),
        )
        for i in range(blend_points)
    ]
    beta = atan2(touch[0], touch[1] - offset_m)
    return [start] + arc + [joint] + blend, beta


def rotor_contour(
    geometry: RotaryGeometry,
    crank_angle_rad: float,
    mouth: MouthGeometry | None = None,
    od_points: int = 241,
    groove_points: int = 81,
) -> RotorContour:
    """Build the rotor boundary at one crank angle.

    Local coordinates are (transverse, axial) with the axial direction from
    the rotor center toward the groove center and the transverse direction
    positive toward the inlet.
    """

    mouth = MouthGeometry.default() if mouth is None else mouth
    mouth.validate(geometry)
    state = prescribed_state(geometry, crank_angle_rad)
    rotor_x, rotor_y = state.rotor_center_m
    groove_x, groove_y = state.cutout_center_m
    offset = geometry.cutout_offset_m
    axial = ((groove_x - rotor_x) / offset, (groove_y - rotor_y) / offset)
    transverse = (axial[1], -axial[0])

    def to_world(points: list[Point], mirror: bool = False) -> tuple[Point, ...]:
        sign = -1.0 if mirror else 1.0
        return tuple(
            (
                rotor_x + p[1] * axial[0] + sign * p[0] * transverse[0],
                rotor_y + p[1] * axial[1] + sign * p[0] * transverse[1],
            )
            for p in points
        )

    radius = geometry.rotor_radius_m
    flat_start = (
        radius * sin(mouth.flat_start_rad),
        radius * cos(mouth.flat_start_rad),
    )
    flat_end = (
        mouth.flat_end_radius_m * sin(mouth.flat_end_rad),
        mouth.flat_end_radius_m * cos(mouth.flat_end_rad),
    )
    run = (flat_end[0] - flat_start[0], flat_end[1] - flat_start[1])
    length = hypot(*run)
    inlet_lip, inlet_beta = _solve_lip(
        flat_end,
        (run[0] / length, run[1] / length),
        mouth.inlet_sweep_rad,
        offset,
        geometry.cutout_radius_m,
        mouth.lip_radius_m,
        mouth.blend_radius_m,
    )
    outlet_start = (
        radius * sin(mouth.outlet_tangent_rad),
        radius * cos(mouth.outlet_tangent_rad),
    )
    outlet_lip, outlet_beta = _solve_lip(
        outlet_start,
        (-cos(mouth.outlet_tangent_rad), sin(mouth.outlet_tangent_rad)),
        mouth.outlet_sweep_rad,
        offset,
        geometry.cutout_radius_m,
        mouth.lip_radius_m,
        mouth.blend_radius_m,
    )

    span = 2.0 * pi - mouth.flat_start_rad - mouth.outlet_tangent_rad
    od_local = [
        (
            radius * sin(mouth.flat_start_rad + span * i / (od_points - 1)),
            radius * cos(mouth.flat_start_rad + span * i / (od_points - 1)),
        )
        for i in range(od_points)
    ]
    groove_span = 2.0 * pi - inlet_beta - outlet_beta
    groove_local = [
        (
            geometry.cutout_radius_m * sin(inlet_beta + groove_span * i / (groove_points - 1)),
            offset
            + geometry.cutout_radius_m * cos(inlet_beta + groove_span * i / (groove_points - 1)),
        )
        for i in range(groove_points)
    ]

    od_arc = to_world(od_local)
    inlet_flat = to_world([flat_start, flat_end])
    mouth_path = (
        to_world(inlet_lip)
        + to_world(groove_local)
        + tuple(reversed(to_world(outlet_lip, mirror=True)))
    )
    material = od_arc + tuple(reversed(mouth_path))
    return RotorContour(
        od_arc=od_arc,
        inlet_flat=inlet_flat,
        mouth_path=mouth_path,
        material=material,
    )


# ================================================================================================
# ports -- Port angular windows and the characteristic angles they define.
# ================================================================================================
# Ports were display markers until now: a single angle each, drawn on the bore
# and used by nothing. This module turns them into angular windows and derives
# the four characteristic angles the chamber pressure rule needs. See
# PHYSICS.md section 3.4 for the supplied dimensions and their provenance.
#
# All angles use the crank-angle convention of ``kinematics``: measured from
# positive :math:`y` toward positive :math:`x`, which is clockwise on screen.
# Because the geometry forces exact rotor-cylinder tangency, the contact point
# sits at the bore angle equal to the crank angle, so a port window can be
# compared against the crank angle without any conversion.
#
# Do not mix this convention with ``PrescribedState.rotor_orientation_rad``,
# which is a conventional ``atan2`` angle measured counterclockwise from
# positive :math:`x`.

FULL_TURN_RAD = 2.0 * pi


@dataclass(frozen=True, slots=True)
class PortWindow:
    """A bore-wall opening spanning ``[start_rad, end_rad]`` clockwise.

    The window may wrap through zero, in which case ``end_rad`` is smaller
    than ``start_rad`` once both are normalized to ``[0, 2*pi)``.
    """

    start_rad: float
    end_rad: float

    @property
    def span_rad(self) -> float:
        """Clockwise angular width, always positive."""

        span = (self.end_rad - self.start_rad) % FULL_TURN_RAD
        return FULL_TURN_RAD if span == 0.0 else span

    @property
    def centre_rad(self) -> float:
        """Mid-angle of the window, normalized to ``[0, 2*pi)``."""

        return (self.start_rad + 0.5 * self.span_rad) % FULL_TURN_RAD


@dataclass(frozen=True, slots=True)
class CharacteristicAngles:
    """The four geometric characteristic angles of the cycle.

    Named after the supplied drawing symbols: ``suction_open_rad`` is
    :math:`\\varphi`, ``compression_start_rad`` is :math:`\\beta`, and the
    discharge port spans :math:`\\gamma` ending :math:`\\delta` before top
    dead center.
    """

    suction_open_rad: float
    compression_start_rad: float
    discharge_open_rad: float
    discharge_close_rad: float


def contains(window: PortWindow, angle_rad: float) -> bool:
    """Return True when ``angle_rad`` lies inside ``window``.

    Both bounds are inclusive and the wrap through zero is handled, so a
    window written as ``[350 deg, 10 deg]`` contains zero.
    """

    offset = (angle_rad - window.start_rad) % FULL_TURN_RAD
    return offset <= window.span_rad


def characteristic_angles(geometry: RotaryGeometry) -> CharacteristicAngles:
    """Derive the characteristic angles from the geometry's port timing."""

    geometry.validate()
    close_deg = 360.0 - geometry.recompression_angle_deg
    return CharacteristicAngles(
        suction_open_rad=radians(geometry.suction_seal_angle_deg),
        compression_start_rad=radians(geometry.compression_start_angle_deg),
        discharge_open_rad=radians(close_deg - geometry.discharge_port_span_deg),
        discharge_close_rad=radians(close_deg),
    )


def suction_window(geometry: RotaryGeometry) -> PortWindow:
    """Return the suction port as an angular window on the bore.

    The port opens at phi, its near edge, and its far edge is the
    compression-start angle beta where the chamber loses the suction port.
    phi is a machined port location, independent of the vane, so it is not
    expected to equal any vane-derived angle (PHYSICS.md section 3.4).
    """

    angles = characteristic_angles(geometry)
    return PortWindow(
        start_rad=angles.suction_open_rad,
        end_rad=angles.compression_start_rad,
    )


def discharge_window(geometry: RotaryGeometry) -> PortWindow:
    """Return the discharge port as an angular window on the bore."""

    angles = characteristic_angles(geometry)
    return PortWindow(
        start_rad=angles.discharge_open_rad,
        end_rad=angles.discharge_close_rad,
    )


def discharge_port_radius_m(geometry: RotaryGeometry) -> float:
    """Return the discharge port radius implied by its angular span.

    The port is treated as a circular opening whose diameter equals the arc
    its angular span subtends on the bore.
    """

    window = discharge_window(geometry)
    return 0.5 * geometry.cylinder_radius_m * window.span_rad


def port_open_area_m2(geometry: RotaryGeometry, crank_angle_rad: float) -> float:
    """Return the discharge port area still open to the compression chamber.

    The rotor-cylinder contact sweeps across the port and closes it from
    zero rather than all at once, so the exposed area is the circular
    segment of the port lying on the compression-chamber side of the
    contact. This is the geometric factor that a later orifice flow or
    valve model needs; no flow is computed here.
    """

    if not isfinite(crank_angle_rad):
        raise ValueError("Crank angle must be finite.")
    window = discharge_window(geometry)
    radius_m = discharge_port_radius_m(geometry)
    # The compression chamber runs clockwise from the contact to the vane at
    # 2*pi, so the port belongs to it while the contact angle is the smaller
    # of the two. Both angles are normalized first and compared directly:
    # wrapping the difference into (-pi, pi] would lose that ordering and
    # read the port as shut through most of compression.
    offset_rad = (crank_angle_rad % FULL_TURN_RAD) - window.centre_rad
    offset_m = geometry.cylinder_radius_m * offset_rad
    if offset_m >= radius_m:
        return 0.0
    if offset_m <= -radius_m:
        return pi * radius_m * radius_m
    return radius_m * radius_m * acos(offset_m / radius_m) - offset_m * sqrt(
        radius_m * radius_m - offset_m * offset_m
    )


# ================================================================================================
# chamber_volume -- Chamber volumes from the true rotor contour, swing bush, and axial steps.
# ================================================================================================
# The circular-rotor approximation of :mod:`mochi.common.chamber` replaces the rotor
# by its outside-diameter disc, which discards the gas space inside the rotor
# chamber-side opening. That space is small against the swept volume but it is the whole of
# the volume trapped when the discharge port closes, so the approximation
# cannot support a recompression phase at all: it drives the trapped volume to
# zero and the polytropic pressure to infinity.
#
# This module integrates the real boundary instead: the rotor contour of
# :mod:`mochi.common.geometry`, the two swing-bush pieces, and the stepped vane.
# See PHYSICS.md section 3.4.
#
# Assumptions, all stated in PHYSICS.md section 3.4:
#
# * The swing bush keeps a fixed attitude and only translates with the groove
#   center. The rotor's relative tilt is not applied to the bush.
# * The 0.010 mm bush films against the vane and the groove are treated as
#   filled, so the bush seals the 4.0 MPa crank-side spaces away from the chamber
#   gas and those spaces carry no chamber volume.
# * The chamber-side opening runs through the full axial height; the vane is full thickness
#   down to ``full_vane_depth_m`` from the bore and only its two ledges block
#   the section below that.

FULL_TURN_DEG = 360.0
# Grid pitch of the area integration. The clearance volume changes by 0.3 %
# between this pitch and half of it, which sets the reported accuracy.
DEFAULT_GRID_STEP_M = 5.0e-5


@dataclass(frozen=True, slots=True)
class SwingBush:
    """Two half-moon pieces riding in the circular groove.

    Dimensions supplied 2026-07-20 and revised 2026-10-01 from the design drawing
    (PHYSICS.md section 3.3): outer diameter 15.944 mm and a 3.980 mm piece thickness
    ``R_p - d_f``, so the chord sits 3.992 mm from the centre. Each piece is the minor
    segment of a circle cut by a chord ``flat_offset_m`` from its own center, with both
    corners rounded by ``fillet_radius_m``. ``piece_shift_m`` is the reference position
    only -- it cancels out of both film gaps -- and at it the films are 12 um (flat) and
    8.5 um (curved) with the revised dimensions.
    """

    # inputs/geometry.toml [swing_bush]
    piece_outer_radius_m: float = 0.5 * _GEOMETRY.swing_bush.outer_diameter_mm * MM
    flat_offset_m: float = (
        0.5 * _GEOMETRY.swing_bush.outer_diameter_mm * MM
        - _GEOMETRY.swing_bush.piece_thickness_mm * MM
    )
    fillet_radius_m: float = _GEOMETRY.swing_bush.fillet_radius_mm * MM
    piece_shift_m: float = _GEOMETRY.swing_bush.piece_shift_mm * MM

    def validate(self, geometry: RotaryGeometry) -> None:
        """Raise ``ValueError`` when the bush cannot sit in the groove."""

        values = (
            self.piece_outer_radius_m,
            self.flat_offset_m,
            self.fillet_radius_m,
            self.piece_shift_m,
        )
        if not all(isfinite(value) for value in values):
            raise ValueError("All swing-bush dimensions must be finite.")
        if self.piece_outer_radius_m <= 0.0 or self.fillet_radius_m <= 0.0:
            raise ValueError("Swing-bush radii must be positive.")
        if not 0.0 < self.flat_offset_m < self.piece_outer_radius_m:
            raise ValueError("Bush flat must lie inside its own piece radius.")
        if self.piece_outer_radius_m + self.piece_shift_m > geometry.cutout_radius_m:
            raise ValueError("Swing bush must fit inside the circular groove.")

    def half_arc_rad(self) -> float:
        """Return the half-angle of the cylindrical face, from the fillet."""

        return float(
            np.arccos(
                (self.flat_offset_m + self.fillet_radius_m)
                / (self.piece_outer_radius_m - self.fillet_radius_m)
            )
        )

    def occupies(
        self,
        x_m: NDArray[np.float64],
        y_m: NDArray[np.float64],
        groove_centre_m: tuple[float, float],
    ) -> NDArray[np.bool_]:
        """Return a mask of the points covered by either bush piece.

        Volume classification only; not for surface integrals (the groove arc lies outside the
        piece outline by the curved clearance, so no rotor-contour point is ever covered). The
        rotor gas load splits the groove arc with :func:`mochi.common.chamber.groove_arc_regions`.
        """

        groove_x, groove_y = groove_centre_m
        covered = np.zeros(x_m.shape, dtype=bool)
        corner_x = self.flat_offset_m + self.fillet_radius_m
        corner_y = np.sqrt(
            (self.piece_outer_radius_m - self.fillet_radius_m) ** 2 - corner_x * corner_x
        )
        for side in (1.0, -1.0):
            # Each piece is shifted toward its own side of the vane.
            local_x = side * (x_m - (groove_x + side * self.piece_shift_m))
            local_y = y_m - groove_y
            piece = (np.hypot(local_x, local_y) <= self.piece_outer_radius_m) & (
                local_x >= self.flat_offset_m
            )
            fillet = np.minimum(
                np.hypot(local_x - corner_x, local_y - corner_y),
                np.hypot(local_x - corner_x, local_y + corner_y),
            )
            outside_fillet = (
                (local_x < corner_x)
                & (np.abs(local_y) > corner_y)
                & (fillet > self.fillet_radius_m)
            )
            covered |= piece & ~outside_fillet
        return covered


@dataclass(frozen=True, slots=True)
class AxialBands:
    """Axial structure of the stepped vane (PHYSICS.md section 3.3).

    The vane is full thickness from the bore down to ``full_vane_depth_m``
    and continues as two ledges of ``ledge_thickness_m`` each. Between the
    ledges the section is open to the chamber.
    """

    full_vane_depth_m: float = _GEOMETRY.axial_bands.full_vane_depth_mm * MM  # inputs/geometry.toml
    ledge_thickness_m: float = _GEOMETRY.axial_bands.ledge_thickness_mm * MM

    def validate(self, geometry: RotaryGeometry) -> None:
        """Raise ``ValueError`` when the axial steps do not fit the height."""

        if not isfinite(self.full_vane_depth_m) or not isfinite(self.ledge_thickness_m):
            raise ValueError("All axial band dimensions must be finite.")
        if self.full_vane_depth_m <= 0.0 or self.ledge_thickness_m <= 0.0:
            raise ValueError("Axial band dimensions must be positive.")
        if 2.0 * self.ledge_thickness_m >= geometry.cylinder_height_m:
            raise ValueError("Vane ledges must be thinner than the cylinder height.")

    def open_gap_m(self, geometry: RotaryGeometry) -> float:
        """Return the height left open between the two ledges."""

        return geometry.cylinder_height_m - 2.0 * self.ledge_thickness_m


@dataclass(frozen=True, slots=True)
class TrueChamberVolumes:
    """Chamber volumes at one crank angle from the real boundary."""

    crank_angle_rad: float
    suction_volume_m3: float
    discharge_volume_m3: float
    mouth_cavity_volume_m3: float
    grid_step_m: float


def _points_in_polygon(
    x_m: NDArray[np.float64],
    y_m: NDArray[np.float64],
    polygon: NDArray[np.float64],
) -> NDArray[np.bool_]:
    """Vectorized even-odd ray casting.

    NumPy is already a dependency; a polygon predicate does not justify
    adding a geometry library.
    """

    inside = np.zeros(x_m.shape, dtype=bool)
    start = polygon
    end = np.roll(polygon, -1, axis=0)
    for (x0, y0), (x1, y1) in zip(start, end, strict=True):
        if y0 == y1:
            continue
        straddles = (y0 > y_m) != (y1 > y_m)
        crossing_x = x0 + (y_m - y0) * (x1 - x0) / (y1 - y0)
        inside ^= straddles & (x_m < crossing_x)
    return inside


def _mouth_cavity_polygon(
    geometry: RotaryGeometry,
    crank_angle_rad: float,
    mouth: MouthGeometry | None,
) -> NDArray[np.float64]:
    """Return the gas cavity inside the rotor outside diameter.

    The rotor material is the outside-diameter disc minus this cavity, which
    is bounded by the short outside-diameter arc across the chamber-side opening, the inlet
    flat, and the chamber-side path through both lips and the groove.
    """

    contour = rotor_contour(geometry, crank_angle_rad, mouth=mouth)
    state = prescribed_state(geometry, crank_angle_rad)
    centre_x, centre_y = state.rotor_center_m
    azimuth = [atan2(y - centre_y, x - centre_x) for x, y in contour.od_arc]
    start_az = azimuth[-1]
    # The closing arc must keep turning the same way as the stored arc,
    # otherwise it retraces it and the polygon becomes the whole disc.
    step = (azimuth[1] - azimuth[0] + pi) % (2.0 * pi) - pi
    if step < 0.0:
        sweep = -((start_az - azimuth[0]) % (2.0 * pi))
    else:
        sweep = (azimuth[0] - start_az) % (2.0 * pi)
    radius = geometry.rotor_radius_m
    steps = 61
    short_arc = [
        (
            centre_x + radius * cos(start_az + sweep * index / (steps - 1)),
            centre_y + radius * sin(start_az + sweep * index / (steps - 1)),
        )
        for index in range(steps)
    ]
    cavity = short_arc + [contour.inlet_flat[1]] + list(contour.mouth_path)
    return np.asarray(cavity, dtype=float)


def true_chamber_volumes(
    geometry: RotaryGeometry,
    crank_angle_rad: float,
    bush: SwingBush | None = None,
    bands: AxialBands | None = None,
    mouth: MouthGeometry | None = None,
    grid_step_m: float = DEFAULT_GRID_STEP_M,
) -> TrueChamberVolumes:
    """Integrate the suction and discharge gas volumes at one crank angle.

    The split follows :mod:`mochi.common.chamber`: the suction chamber runs
    clockwise from the vane to the rotor-cylinder contact and the discharge
    chamber continues clockwise back to the vane. Unlike the circular-rotor
    approximation this stays finite through the whole revolution, because
    the chamber-side cavity never closes.
    """

    if not isfinite(crank_angle_rad):
        raise ValueError("Crank angle must be finite.")
    if not isfinite(grid_step_m) or grid_step_m <= 0.0:
        raise ValueError("Grid step must be positive and finite.")
    geometry.validate()
    bush = SwingBush() if bush is None else bush
    bands = AxialBands() if bands is None else bands
    bush.validate(geometry)
    bands.validate(geometry)

    state = prescribed_state(geometry, crank_angle_rad)
    rotor_x, rotor_y = state.rotor_center_m
    bore_radius = geometry.cylinder_radius_m
    axis = np.arange(-bore_radius, bore_radius, grid_step_m) + 0.5 * grid_step_m
    grid_x, grid_y = np.meshgrid(axis, axis)

    inside_bore = grid_x * grid_x + grid_y * grid_y <= bore_radius * bore_radius
    from_rotor = np.hypot(grid_x - rotor_x, grid_y - rotor_y)
    inside_rotor_od = from_rotor <= geometry.rotor_radius_m

    # The cavity polygon only spans the chamber-side opening, so the ray casting runs on a
    # small window instead of the whole bore.
    cavity = _mouth_cavity_polygon(geometry, crank_angle_rad, mouth)
    window = (
        (grid_x >= cavity[:, 0].min())
        & (grid_x <= cavity[:, 0].max())
        & (grid_y >= cavity[:, 1].min())
        & (grid_y <= cavity[:, 1].max())
    )
    in_cavity = np.zeros(grid_x.shape, dtype=bool)
    in_cavity[window] = _points_in_polygon(grid_x[window], grid_y[window], cavity)

    material = inside_rotor_od & ~in_cavity
    occupied_by_bush = bush.occupies(grid_x, grid_y, state.cutout_center_m)
    free = inside_bore & ~material & ~occupied_by_bush

    vane_column = (np.abs(grid_x) <= 0.5 * geometry.vane_width_m) & (grid_y >= state.vane_tip_m[1])
    full_vane = vane_column & (grid_y >= bore_radius - bands.full_vane_depth_m)
    height = np.where(
        vane_column & ~full_vane,
        bands.open_gap_m(geometry),
        geometry.cylinder_height_m,
    )
    height[full_vane] = 0.0
    # The vane-root blends are full-height solid on each side of the vane,
    # so they carry no gas: the pocket between the vane flank, the bore, and
    # the blend arc becomes material.
    (centre_x, centre_y), _, (bore_tangent_x, _) = vane_fillet_geometry(geometry)
    fillet_radius = geometry.vane_cylinder_fillet_m
    half_width = 0.5 * geometry.vane_width_m
    corner_y = sqrt(bore_radius**2 - half_width**2)
    for side in (1.0, -1.0):
        local_x = side * grid_x
        pocket = (
            (local_x >= half_width)
            & (local_x <= bore_tangent_x)
            & (grid_y >= centre_y)
            & (grid_y <= corner_y)
            & inside_bore
            & ((local_x - centre_x) ** 2 + (grid_y - centre_y) ** 2 >= fillet_radius**2)
        )
        height[pocket] = 0.0

    bore_angle_deg = np.degrees(np.arctan2(grid_x, grid_y)) % FULL_TURN_DEG
    contact_deg = degrees(crank_angle_rad) % FULL_TURN_DEG
    cell_area = grid_step_m * grid_step_m
    suction = free & (bore_angle_deg < contact_deg)
    discharge = free & ~suction
    return TrueChamberVolumes(
        crank_angle_rad=crank_angle_rad,
        suction_volume_m3=float((suction * height).sum() * cell_area),
        discharge_volume_m3=float((discharge * height).sum() * cell_area),
        mouth_cavity_volume_m3=float(((free & inside_rotor_od) * height).sum() * cell_area),
        grid_step_m=grid_step_m,
    )


def clearance_volume_m3(
    geometry: RotaryGeometry,
    bush: SwingBush | None = None,
    bands: AxialBands | None = None,
    mouth: MouthGeometry | None = None,
    grid_step_m: float = DEFAULT_GRID_STEP_M,
) -> float:
    """Return the volume trapped when the discharge port closes.

    This is the clearance volume the recompression phase starts from. It is
    a derived quantity, not a supplied one: the geometry fixes it.
    """

    angles = characteristic_angles(geometry)
    volumes = true_chamber_volumes(
        geometry,
        angles.discharge_close_rad,
        bush=bush,
        bands=bands,
        mouth=mouth,
        grid_step_m=grid_step_m,
    )
    return volumes.discharge_volume_m3


def mouth_cavity_area_m2(
    geometry: RotaryGeometry,
    crank_angle_rad: float,
    bush: SwingBush | None = None,
    mouth: MouthGeometry | None = None,
    grid_step_m: float = DEFAULT_GRID_STEP_M,
) -> float:
    """Return the free cross-section area inside the rotor chamber-side opening.

    PHYSICS.md section 3.3 recorded this as roughly 30 mm^2 while it was a
    neglected volume; this function is the independent measurement of it.
    """

    volumes = true_chamber_volumes(
        geometry,
        crank_angle_rad,
        bush=bush,
        mouth=mouth,
        grid_step_m=grid_step_m,
    )
    return volumes.mouth_cavity_volume_m3 / geometry.cylinder_height_m


# ================================================================================================
# bush_outline -- Shared 2-D outlines (in millimetres) for the swing-bush pieces and the vane
#   tongue.
# ================================================================================================
# Both the static ``results/`` figures (:mod:`scripts.generate_results`) and the coupled-orbit
# animation (:mod:`mochi.film9.animation`) need the *same* bush-piece and vane profiles as plain
# ``(xs, ys)`` millimetre point lists. Keeping the construction in one place stops the static
# figures and the animation from silently diverging when the geometry is tweaked. These mirror
# the canvas-space constructions drawn by :mod:`mochi.gui` (``_draw_swing_bush`` /
# ``_draw_cylinder_vane_outline``), which render straight onto a Tk canvas rather than returning
# point lists.


def bush_piece_outline_mm(
    centre_x_m: float, groove_y_m: float, side: float
) -> tuple[list[float], list[float]]:
    """One swing-bush piece outline in mm (mirrors ``gui._draw_swing_bush``)."""

    bush = SwingBush()
    radius = bush.piece_outer_radius_m
    fillet = bush.fillet_radius_m
    half_arc = bush.half_arc_rad()
    corner_x = bush.flat_offset_m + fillet
    corner_y = sqrt((radius - fillet) ** 2 - corner_x**2)
    fillet_start = atan2(radius * sin(half_arc) - corner_y, radius * cos(half_arc) - corner_x)
    xs: list[float] = []
    ys: list[float] = []

    def push(x_m: float, y_m: float) -> None:
        xs.append(x_m / MM)
        ys.append(y_m / MM)

    arc_steps, fillet_steps = 41, 8
    for index in range(arc_steps):
        angle = -half_arc + 2.0 * half_arc * index / (arc_steps - 1)
        push(centre_x_m + side * radius * cos(angle), groove_y_m + radius * sin(angle))
    for index in range(1, fillet_steps + 1):
        angle = fillet_start + (pi - fillet_start) * index / fillet_steps
        push(
            centre_x_m + side * (corner_x + fillet * cos(angle)),
            groove_y_m + corner_y + fillet * sin(angle),
        )
    push(centre_x_m + side * bush.flat_offset_m, groove_y_m + corner_y)
    push(centre_x_m + side * bush.flat_offset_m, groove_y_m - corner_y)
    for index in range(1, fillet_steps + 1):
        angle = pi + (pi - fillet_start) * index / fillet_steps
        push(
            centre_x_m + side * (corner_x + fillet * cos(angle)),
            groove_y_m - corner_y + fillet * sin(angle),
        )
    return xs, ys


def vane_outline_mm(
    geometry: RotaryGeometry, vane_tip_y_m: float, *, close_bore_arc: bool = True
) -> tuple[list[float], list[float]]:
    """Vane tongue outline in mm (mirrors ``gui._draw_cylinder_vane_outline``).

    ``close_bore_arc`` traces the short cylinder-bore arc across the top of the two root
    fillets so the filled polygon follows the bore (the static-figure convention). The
    zoomed-out animation leaves it off so the tongue closes with a straight chord, matching
    the profile that viewer has always drawn.
    """

    half_width = 0.5 * geometry.vane_width_m
    fillet = geometry.vane_cylinder_fillet_m
    (centre_x, centre_y), _, (bore_x, bore_y) = vane_fillet_geometry(geometry)
    blend_points = 16
    xs: list[float] = []
    ys: list[float] = []

    def push(x_m: float, y_m: float) -> None:
        xs.append(x_m / MM)
        ys.append(y_m / MM)

    # Right blend, bore tangent down to the flank tangent.
    right_start = atan2(bore_y - centre_y, bore_x - centre_x)
    for index in range(blend_points + 1):
        angle = right_start + (pi - right_start) * index / blend_points
        push(centre_x + fillet * cos(angle), centre_y + fillet * sin(angle))
    # Down the right flank to the tip round, across the shortened tip flat, up the left flank.
    tip_radius = geometry.vane_tip_fillet_m
    flank_top = vane_tip_y_m + tip_radius
    inner = half_width - tip_radius
    arc_steps = 8
    push(half_width, flank_top)
    for index in range(1, arc_steps + 1):
        angle = -0.5 * pi * index / arc_steps
        push(inner + tip_radius * cos(angle), flank_top + tip_radius * sin(angle))
    for index in range(arc_steps + 1):
        angle = -0.5 * pi - 0.5 * pi * index / arc_steps
        push(-inner + tip_radius * cos(angle), flank_top + tip_radius * sin(angle))
    # Left blend, flank tangent up to the bore tangent (index 0 lands on (-half_width, centre_y),
    # the flank tangent point). Same traversal order as gui._draw_cylinder_vane_outline.
    left_end = atan2(bore_y - centre_y, centre_x - bore_x)
    for index in range(blend_points + 1):
        angle = left_end * index / blend_points
        push(-centre_x + fillet * cos(angle), centre_y + fillet * sin(angle))
    if close_bore_arc:
        # Short bore arc across the top, left tangent back to the right tangent.
        bore = geometry.cylinder_radius_m
        right_bore_az = atan2(bore_y, bore_x)
        left_bore_az = pi - right_bore_az
        top_steps = 24
        for index in range(top_steps + 1):
            angle = left_bore_az + (right_bore_az - left_bore_az) * index / top_steps
            push(bore * cos(angle), bore * sin(angle))
    return xs, ys
