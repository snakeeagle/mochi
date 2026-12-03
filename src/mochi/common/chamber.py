"""Chamber gas: port-timed pressure, indicated work, gas force on the rotor.

One file per component (2026-10-04). Merged from: ``chambers``, ``indicated_work``,
``gas_force``, ``true_gas_force``.
Each section below starts with that module's original documentation.
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
from math import asin, atan2, cos, degrees, hypot, inf, isfinite, pi, sin, sqrt

import numpy as np

from mochi.common import frames, inputs
from mochi.common.geometry import (
    DEFAULT_GRID_STEP_M,
    AxialBands,
    MouthGeometry,
    PrescribedState,
    RotaryGeometry,
    SwingBush,
    characteristic_angles,
    prescribed_state,
    rotor_contour,
    true_chamber_volumes,
)

# ================================================================================================
# chambers -- Chamber cross-section areas for the prescribed rotary mechanism.
# ================================================================================================
# The rotor is approximated by its full outside-diameter disc; the rotor slot
# and circular cutout are ignored and the drawn geometry is unchanged. The
# crescent between the cylinder bore and this disc is divided by the union of
# the vane and the rotor disc into a suction chamber on the inlet (+x) side and
# a discharge chamber on the outlet (-x) side. Volumes multiply a cross-section
# area by the axial cylinder height, and the accepted constant chamber pressure
# rule assigns each chamber its port pressure with seal-over mixing. See
# PHYSICS.md sections 3.1 and 3.2 for the equations and validity conditions.

FULL_TURN_RAD = 2.0 * pi

# The R22 rig quotes pressures in kgf/cm^2A ("A" = absolute); 1 kgf/cm^2 = 98066.5 Pa.
KGF_PER_CM2_PA = inputs.KGF_PER_CM2_PA

# The default operating case is ``inputs/registry.toml`` ``default_case`` (a file in
# ``inputs/cases/``); its pressures are the defaults of every chamber, film and orbit function.
# Today: cases/chamber_default.toml, 6.3 / 15.2 kgf/cm^2A = 0.618 / 1.491 MPa (user,
# 2026-10-21), i.e. 6.8 degC evaporating and 38.8 degC condensing saturation (CoolProp HEOS).
# Superseded 2026-10-20 values: 0.68 / 1.67 MPa. Earlier R410A rig: 0.82 / 3.24 MPa.
_DEFAULT_CASE = inputs.current().case()
SUCTION_PORT_PRESSURE_PA = _DEFAULT_CASE.suction_pa
DISCHARGE_PORT_PRESSURE_PA = _DEFAULT_CASE.discharge_pa

# Effective R22 polytropic exponent for p V**n = const along the real-gas
# isentrope from saturated vapour at 0.618 MPa to 1.491 MPa (CoolProp HEOS:
# 1.100 saturated to 1.105 at 10 K superheat; same method gives the earlier
# R410A 1.064-1.075 -> 1.07). From the default case.
DEFAULT_POLYTROPIC_EXPONENT = _DEFAULT_CASE.polytropic_exponent

# Discharge reed valves open only above the line pressure; the accepted
# approximation raises the delivery pressure by this fraction of the
# discharge-port pressure (typical small hermetic compressor loss 2-6%).
DISCHARGE_VALVE_RISE_FRACTION = 0.05

# Fixed absolute pressure of the sealed crank-side spaces above and below the
# rotor's thin 14.7 mm channel, held by the full-height rotor, the swing
# bush, and the vane (PHYSICS.md section 3.3). This is the reference the bush
# films are solved against (mochi.film9.dynamics), and the pressure at
# the crank-side-channel end of the curved film's sealing land.
#
# R22 rig (user, 2026-10-20): 16 kgf/cm^2A = 1.569 MPa absolute, above the
# 1.491 MPa discharge port (5 % above it). Earlier R410A rig: 4.0 MPa. From the default case;
# the gauge correction (16 kgf/cm^2G = 17.033 A) is recorded but not applied
# (R22_CONDITIONS.md 9.1).
RECESS_PRESSURE_PA = _DEFAULT_CASE.recess_pa


def require_recess_pressure(recess_pressure_pa: float) -> float:
    """Return the crank-side pressure, or fail if it is still undetermined."""

    if not (isfinite(recess_pressure_pa) and recess_pressure_pa > 0.0):
        raise ValueError(
            "Crank-side pressure is undetermined for the R22 rig: pass "
            "recess_pressure_pa (absolute Pa) explicitly. See R22_CONDITIONS.md."
        )
    return recess_pressure_pa


# Up to one nanometre of rotor-to-cylinder gap is treated as the ideal
# tangency seal; a larger gap connects the two chambers around the rotor.
SEALING_GAP_TOLERANCE_M = 1.0e-9

# Negative round-off no larger than this fraction of the crescent area is
# clamped to zero; a more negative area indicates a formula error.
RELATIVE_AREA_TOLERANCE = 1.0e-9


class ChamberSeparationError(ValueError):
    """The vane and rotor disc do not split the crescent into two chambers."""


@dataclass(frozen=True, slots=True)
class ChamberAreas:
    """Suction/discharge cross-section split at one crank angle."""

    crank_angle_rad: float
    suction_area_m2: float
    discharge_area_m2: float
    vane_area_in_crescent_m2: float
    crescent_area_m2: float


@dataclass(frozen=True, slots=True)
class ChamberVolumes:
    """Chamber volumes for the axial cylinder height."""

    crank_angle_rad: float
    cylinder_height_m: float
    suction_volume_m3: float
    discharge_volume_m3: float


@dataclass(frozen=True, slots=True)
class ChamberPressures:
    """Prescribed chamber pressures at one crank angle (absolute pascals)."""

    crank_angle_rad: float
    suction_pressure_pa: float
    discharge_pressure_pa: float
    valve_opening_pressure_pa: float
    seal_over_mixing: bool
    discharge_valve_open: bool


def seal_over_half_angle_rad(geometry: RotaryGeometry) -> float:
    """Half-width of the crank window where the contact hides under the vane.

    Inside ``(-half, +half)`` around crank angle zero the rotor-cylinder
    contact point lies within the vane width, the vane covers the tangency
    region, and the two chambers form one connected region. This is the
    physical seal-over instant where the finished suction chamber becomes the
    next compression chamber.
    """

    return asin(0.5 * geometry.vane_width_m / geometry.cylinder_radius_m)


def _circle_area_integral(x_m: float, radius_m: float) -> float:
    """Antiderivative of sqrt(radius**2 - x**2) used for circle-bounded strips."""

    # Clipping guards round-off at the circle edge only; callers keep the
    # argument inside the circle through the separation checks.
    clipped_ratio = min(max(x_m / radius_m, -1.0), 1.0)
    return 0.5 * (x_m * sqrt(max(radius_m**2 - x_m**2, 0.0)) + radius_m**2 * asin(clipped_ratio))


def _swept_crescent_area(geometry: RotaryGeometry, crank_angle_rad: float) -> float:
    """Crescent area swept clockwise from the vane centreline to the contact.

    Closed form of the integral of (R_c**2 - rho(phi)**2) / 2 for rays from
    the cylinder centre, where rho(phi) is the distance to the rotor-disc
    boundary and the rotor sits at the same crank angle, so the sweep ends at
    the rotor-cylinder tangency point.
    """

    eccentricity = geometry.eccentricity_m
    rotor_radius = geometry.rotor_radius_m
    cylinder_radius = geometry.cylinder_radius_m
    chord = eccentricity * sin(crank_angle_rad)
    return (
        0.5 * (cylinder_radius**2 - rotor_radius**2) * crank_angle_rad
        - 0.25 * eccentricity**2 * sin(2.0 * crank_angle_rad)
        - 0.5 * chord * sqrt(rotor_radius**2 - chord**2)
        - 0.5 * rotor_radius**2 * asin(chord / rotor_radius)
    )


def _vane_strip_area(
    geometry: RotaryGeometry,
    state: PrescribedState,
    inlet_side: bool,
) -> float:
    """Crescent area occupied by the vane on one side of its centreline.

    Integrates cylinder-arc minus upper-rotor-arc height over half the vane
    width. Valid because the separation checks keep the vane bottom inside
    the rotor disc, so the vane covers this strip completely.
    """

    half_width = 0.5 * geometry.vane_width_m
    rotor_x, rotor_y = state.rotor_center_m
    lower = 0.0 if inlet_side else -half_width
    upper = half_width if inlet_side else 0.0
    cylinder_part = _circle_area_integral(upper, geometry.cylinder_radius_m)
    cylinder_part -= _circle_area_integral(lower, geometry.cylinder_radius_m)
    rotor_part = _circle_area_integral(upper - rotor_x, geometry.rotor_radius_m)
    rotor_part -= _circle_area_integral(lower - rotor_x, geometry.rotor_radius_m)
    return cylinder_part - rotor_part - half_width * rotor_y


def in_seal_over_window(geometry: RotaryGeometry, crank_angle_rad: float) -> bool:
    """Return True when the rotor-cylinder contact hides under the vane."""

    normalized = crank_angle_rad % FULL_TURN_RAD
    half_window = seal_over_half_angle_rad(geometry)
    return normalized < half_window or normalized > FULL_TURN_RAD - half_window


def _require_sealing_geometry(geometry: RotaryGeometry, state: PrescribedState) -> None:
    """Raise ``ChamberSeparationError`` when the geometry can never seal."""

    gap_m = geometry.radial_clearance_m - geometry.eccentricity_m
    if gap_m > SEALING_GAP_TOLERANCE_M:
        raise ChamberSeparationError(
            "chambers stay connected: the rotor-cylinder gap is "
            f"{gap_m * 1.0e3:.6g} mm; the circular-rotor approximation needs "
            "tangency, e = (cylinder ID - rotor OD) / 2"
        )
    if geometry.eccentricity_m >= geometry.rotor_radius_m:
        raise ChamberSeparationError(
            "eccentricity reaches the rotor radius; the cylinder centre must "
            "stay inside the approximated rotor disc"
        )
    rotor_x, rotor_y = state.rotor_center_m
    vane_tip_y = state.vane_tip_m[1]
    half_width = 0.5 * geometry.vane_width_m
    for corner_x in (half_width, -half_width):
        if hypot(corner_x - rotor_x, vane_tip_y - rotor_y) >= geometry.rotor_radius_m:
            raise ChamberSeparationError(
                "chambers stay connected: the vane bottom corner at "
                f"x = {corner_x * 1.0e3:+.3g} mm does not reach inside the "
                "approximated circular rotor"
            )


def _require_separated_chambers(geometry: RotaryGeometry, state: PrescribedState) -> None:
    """Raise ``ChamberSeparationError`` unless exactly two chambers exist."""

    _require_sealing_geometry(geometry, state)
    if in_seal_over_window(geometry, state.crank_angle_rad):
        half_window = seal_over_half_angle_rad(geometry)
        raise ChamberSeparationError(
            "chambers merge into one: the rotor-cylinder contact lies under "
            f"the vane within +/-{degrees(half_window):.2f} deg of crank angle "
            "zero (suction seal-over)"
        )


def _clamped_area(area_m2: float, crescent_area_m2: float) -> float:
    if area_m2 < -RELATIVE_AREA_TOLERANCE * crescent_area_m2:
        raise ValueError(f"internal chamber-area inconsistency: computed {area_m2} m^2")
    return max(area_m2, 0.0)


def chamber_areas(geometry: RotaryGeometry, crank_angle_rad: float) -> ChamberAreas:
    """Split the crescent cross-section at one crank angle.

    The suction chamber runs clockwise from the vane's inlet-side face to the
    rotor-cylinder contact; the discharge chamber continues clockwise back to
    the vane's outlet-side face. Raises ``ChamberSeparationError`` when the
    union of the vane and the approximated circular rotor does not divide the
    crescent into exactly these two regions.
    """

    state = prescribed_state(geometry, crank_angle_rad)
    _require_separated_chambers(geometry, state)

    crescent = pi * (geometry.cylinder_radius_m**2 - geometry.rotor_radius_m**2)
    normalized = crank_angle_rad % FULL_TURN_RAD
    swept = _swept_crescent_area(geometry, normalized)
    inlet_strip = _vane_strip_area(geometry, state, inlet_side=True)
    outlet_strip = _vane_strip_area(geometry, state, inlet_side=False)
    return ChamberAreas(
        crank_angle_rad=crank_angle_rad,
        suction_area_m2=_clamped_area(swept - inlet_strip, crescent),
        discharge_area_m2=_clamped_area(crescent - swept - outlet_strip, crescent),
        vane_area_in_crescent_m2=inlet_strip + outlet_strip,
        crescent_area_m2=crescent,
    )


def chamber_volumes(
    geometry: RotaryGeometry,
    crank_angle_rad: float,
    cylinder_height_m: float | None = None,
) -> ChamberVolumes:
    """Multiply the chamber cross-sections by the axial cylinder height.

    The supplied 21 mm height stored on the geometry is used unless a
    different height is passed explicitly.
    """

    height_m = geometry.cylinder_height_m if cylinder_height_m is None else cylinder_height_m
    if not isfinite(height_m) or height_m <= 0.0:
        raise ValueError("Cylinder height must be a positive, finite length in metres.")
    areas = chamber_areas(geometry, crank_angle_rad)
    return ChamberVolumes(
        crank_angle_rad=crank_angle_rad,
        cylinder_height_m=height_m,
        suction_volume_m3=areas.suction_area_m2 * height_m,
        discharge_volume_m3=areas.discharge_area_m2 * height_m,
    )


def _compressed_pressure_pa(
    geometry: RotaryGeometry,
    crank_angle_rad: float,
    suction_port_pressure_pa: float,
    polytropic_exponent: float,
    sealed_area_m2: float,
) -> float:
    current_area_m2 = chamber_areas(geometry, crank_angle_rad).discharge_area_m2
    if current_area_m2 <= 0.0:
        return inf
    return float(
        suction_port_pressure_pa * (sealed_area_m2 / current_area_m2) ** polytropic_exponent
    )


def _valve_opening_angle_rad(
    geometry: RotaryGeometry,
    suction_port_pressure_pa: float,
    opening_pressure_pa: float,
    polytropic_exponent: float,
    sealed_area_m2: float,
    low_rad: float,
    high_rad: float,
) -> float:
    """Bisect the crank angle where the polytropic pressure reaches the valve."""

    for _ in range(60):
        mid = 0.5 * (low_rad + high_rad)
        mid_pa = _compressed_pressure_pa(
            geometry, mid, suction_port_pressure_pa, polytropic_exponent, sealed_area_m2
        )
        if mid_pa < opening_pressure_pa:
            low_rad = mid
        else:
            high_rad = mid
    return 0.5 * (low_rad + high_rad)


def chamber_pressures(
    geometry: RotaryGeometry,
    crank_angle_rad: float,
    suction_port_pressure_pa: float = SUCTION_PORT_PRESSURE_PA,
    discharge_port_pressure_pa: float = DISCHARGE_PORT_PRESSURE_PA,
    polytropic_exponent: float = DEFAULT_POLYTROPIC_EXPONENT,
    valve_rise_fraction: float = DISCHARGE_VALVE_RISE_FRACTION,
) -> ChamberPressures:
    """Assign the accepted chamber pressure boundary conditions.

    All pressures are absolute. The suction chamber always takes the
    suction-port pressure. The compression (discharge) chamber starts at the
    suction-port pressure when it seals over and follows the polytropic
    relation p V**n = const (the volume ratio equals the cross-section area
    ratio at constant height) until it reaches the valve opening pressure
    (the discharge-port pressure raised by the valve rise fraction). During
    delivery the pressure then falls linearly in crank angle from the
    opening pressure to the discharge-port pressure at the seal-over window
    entry, approximating the decaying valve/flow overpressure. Across the
    entering half of the seal-over window the merged region follows a linear
    mixing ramp from the discharge-port pressure down to the suction-port
    pressure, reaching it exactly at 360 degrees; the leaving half of the
    window stays at the suction-port pressure. The discharge-chamber trace
    is therefore continuous over the whole revolution (PHYSICS.md section
    3.2). These ramps are prescribed boundary conditions, not valve or flow
    models; leakage, heat transfer, and clearance re-expansion are
    neglected, and pressure forces are not yet implemented. Raises
    ``ChamberSeparationError`` when the geometry cannot seal at any angle
    (for example a rotor-cylinder gap).
    """

    for pressure_pa in (suction_port_pressure_pa, discharge_port_pressure_pa):
        if not isfinite(pressure_pa) or pressure_pa <= 0.0:
            raise ValueError(
                "Port pressures must be positive, finite absolute pressures in pascals."
            )
    if discharge_port_pressure_pa <= suction_port_pressure_pa:
        raise ValueError("Discharge-port pressure must exceed the suction-port pressure.")
    if not isfinite(polytropic_exponent) or polytropic_exponent <= 0.0:
        raise ValueError("Polytropic exponent must be a positive, finite number.")
    if not isfinite(valve_rise_fraction) or valve_rise_fraction < 0.0:
        raise ValueError("Valve rise fraction must be a non-negative, finite number.")
    opening_pressure_pa = discharge_port_pressure_pa * (1.0 + valve_rise_fraction)
    state = prescribed_state(geometry, crank_angle_rad)
    _require_sealing_geometry(geometry, state)

    half_window = seal_over_half_angle_rad(geometry)
    window_entry = FULL_TURN_RAD - half_window
    normalized = crank_angle_rad % FULL_TURN_RAD
    if normalized < half_window:
        # leaving half of the seal-over window: mixing is complete
        return ChamberPressures(
            crank_angle_rad=crank_angle_rad,
            suction_pressure_pa=suction_port_pressure_pa,
            discharge_pressure_pa=suction_port_pressure_pa,
            valve_opening_pressure_pa=opening_pressure_pa,
            seal_over_mixing=True,
            discharge_valve_open=False,
        )
    if normalized > window_entry:
        # entering half: linear mixing ramp from the port pressure to suction
        fraction = (normalized - window_entry) / half_window
        mixed_pa = (
            discharge_port_pressure_pa
            + (suction_port_pressure_pa - discharge_port_pressure_pa) * fraction
        )
        return ChamberPressures(
            crank_angle_rad=crank_angle_rad,
            suction_pressure_pa=suction_port_pressure_pa,
            discharge_pressure_pa=mixed_pa,
            valve_opening_pressure_pa=opening_pressure_pa,
            seal_over_mixing=True,
            discharge_valve_open=False,
        )
    sealed_area_m2 = chamber_areas(geometry, half_window).discharge_area_m2
    compressed_pa = _compressed_pressure_pa(
        geometry, normalized, suction_port_pressure_pa, polytropic_exponent, sealed_area_m2
    )
    if compressed_pa < opening_pressure_pa:
        return ChamberPressures(
            crank_angle_rad=crank_angle_rad,
            suction_pressure_pa=suction_port_pressure_pa,
            discharge_pressure_pa=compressed_pa,
            valve_opening_pressure_pa=opening_pressure_pa,
            seal_over_mixing=False,
            discharge_valve_open=False,
        )
    valve_angle = _valve_opening_angle_rad(
        geometry,
        suction_port_pressure_pa,
        opening_pressure_pa,
        polytropic_exponent,
        sealed_area_m2,
        half_window,
        normalized,
    )
    fraction = (normalized - valve_angle) / (window_entry - valve_angle)
    delivery_pa = (
        opening_pressure_pa + (discharge_port_pressure_pa - opening_pressure_pa) * fraction
    )
    return ChamberPressures(
        crank_angle_rad=crank_angle_rad,
        suction_pressure_pa=suction_port_pressure_pa,
        discharge_pressure_pa=delivery_pa,
        valve_opening_pressure_pa=opening_pressure_pa,
        seal_over_mixing=False,
        discharge_valve_open=True,
    )


# --- Port-timed cycle on true-geometry volumes (PHYSICS.md section 3.4) ---
#
# The rule above is the accepted constant-pressure boundary condition of
# section 3.2 and stays the regression baseline. What follows adds the phase
# structure the supplied port angles make possible: a re-expansion phase
# before the suction port opens and a recompression phase after the discharge
# port closes. Both need a clearance volume that the circular-rotor
# approximation cannot provide, so these run on the true-geometry volumes.

CYCLE_TRACE_SAMPLES = 121


@dataclass(frozen=True, slots=True)
class CycleTrace:
    """Sampled chamber volumes over one revolution.

    The volume integration is far too slow to run per query, so a trace is
    built once per geometry and interpolated. Angles are equally spaced and
    ascending over ``[0, 2*pi)``.
    """

    angles_rad: tuple[float, ...]
    suction_volume_m3: tuple[float, ...]
    compression_volume_m3: tuple[float, ...]

    def suction_at(self, crank_angle_rad: float) -> float:
        """Interpolate the suction-chamber volume."""

        return _interpolate(self.angles_rad, self.suction_volume_m3, crank_angle_rad)

    def compression_at(self, crank_angle_rad: float) -> float:
        """Interpolate the compression-chamber volume."""

        return _interpolate(self.angles_rad, self.compression_volume_m3, crank_angle_rad)


@dataclass(frozen=True, slots=True)
class PortTimedPressures:
    """Chamber pressures from the port-timed phase rule.

    ``phase`` names the branch that produced ``compression_pressure_pa`` so
    callers and tests can assert the phase boundaries directly.
    """

    crank_angle_rad: float
    suction_pressure_pa: float
    compression_pressure_pa: float
    phase: str
    valve_opening_pressure_pa: float
    residual_pressure_pa: float
    discharge_valve_open: bool
    seal_over_mixing: bool


def _interpolate(
    nodes_rad: tuple[float, ...],
    values: tuple[float, ...],
    angle_rad: float,
) -> float:
    """Linear interpolation on the periodic sampled trace."""

    normalized = angle_rad % FULL_TURN_RAD
    spacing = FULL_TURN_RAD / len(nodes_rad)
    lower = int(normalized / spacing)
    fraction = (normalized - lower * spacing) / spacing
    upper = (lower + 1) % len(nodes_rad)
    return values[lower] + (values[upper] - values[lower]) * fraction


@lru_cache(maxsize=8)
def build_cycle_trace(
    geometry: RotaryGeometry,
    samples: int = CYCLE_TRACE_SAMPLES,
    grid_step_m: float = DEFAULT_GRID_STEP_M,
    bush: SwingBush | None = None,
    bands: AxialBands | None = None,
) -> CycleTrace:
    """Sample the true-geometry chamber volumes over one revolution.

    Cached because each sample runs an area integration; a full trace costs
    seconds, so callers must not rebuild it per crank angle.
    """

    if samples < 8:
        raise ValueError("A cycle trace needs at least eight samples.")
    angles = tuple(FULL_TURN_RAD * index / samples for index in range(samples))
    suction: list[float] = []
    compression: list[float] = []
    for angle in angles:
        volumes = true_chamber_volumes(
            geometry, angle, bush=bush, bands=bands, grid_step_m=grid_step_m
        )
        suction.append(volumes.suction_volume_m3)
        compression.append(volumes.discharge_volume_m3)
    return CycleTrace(
        angles_rad=angles,
        suction_volume_m3=tuple(suction),
        compression_volume_m3=tuple(compression),
    )


def _polytropic_pa(
    reference_pressure_pa: float,
    reference_volume_m3: float,
    volume_m3: float,
    polytropic_exponent: float,
) -> float:
    """Return ``p V**n = const`` with a guard against a vanishing volume."""

    if volume_m3 <= 0.0:
        return inf
    return float(reference_pressure_pa * (reference_volume_m3 / volume_m3) ** polytropic_exponent)


def port_timed_pressures(
    geometry: RotaryGeometry,
    crank_angle_rad: float,
    trace: CycleTrace | None = None,
    suction_port_pressure_pa: float = SUCTION_PORT_PRESSURE_PA,
    discharge_port_pressure_pa: float = DISCHARGE_PORT_PRESSURE_PA,
    polytropic_exponent: float = DEFAULT_POLYTROPIC_EXPONENT,
    valve_rise_fraction: float = DISCHARGE_VALVE_RISE_FRACTION,
) -> PortTimedPressures:
    """Assign chamber pressures from the supplied port timing.

    Phases follow the swing-compressor rule set, all on the instantaneous
    view over ``[0, 2*pi)`` with the characteristic angles of
    :func:`mochi.common.geometry.characteristic_angles`:

    * ``[0, phi)`` re-expansion: the new suction chamber is sealed from both
      ports and its residual gas expands from the previous cycle's trapped
      pressure, clamped once it reaches the suction port.
    * ``[phi, 2*pi)`` suction at the suction-port pressure. The machine has
      no suction valve, so no suction pressure loss is modelled.
    * ``[beta, theta_vo)`` compression: polytropic from the volume at
      ``beta``, the angle where the chamber loses the suction port.
    * ``[theta_vo, 2*pi - delta)`` delivery at the discharge-port pressure.
      ``theta_vo`` is found from the pressure condition, never hardcoded, so
      it moves when the operating condition moves.
    * ``[2*pi - delta, 2*pi - alpha)`` recompression: the discharge port is
      shut and the trapped gas is compressed further. This is the phase the
      circular-rotor approximation cannot represent, because it drives the
      trapped volume to zero.

    The recompression phase ends at the seal-over window entry, where the
    two chambers merge and no separate compression chamber exists. Its end
    pressure is the residual that opens the next cycle's re-expansion, so
    the loop closes without hardcoding a residual pressure.

    Leakage is neglected, which makes the recompression peak an upper bound.
    """

    for pressure_pa in (suction_port_pressure_pa, discharge_port_pressure_pa):
        if not isfinite(pressure_pa) or pressure_pa <= 0.0:
            raise ValueError(
                "Port pressures must be positive, finite absolute pressures in pascals."
            )
    if discharge_port_pressure_pa <= suction_port_pressure_pa:
        raise ValueError("Discharge-port pressure must exceed the suction-port pressure.")
    if not isfinite(polytropic_exponent) or polytropic_exponent <= 0.0:
        raise ValueError("Polytropic exponent must be a positive, finite number.")
    if not isfinite(valve_rise_fraction) or valve_rise_fraction < 0.0:
        raise ValueError("Valve rise fraction must be a non-negative, finite number.")

    trace = build_cycle_trace(geometry) if trace is None else trace
    angles = characteristic_angles(geometry)
    opening_pressure_pa = discharge_port_pressure_pa * (1.0 + valve_rise_fraction)
    half_window = seal_over_half_angle_rad(geometry)
    window_entry = FULL_TURN_RAD - half_window
    normalized = crank_angle_rad % FULL_TURN_RAD

    # Recompression closes the loop: the trapped gas at the discharge close
    # angle is compressed to the window entry, and that is the residual the
    # next re-expansion starts from.
    trapped_volume_m3 = trace.compression_at(angles.discharge_close_rad)
    residual_pa = _polytropic_pa(
        discharge_port_pressure_pa,
        trapped_volume_m3,
        trace.compression_at(window_entry),
        polytropic_exponent,
    )

    sealed_volume_m3 = trace.compression_at(angles.compression_start_rad)
    valve_angle_rad = _port_timed_valve_angle_rad(
        trace,
        angles.compression_start_rad,
        angles.discharge_close_rad,
        sealed_volume_m3,
        suction_port_pressure_pa,
        opening_pressure_pa,
        polytropic_exponent,
    )

    suction_pa = suction_port_pressure_pa
    if normalized < angles.suction_open_rad:
        expanded_pa = _polytropic_pa(
            residual_pa,
            trace.compression_at(window_entry),
            trace.suction_at(normalized),
            polytropic_exponent,
        )
        suction_pa = max(min(expanded_pa, residual_pa), suction_port_pressure_pa)

    if normalized >= window_entry:
        phase = "recompression"
        compression_pa = _polytropic_pa(
            discharge_port_pressure_pa,
            trapped_volume_m3,
            trace.compression_at(window_entry),
            polytropic_exponent,
        )
        merged = True
        valve_open = False
    elif normalized >= angles.discharge_close_rad:
        phase = "recompression"
        compression_pa = _polytropic_pa(
            discharge_port_pressure_pa,
            trapped_volume_m3,
            trace.compression_at(normalized),
            polytropic_exponent,
        )
        merged = False
        valve_open = False
    elif normalized >= valve_angle_rad:
        phase = "discharge"
        compression_pa = discharge_port_pressure_pa
        merged = False
        valve_open = True
    elif normalized >= angles.compression_start_rad:
        phase = "compression"
        compression_pa = _polytropic_pa(
            suction_port_pressure_pa,
            sealed_volume_m3,
            trace.compression_at(normalized),
            polytropic_exponent,
        )
        merged = False
        valve_open = False
    else:
        # Before beta the chamber still sees the suction port.
        phase = "suction-connected"
        compression_pa = suction_port_pressure_pa
        merged = normalized < half_window
        valve_open = False

    return PortTimedPressures(
        crank_angle_rad=crank_angle_rad,
        suction_pressure_pa=suction_pa,
        compression_pressure_pa=compression_pa,
        phase=phase,
        valve_opening_pressure_pa=opening_pressure_pa,
        residual_pressure_pa=residual_pa,
        discharge_valve_open=valve_open,
        seal_over_mixing=merged,
    )


def _port_timed_valve_angle_rad(
    trace: CycleTrace,
    low_rad: float,
    high_rad: float,
    sealed_volume_m3: float,
    suction_port_pressure_pa: float,
    opening_pressure_pa: float,
    polytropic_exponent: float,
) -> float:
    """Bisect the angle where compression reaches the valve opening pressure.

    Kept a pressure condition rather than a constant so it tracks the
    operating condition.
    """

    for _ in range(60):
        mid = 0.5 * (low_rad + high_rad)
        mid_pa = _polytropic_pa(
            suction_port_pressure_pa,
            sealed_volume_m3,
            trace.compression_at(mid),
            polytropic_exponent,
        )
        if mid_pa < opening_pressure_pa:
            low_rad = mid
        else:
            high_rad = mid
    return 0.5 * (low_rad + high_rad)


# ================================================================================================
# indicated_work -- Indicated work and power from the port-timed pressure cycle.
# ================================================================================================
# The indicated work of a chamber is the area of its closed pressure-volume loop
# over one revolution, ``W = -oint p dV``; the indicated power is that work times
# the shaft frequency, ``P = W f``. Both use the accepted models directly: the
# pressure comes from the port-timed true-geometry rule of PHYSICS.md section 3.4
# (:func:`mochi.common.chamber.port_timed_pressures`) and the volume from the cached
# true-geometry volume trace (:class:`mochi.common.chamber.CycleTrace`).
#
# Sign convention: work done *on* the gas by the mechanism is positive, so the
# loop integral carries a leading minus sign and a compressor returns a positive
# indicated work and power. See PHYSICS.md section 3.5.
#
# This is a derived performance quantity built on the prescribed pressure and
# volume boundary conditions; it is not a transient thermodynamic solution and it
# neglects leakage, heat transfer, and mechanical losses (the last are estimated
# separately by :mod:`mochi.common.films`).


@dataclass(frozen=True, slots=True)
class IndicatedWork:
    """Indicated work per revolution and power for both chambers (SI units)."""

    compression_work_j: float
    suction_work_j: float
    net_work_j: float
    power_w: float
    frequency_hz: float
    samples: int


def indicated_work_j(
    geometry: RotaryGeometry,
    *,
    samples: int = 720,
    trace: CycleTrace | None = None,
) -> IndicatedWork:
    """Return the indicated work and power over one revolution.

    The pressure-volume loop is integrated with the trapezoidal rule on
    ``samples`` equally spaced crank angles. ``W = -oint p dV`` is evaluated for
    the compression (discharge) chamber and the suction chamber; ``net_work_j``
    is their sum and ``power_w`` multiplies it by ``geometry.frequency_hz``.
    Positive means net work input to the gas (compressors return positive).

    Integration stops at the seal-over entry angle (``2*pi`` minus the seal-over
    half-angle) rather than the full turn: inside the seal-over window the two
    chambers merge and the true-geometry split becomes degenerate, so the
    volume trace balloons there. The compression branch (max to clearance
    volume) and the suction branch (clearance to max volume) over ``[0,
    seal-over entry]`` already form the closed indicator loop; the excluded
    clearance-gas re-expansion across the merge window carries negligible work.
    """

    geometry.validate()
    if samples < 8:
        raise ValueError("Indicated work needs at least eight crank-angle samples.")

    trace = build_cycle_trace(geometry) if trace is None else trace

    seal_over_entry = FULL_TURN_RAD - seal_over_half_angle_rad(geometry)
    angles = tuple(seal_over_entry * index / samples for index in range(samples + 1))
    pressures = tuple(port_timed_pressures(geometry, angle, trace=trace) for angle in angles)
    compression_p = tuple(p.compression_pressure_pa for p in pressures)
    suction_p = tuple(p.suction_pressure_pa for p in pressures)
    compression_v = tuple(trace.compression_at(angle) for angle in angles)
    suction_v = tuple(trace.suction_at(angle) for angle in angles)

    compression_work = 0.0
    suction_work = 0.0
    for index in range(samples):
        compression_work -= (
            0.5
            * (compression_p[index] + compression_p[index + 1])
            * (compression_v[index + 1] - compression_v[index])
        )
        suction_work -= (
            0.5
            * (suction_p[index] + suction_p[index + 1])
            * (suction_v[index + 1] - suction_v[index])
        )

    net_work = compression_work + suction_work
    return IndicatedWork(
        compression_work_j=compression_work,
        suction_work_j=suction_work,
        net_work_j=net_work,
        power_w=net_work * geometry.frequency_hz,
        frequency_hz=geometry.frequency_hz,
        samples=samples,
    )


# ================================================================================================
# gas_force -- Gas pressure force on the rotor and the net gas torque about the crank axis.
# ================================================================================================
# The chamber gas (Section 3.2/3.4) presses on the rotor outside diameter. This
# module turns that pressure boundary condition into the ``F_gas`` contribution of
# PHYSICS.md Section 4.4: the net gas force on the rotor, the reaction on the fixed
# vane, and the net gas torque about the cylinder/crank axis ``O`` -- the indicated
# torque. See PHYSICS.md Section 4.5 for the derivation and validity.
#
# Two facts from the circular-rotor approximation make the result a closed form:
#
# * The rotor OD is a circle about the rotor centre ``O_r = e (sin theta,
#   cos theta)``. A chamber at uniform pressure ``p`` acts radially on its arc, so
#   the net force on an arc is fixed by its endpoints, and the whole-rotor
#   resultant passes through ``O_r``.
# * Because the resultant passes through ``O_r``, the torque about ``O`` is simply
#   ``T_gas = O_r x F_rotor`` (z-component).
#
# The vane is part of the ground body (its tip is fixed, Section 4.2), so gas load
# on the vane reacts to the cylinder and carries no shaft torque; the vane force is
# reported only to close the force balance.
#
# Sign discipline (Section 4.2): moments are written about ``+z`` (counter-
# clockwise positive). With ``T_gas = O_r x F_rotor`` the crank-angle integral
# returns the indicated work, ``oint T_gas d(theta) = -oint p dV = W`` (Section
# 3.5), on the circular-rotor volume basis (``chamber_areas``). This is the
# independent cross-check binding the force model to the P-V work.


@dataclass(frozen=True, slots=True)
class GasLoad:
    """Gas pressure loads at one crank angle (global frame, SI units)."""

    crank_angle_rad: float
    rotor_force_n: tuple[float, float]
    rotor_torque_nm: float
    vane_force_n: tuple[float, float]
    suction_pressure_pa: float
    compression_pressure_pa: float


@dataclass(frozen=True, slots=True)
class GasTorqueWork:
    """Gas-torque cross-check against the indicated work (SI units)."""

    torque_work_j: float
    reference_pv_work_j: float
    power_w: float
    frequency_hz: float
    samples: int


def _foot_normal_angles(geometry: RotaryGeometry, crank_angle_rad: float) -> tuple[float, float]:
    """Rotor-OD normal angles of the two vane feet, measured from ``+y`` clockwise.

    The rotor-OD point with outward normal ``(sin phi, cos phi)`` sits at
    ``x = e sin(theta) + R_r sin(phi)``. Setting ``x = +/- w/2`` gives the inlet
    and outlet feet where the vane flanks meet the rotor; the near-top
    (principal) root is the physical contact.
    """

    rotor_x = frames.crank_pin_position(geometry.eccentricity_m, crank_angle_rad)[0]
    half_width = 0.5 * geometry.vane_width_m
    rotor_radius = geometry.rotor_radius_m
    inlet_foot = asin((half_width - rotor_x) / rotor_radius)
    outlet_foot = asin((-half_width - rotor_x) / rotor_radius)
    return inlet_foot, outlet_foot


def _arc_force(
    geometry: RotaryGeometry,
    pressure_pa: float,
    phi_start: float,
    phi_end: float,
) -> tuple[float, float]:
    """Closed-form net gas force on a uniform-pressure rotor-OD arc.

    Integrates ``dF = -p n R_r H d(phi)`` with the outward normal
    ``n = (sin phi, cos phi)`` from ``phi_start`` to ``phi_end``. The result
    depends only on the endpoints:
    ``F = -p R_r H (cos phi_s - cos phi_e, sin phi_e - sin phi_s)``.
    """

    scale = pressure_pa * geometry.rotor_radius_m * geometry.cylinder_height_m
    force_x = -scale * (cos(phi_start) - cos(phi_end))
    force_y = -scale * (sin(phi_end) - sin(phi_start))
    return force_x, force_y


def gas_load(
    geometry: RotaryGeometry,
    crank_angle_rad: float,
    *,
    trace: CycleTrace | None = None,
) -> GasLoad:
    """Return the gas pressure force on the rotor and the net gas torque about ``O``.

    The suction chamber wets the rotor OD from the inlet vane foot clockwise to
    the rotor-cylinder contact (bore angle ``theta``); the compression chamber
    wets it from the contact clockwise to the outlet vane foot. The vane
    footprint over the top is excluded. Pressures are the port-timed rule of
    Section 3.4. The torque is ``O_r x F_rotor`` about ``+z`` (Section 4.2).

    Raises ``ValueError`` inside the seal-over window, where the two chambers
    merge and the contact hides under the vane, so no separated arcs exist.
    """

    geometry.validate()
    if not isfinite(crank_angle_rad):
        raise ValueError("Crank angle must be finite.")
    if in_seal_over_window(geometry, crank_angle_rad):
        raise ValueError(
            "Gas load is undefined in the seal-over window: the rotor-cylinder "
            "contact hides under the vane and the chambers merge."
        )

    trace = build_cycle_trace(geometry) if trace is None else trace
    pressures = port_timed_pressures(geometry, crank_angle_rad, trace=trace)
    suction_pa = pressures.suction_pressure_pa
    compression_pa = pressures.compression_pressure_pa

    normalized = crank_angle_rad % FULL_TURN_RAD
    inlet_foot, outlet_foot = _foot_normal_angles(geometry, normalized)
    contact = normalized  # the OD normal points along the contact at bore angle theta

    # Suction arc: inlet foot -> contact. Compression arc: contact -> outlet
    # foot, taken the long way round (through the bottom), so its end angle is
    # lifted by a full turn to keep phi increasing.
    suction_force = _arc_force(geometry, suction_pa, inlet_foot, contact)
    compression_force = _arc_force(geometry, compression_pa, contact, outlet_foot + FULL_TURN_RAD)
    rotor_force = (
        suction_force[0] + compression_force[0],
        suction_force[1] + compression_force[1],
    )

    rotor_x, rotor_y = frames.crank_pin_position(geometry.eccentricity_m, normalized)
    rotor_torque = rotor_x * rotor_force[1] - rotor_y * rotor_force[0]

    vane_force = _vane_force(
        geometry, normalized, suction_pa, compression_pa, inlet_foot, outlet_foot
    )

    return GasLoad(
        crank_angle_rad=crank_angle_rad,
        rotor_force_n=rotor_force,
        rotor_torque_nm=rotor_torque,
        vane_force_n=vane_force,
        suction_pressure_pa=suction_pa,
        compression_pressure_pa=compression_pa,
    )


def _vane_force(
    geometry: RotaryGeometry,
    crank_angle_rad: float,
    suction_pa: float,
    compression_pa: float,
    inlet_foot: float,
    outlet_foot: float,
) -> tuple[float, float]:
    """Net gas force on the two exposed vane flanks (first-cut, balance only).

    Each vertical flank at ``x = +/- w/2`` is wetted from the rotor foot up to
    the bore. The suction chamber pushes the inlet flank toward ``-x`` and the
    compression chamber pushes the outlet flank toward ``+x``; only the
    horizontal component survives. The vane tip and root fillets are neglected.
    """

    half_width = 0.5 * geometry.vane_width_m
    rotor_y = frames.crank_pin_position(geometry.eccentricity_m, crank_angle_rad)[1]
    rotor_radius = geometry.rotor_radius_m
    height = geometry.cylinder_height_m
    bore_y = sqrt(geometry.cylinder_radius_m**2 - half_width**2)
    inlet_flank = bore_y - (rotor_y + rotor_radius * cos(inlet_foot))
    outlet_flank = bore_y - (rotor_y + rotor_radius * cos(outlet_foot))
    force_x = (compression_pa * outlet_flank - suction_pa * inlet_flank) * height
    return (force_x, 0.0)


def gas_torque_work_j(
    geometry: RotaryGeometry,
    *,
    samples: int = 720,
    trace: CycleTrace | None = None,
) -> GasTorqueWork:
    """Cross-check the gas torque against the indicated work over one revolution.

    ``torque_work_j`` integrates the gas torque, ``oint T_gas d(theta)``, and
    ``reference_pv_work_j`` integrates ``-oint p dV`` on the same circular-rotor
    volumes (``chamber_areas`` times the height) with the same port-timed
    pressures. The identity ``oint T_gas d(theta) = -oint p dV = W`` (PHYSICS.md
    Section 4.5) makes the two equal; ``power_w`` multiplies the torque work by
    the shaft frequency for comparison with the Section 3.5 headline.

    Both integrals run over the separated range ``[alpha, 2*pi - alpha]`` (the
    seal-over half-angle ``alpha`` on each end), where two distinct chambers
    exist. The excluded merge window carries negligible work, exactly as in
    :func:`mochi.common.chamber.indicated_work_j`.
    """

    geometry.validate()
    if samples < 8:
        raise ValueError("The gas-torque cross-check needs at least eight samples.")

    trace = build_cycle_trace(geometry) if trace is None else trace
    half_angle = seal_over_half_angle_rad(geometry)
    start = half_angle
    span = FULL_TURN_RAD - 2.0 * half_angle
    angles = tuple(start + span * index / samples for index in range(samples + 1))

    torques = tuple(gas_load(geometry, angle, trace=trace).rotor_torque_nm for angle in angles)
    height = geometry.cylinder_height_m
    suction_v = tuple(chamber_areas(geometry, angle).suction_area_m2 * height for angle in angles)
    compression_v = tuple(
        chamber_areas(geometry, angle).discharge_area_m2 * height for angle in angles
    )
    pressures = tuple(port_timed_pressures(geometry, angle, trace=trace) for angle in angles)
    suction_p = tuple(p.suction_pressure_pa for p in pressures)
    compression_p = tuple(p.compression_pressure_pa for p in pressures)

    torque_work = 0.0
    reference_work = 0.0
    for index in range(samples):
        torque_work += (
            0.5 * (torques[index] + torques[index + 1]) * (angles[index + 1] - angles[index])
        )
        reference_work -= (
            0.5
            * (suction_p[index] + suction_p[index + 1])
            * (suction_v[index + 1] - suction_v[index])
        )
        reference_work -= (
            0.5
            * (compression_p[index] + compression_p[index + 1])
            * (compression_v[index + 1] - compression_v[index])
        )

    return GasTorqueWork(
        torque_work_j=torque_work,
        reference_pv_work_j=reference_work,
        power_w=torque_work * geometry.frequency_hz,
        frequency_hz=geometry.frequency_hz,
        samples=samples,
    )


# ================================================================================================
# true_gas_force -- True-geometry gas force and shaft torque (chamber-side opening-aware, consistent
# with the volume).
# ================================================================================================
# Section 4.5's :mod:`mochi.common.chamber` integrates the gas pressure over the rotor
# *outside-diameter disc* -- a circular arc whose closed form makes the resultant
# pass exactly through the rotor centre ``O_r`` and the torque ``T_gas = O_r x F``.
# That circular-rotor basis is ~3% below the true indicated work (715 W vs 738 W)
# because it discards the rotor **chamber-side opening** (the crank side that admits the vane and
# holds the swing bushes; :mod:`mochi.common.geometry`), the very cavity the volume
# model of :mod:`mochi.common.geometry` keeps.
#
# This module integrates the gas load over the **real rotor contour** instead, so
# the force and the torque use the same shape the pressure and volume already use:
#
# * **Force** -- the pressure integral over the true material boundary (OD arc plus
#   the chamber-side opening walls), skipping spans covered by the vane; the groove arc is split
# into wetted lands, crank-side-channel side and chamber sides (groove_arc_regions, 2026-11-26).
#   A grid-converged raster cross-check confirms it to <1%; the chamber-side cavity lowers
#   the net rotor load ~20% below the circular closed form near peak.
#
# * **Torque** -- on the true geometry the resultant no longer passes through
#   ``O_r`` and the rotor both orbits and swings, so ``O_r x F`` is *not* the shaft
#   torque, and the true indicated work includes work done on the moving bush too.
#   The work-conjugate (shaft) gas torque is therefore taken from virtual work,
#   ``T_gas(theta) = -(p_c dV_c/dtheta + p_s dV_s/dtheta)`` on the true-geometry
#   volume trace, whose crank-angle integral equals the true indicated work
#   (738 W) exactly -- the cross-check that binds this rung to Section 3.5.
#
# The circular closed form of Section 4.5 is kept as the fast analytic check; this
# module is the refined headline for the gas force, the crank-pin reaction
# ``R_j = -F_gas`` (Section 4.6), and the indicated gas torque (Section 4.5).

# Central-difference half-step for dV/dtheta; small against the trace spacing.
VOLUME_DERIVATIVE_STEP_RAD = 1.0e-4


@dataclass(frozen=True, slots=True)
class TrueGasLoad:
    """Chamber-side opening-aware gas load at one crank angle (global frame, SI units)."""

    crank_angle_rad: float
    rotor_force_n: tuple[float, float]
    rotor_force_mag_n: float
    rotor_torque_nm: float
    rotor_moment_about_center_nm: float
    suction_pressure_pa: float
    compression_pressure_pa: float


@dataclass(frozen=True, slots=True)
class TrueGasTorqueWork:
    """True-geometry gas-torque work cross-check (SI units)."""

    torque_work_j: float
    power_w: float
    indicated_work_j: float
    indicated_power_w: float
    circular_power_w: float
    frequency_hz: float
    samples: int


#: Land treatments of the rotor-groove gas load (``land_mode``). Not a user switch: the model
#: decides it. ``"film"`` -- the 9-DOF film model solves the curved film on the wetted land, so
#: the film reaction already carries that pressure to the rotor and the gas integral must not.
#: ``"linear"`` -- the film-less contact models (and the stand-alone rotor models) carry the
#: land as a linear crank side -> chamber profile, the same one the pieces carry.
LAND_MODES = ("film", "linear")

#: A rotor-contour point lies on the groove circle when its distance from O_h is the groove
#: radius to within this. The groove polyline is built ON the circle (round-off ~1e-18 m); the
#: lip-blend points next to it are microns off, so the test isolates the groove arc exactly.
_GROOVE_POINT_TOL_M = 1.0e-9


@dataclass(frozen=True, slots=True)
class GrooveArcRegions:
    """The rotor groove arc split by what faces it (world angles about O_h, one ascending branch).

    The groove arc is the rotor material circle of radius ``R_g`` the bush pieces sit in, 266 deg
    of it (the chamber-side opening takes the rest). It splits into five consecutive spans,
    ascending:

    ``mouth_out``  chamber end of the arc to the OUT piece's wetted land  -> compression chamber
    ``wet_out``    OUT wetted land (rotor land AND piece face)          -> film / linear
    ``channel``    between the two lands' channel ends (groove bottom)  -> crank-side pressure
    ``wet_in``     IN wetted land                                       -> film / linear
    ``mouth_in``   IN wetted land to the other chamber end                -> suction chamber

    The wetted lands are taken at the prescribed pose (``phi_ref``, pieces at their reference
    with ``phi_k = 0``); the live 9-DOF land moves with ``dphi_r`` and ``phi_k`` by well under a
    degree, which this ignores (the gas grid is prescribed before the run).
    """

    arc: tuple[float, float]
    mouth_out: tuple[float, float]
    wet_out: tuple[float, float]
    channel: tuple[float, float]
    wet_in: tuple[float, float]
    mouth_in: tuple[float, float]


def groove_arc_regions(
    geometry: RotaryGeometry,
    crank_angle_rad: float,
    bush: SwingBush,
    mouth: MouthGeometry | None = None,
) -> GrooveArcRegions:
    """Split the rotor groove arc into wetted lands, channel side and chamber sides."""

    from mochi.common.rigid_body import rotor_land_interval  # rigid_body imports this module

    state = prescribed_state(geometry, crank_angle_rad)
    phi = state.rotor_orientation_rad
    gx, gy = state.cutout_center_m
    loop = np.asarray(rotor_contour(geometry, crank_angle_rad, mouth=mouth).material, dtype=float)
    on_circle = np.abs(np.hypot(loop[:, 0] - gx, loop[:, 1] - gy) - geometry.cutout_radius_m)
    idx = np.flatnonzero(on_circle < _GROOVE_POINT_TOL_M)
    if idx.size < 2:
        raise ValueError("No groove arc found on the rotor contour.")

    def branch(angle: float) -> float:  # one ascending branch [phi, phi + 2 pi)
        return phi + (angle - phi) % FULL_TURN_RAD

    angles = np.array([branch(atan2(loop[i, 1] - gy, loop[i, 0] - gx)) for i in idx])
    arc = (float(angles.min()), float(angles.max()))

    half_arc = bush.half_arc_rad()
    wet = {}
    for side, centre in ((1.0, 0.0), (-1.0, pi)):
        land_a, land_b = rotor_land_interval(phi, side)
        a = max(land_a, centre - half_arc)
        b = min(land_b, centre + half_arc)
        if b <= a:
            raise ValueError("The rotor land does not overlap the piece face at the reference pose.")
        shift = branch(a) - a
        wet[side] = (a + shift, b + shift)
    out_a, out_b = wet[-1.0]
    in_a, in_b = wet[1.0]
    if not (arc[0] <= out_a < out_b <= in_a < in_b <= arc[1]):
        raise ValueError(
            "Groove arc regions are out of order; check the land and chamber-side angles."
        )
    return GrooveArcRegions(
        arc=arc,
        mouth_out=(arc[0], out_a),
        wet_out=(out_a, out_b),
        channel=(out_b, in_a),
        wet_in=(in_a, in_b),
        mouth_in=(in_b, arc[1]),
    )


def arc_pressure_integral(
    p_start: float, p_end: float, beta_a: float, beta_b: float
) -> tuple[float, float]:
    """``(int p cos(beta) dbeta, int p sin(beta) dbeta)``, ``p`` linear from ``beta_a`` to ``beta_b``.

    Exact. Uniform pressure is ``p_start == p_end``. A zero-length span returns zeros.
    """

    span = beta_b - beta_a
    if span <= 0.0:
        return 0.0, 0.0
    k = (p_end - p_start) / span
    ic = p_start * (sin(beta_b) - sin(beta_a)) + k * (span * sin(beta_b) + cos(beta_b) - cos(beta_a))
    is_ = p_start * (cos(beta_a) - cos(beta_b)) + k * (
        -span * cos(beta_b) + sin(beta_b) - sin(beta_a)
    )
    return ic, is_


def groove_arc_gas_load(
    regions: GrooveArcRegions,
    groove_centre_m: tuple[float, float],
    rotor_centre_m: tuple[float, float],
    groove_radius_m: float,
    height_m: float,
    suction_pa: float,
    compression_pa: float,
    recess_pressure_pa: float,
    land_mode: str,
    film_radius_m: float,
    film_height_m: float,
) -> tuple[float, float, float]:
    """Gas force and moment (about ``O_b``) on the rotor from its groove arc.

    The groove wall's outward (material) normal points at ``O_h``, so pressure pushes the rotor
    away from it: ``dF = p (cos, sin)(beta) R_g H dbeta``, radial through ``O_h``, hence
    ``M_B = (O_h - O_b) x F``.

    Off the lands each span takes the pressure of the opening it faces -- the same mapping the
    pieces' own face strips and fillets use (``gas_start_c`` / ``gas_end_c`` in
    :func:`mochi.film9.dynamics.integrate_rotor_bush_orbit`), so both walls of every gap see one gas.
    On the lands the profile is linear between those two gases (IN: crank side -> suction, OUT:
    compression -> crank side, in ascending angle). ``"linear"`` applies it in full. ``"film"``
    applies only the part the film reaction cannot carry: the reaction is the piece's film force
    on radius ``R_p`` and height ``H_f``, the wall is ``R_g`` and ``H``, and the difference
    ``R_g H - R_p H_f`` (0.5 %) has to take the gas too or a uniform pressure would not close.
    """

    if land_mode not in LAND_MODES:
        raise ValueError(f"land_mode must be one of {LAND_MODES}, not {land_mode!r}")
    scale = groove_radius_m * height_m
    land_scale = scale if land_mode == "linear" else scale - film_radius_m * film_height_m
    spans = (
        (regions.mouth_out, compression_pa, compression_pa, scale),
        (regions.wet_out, compression_pa, recess_pressure_pa, land_scale),
        (regions.channel, recess_pressure_pa, recess_pressure_pa, scale),
        (regions.wet_in, recess_pressure_pa, suction_pa, land_scale),
        (regions.mouth_in, suction_pa, suction_pa, scale),
    )
    fx = fy = 0.0
    for (a, b), p_a, p_b, w in spans:
        ic, is_ = arc_pressure_integral(p_a, p_b, a, b)
        fx += w * ic
        fy += w * is_
    lever_x = groove_centre_m[0] - rotor_centre_m[0]
    lever_y = groove_centre_m[1] - rotor_centre_m[1]
    return fx, fy, lever_x * fy - lever_y * fx


def _wetted_rotor_force(
    geometry: RotaryGeometry,
    crank_angle_rad: float,
    suction_pa: float,
    compression_pa: float,
    mouth: MouthGeometry | None,
    bush: SwingBush,
    recess_pressure_pa: float,
    land_mode: str,
) -> tuple[float, float, float]:
    """Net gas force and moment on the true rotor boundary at one crank angle.

    Integrates ``dF = -p n ds H`` over the closed rotor material contour, with the outward
    normal from the traversal orientation. The **groove arc** is taken out of the polyline and
    integrated exactly by :func:`groove_arc_gas_load` on the spans of
    :func:`groove_arc_regions` (wetted lands, crank-side channel side, chamber sides). The rest of
    the
    contour (OD arc, chamber-side lips) takes the suction or compression pressure by the bore angle
    of each segment's midpoint relative to the rotor-cylinder contact, and is skipped under the vane
    column. Returns ``(F_x, F_y, M_z)`` with ``M_z`` about the rotor centre ``O_b``.

    Until 2026-11-26 the groove arc took the bore-angle rule too, with a "covered by a bush
    piece" skip (:meth:`SwingBush.occupies`) that never fired: the groove circle lies outside the
    piece outline by the curved clearance. That double-counted the wetted land in the 9-DOF model
    (film reaction + chamber gas) and put chamber gas on the crank-side groove bottom in both.
    """

    from mochi.common.films import AXIAL_CLEARANCE_M  # films imports this module

    require_recess_pressure(recess_pressure_pa)
    state = prescribed_state(geometry, crank_angle_rad)
    groove = state.cutout_center_m
    vane_tip_y = state.vane_tip_m[1]
    half_width = 0.5 * geometry.vane_width_m
    height = geometry.cylinder_height_m
    contact_deg = degrees(crank_angle_rad) % 360.0

    loop = np.asarray(rotor_contour(geometry, crank_angle_rad, mouth=mouth).material, dtype=float)
    start = loop
    end = np.roll(loop, -1, axis=0)
    tangent = end - start
    length = np.hypot(tangent[:, 0], tangent[:, 1])
    good = length > 0.0

    signed_area2 = float(np.sum(start[:, 0] * end[:, 1] - end[:, 0] * start[:, 1]))
    if signed_area2 > 0.0:  # CCW: outward normal is the tangent turned -90 deg
        normal = np.stack([tangent[:, 1], -tangent[:, 0]], axis=1)
    else:
        normal = np.stack([-tangent[:, 1], tangent[:, 0]], axis=1)
    normal = np.divide(normal, np.where(good, length, 1.0)[:, None])

    # Groove-arc segments: both ends on the groove circle (see _GROOVE_POINT_TOL_M).
    radius_g = geometry.cutout_radius_m
    on_circle = (
        np.abs(np.hypot(loop[:, 0] - groove[0], loop[:, 1] - groove[1]) - radius_g)
        < _GROOVE_POINT_TOL_M
    )
    groove_segment = on_circle & np.roll(on_circle, -1)

    mid = 0.5 * (start + end)
    covered = groove_segment | ((np.abs(mid[:, 0]) <= half_width) & (mid[:, 1] >= vane_tip_y))
    bore_deg = np.degrees(np.arctan2(mid[:, 0], mid[:, 1])) % 360.0
    pressure = np.where(bore_deg < contact_deg, suction_pa, compression_pa)
    pressure = np.where(covered | ~good, 0.0, pressure)

    scale = -pressure * length * height
    d_force_x = scale * normal[:, 0]
    d_force_y = scale * normal[:, 1]
    force_x = float(np.sum(d_force_x))
    force_y = float(np.sum(d_force_y))
    # Moment about the rotor centre O_b: sum (r - O_b) x dF over the contour.
    rotor_x, rotor_y = state.rotor_center_m
    arm_x = mid[:, 0] - rotor_x
    arm_y = mid[:, 1] - rotor_y
    moment_z = float(np.sum(arm_x * d_force_y - arm_y * d_force_x))

    regions = groove_arc_regions(geometry, crank_angle_rad, bush, mouth)
    gfx, gfy, gm = groove_arc_gas_load(
        regions,
        groove,
        state.rotor_center_m,
        radius_g,
        height,
        suction_pa,
        compression_pa,
        recess_pressure_pa,
        land_mode,
        bush.piece_outer_radius_m,
        geometry.cylinder_height_m - 2.0 * AXIAL_CLEARANCE_M,
    )
    return force_x + gfx, force_y + gfy, moment_z + gm


def _virtual_torque_nm(
    geometry: RotaryGeometry,
    crank_angle_rad: float,
    trace: CycleTrace,
    suction_pa: float,
    compression_pa: float,
    step_rad: float = VOLUME_DERIVATIVE_STEP_RAD,
) -> float:
    """Work-conjugate shaft gas torque ``-(p_c dV_c/dtheta + p_s dV_s/dtheta)``."""

    d_compression = (
        trace.compression_at(crank_angle_rad + step_rad)
        - trace.compression_at(crank_angle_rad - step_rad)
    ) / (2.0 * step_rad)
    d_suction = (
        trace.suction_at(crank_angle_rad + step_rad) - trace.suction_at(crank_angle_rad - step_rad)
    ) / (2.0 * step_rad)
    return -(compression_pa * d_compression + suction_pa * d_suction)


def true_gas_load(
    geometry: RotaryGeometry,
    crank_angle_rad: float,
    *,
    trace: CycleTrace | None = None,
    mouth: MouthGeometry | None = None,
    bush: SwingBush | None = None,
    recess_pressure_pa: float,
    land_mode: str,
    suction_port_pressure_pa: float = SUCTION_PORT_PRESSURE_PA,
    discharge_port_pressure_pa: float = DISCHARGE_PORT_PRESSURE_PA,
    polytropic_exponent: float = DEFAULT_POLYTROPIC_EXPONENT,
) -> TrueGasLoad:
    """Return the chamber-side opening-aware gas force and shaft gas torque at one crank angle.

    The force is the pressure integral over the true rotor contour (chamber-side opening-aware);
    the torque is the virtual-work shaft torque on the true-geometry volume trace.
    Raises ``ValueError`` inside the seal-over window (no separated contact) and
    for a non-finite crank angle.

    The port pressures and the polytropic exponent default to the module constants; a
    case at another operating condition passes its own (absolute pressures).

    ``recess_pressure_pa`` (the groove channel side) and ``land_mode`` (``"film"`` for the
    9-DOF film model, ``"linear"`` for the film-less models) have no default: the caller's
    model fixes them (:func:`groove_arc_gas_load`).
    """

    geometry.validate()
    if not isfinite(crank_angle_rad):
        raise ValueError("Crank angle must be finite.")
    if in_seal_over_window(geometry, crank_angle_rad):
        raise ValueError(
            "True gas load is undefined in the seal-over window: the rotor-cylinder "
            "contact hides under the vane and the chambers merge."
        )

    trace = build_cycle_trace(geometry) if trace is None else trace
    bush = SwingBush() if bush is None else bush
    pressures = port_timed_pressures(
        geometry,
        crank_angle_rad,
        trace=trace,
        suction_port_pressure_pa=suction_port_pressure_pa,
        discharge_port_pressure_pa=discharge_port_pressure_pa,
        polytropic_exponent=polytropic_exponent,
    )
    suction_pa = pressures.suction_pressure_pa
    compression_pa = pressures.compression_pressure_pa

    fx, fy, moment = _wetted_rotor_force(
        geometry, crank_angle_rad, suction_pa, compression_pa, mouth, bush,
        recess_pressure_pa, land_mode,
    )
    torque = _virtual_torque_nm(geometry, crank_angle_rad, trace, suction_pa, compression_pa)

    return TrueGasLoad(
        crank_angle_rad=crank_angle_rad,
        rotor_force_n=(fx, fy),
        rotor_force_mag_n=hypot(fx, fy),
        rotor_torque_nm=torque,
        rotor_moment_about_center_nm=moment,
        suction_pressure_pa=suction_pa,
        compression_pressure_pa=compression_pa,
    )


def true_gas_torque_work_j(
    geometry: RotaryGeometry,
    *,
    samples: int = 720,
    trace: CycleTrace | None = None,
) -> TrueGasTorqueWork:
    """Cross-check the true shaft gas torque against the indicated work.

    Integrates the virtual-work torque over the same range as
    :func:`mochi.common.chamber.indicated_work_j` (``[0, 2*pi - alpha]``, the
    seal-over entry), so ``torque_work_j`` equals the true indicated work exactly
    and ``power_w`` reproduces the 738 W headline -- above the circular-rotor
    715 W of Section 4.5.
    """

    geometry.validate()
    if samples < 8:
        raise ValueError("The true gas-torque cross-check needs at least eight samples.")

    trace = build_cycle_trace(geometry) if trace is None else trace
    seal_over_entry = FULL_TURN_RAD - seal_over_half_angle_rad(geometry)
    angles = tuple(seal_over_entry * index / samples for index in range(samples + 1))
    pressures = tuple(port_timed_pressures(geometry, angle, trace=trace) for angle in angles)
    compression_p = tuple(p.compression_pressure_pa for p in pressures)
    suction_p = tuple(p.suction_pressure_pa for p in pressures)
    compression_v = tuple(trace.compression_at(angle) for angle in angles)
    suction_v = tuple(trace.suction_at(angle) for angle in angles)

    # oint T dtheta = -oint (p_c dV_c + p_s dV_s): evaluated as -sum p dV so it
    # telescopes cleanly across the 0/2*pi seam (differentiating the trace there
    # would pick up the seal-over volume jump). This is exactly the identity that
    # binds the true shaft torque to the indicated work of Section 3.5.
    torque_work = 0.0
    for index in range(samples):
        torque_work -= (
            0.5
            * (compression_p[index] + compression_p[index + 1])
            * (compression_v[index + 1] - compression_v[index])
        )
        torque_work -= (
            0.5
            * (suction_p[index] + suction_p[index + 1])
            * (suction_v[index + 1] - suction_v[index])
        )

    frequency = geometry.frequency_hz
    indicated = indicated_work_j(geometry, trace=trace, samples=samples)
    # The circular-rotor closed-form basis (Section 4.5), for the loss-ladder note.

    circular = gas_torque_work_j(geometry, trace=trace)
    return TrueGasTorqueWork(
        torque_work_j=torque_work,
        power_w=torque_work * frequency,
        indicated_work_j=indicated.net_work_j,
        indicated_power_w=indicated.power_w,
        circular_power_w=circular.power_w,
        frequency_hz=frequency,
        samples=samples,
    )


def peak_rotor_force_n(
    geometry: RotaryGeometry,
    *,
    samples: int = 360,
    trace: CycleTrace | None = None,
    mouth: MouthGeometry | None = None,
    bush: SwingBush | None = None,
    recess_pressure_pa: float,
    land_mode: str,
) -> float:
    """Return the peak true-geometry rotor gas load over one revolution.

    Swept over the separated range ``[alpha, 2*pi - alpha]`` (outside seal-over),
    this is the peak crank-pin journal reaction ``|R_j| = |F_gas|`` (Section 4.6).
    """

    geometry.validate()
    if samples < 8:
        raise ValueError("The peak-force sweep needs at least eight samples.")

    trace = build_cycle_trace(geometry) if trace is None else trace
    bush = SwingBush() if bush is None else bush
    half_angle = seal_over_half_angle_rad(geometry)
    span = FULL_TURN_RAD - 2.0 * half_angle
    peak = 0.0
    for index in range(samples + 1):
        angle = half_angle + span * index / samples
        pressures = port_timed_pressures(geometry, angle, trace=trace)
        fx, fy, _moment = _wetted_rotor_force(
            geometry,
            angle,
            pressures.suction_pressure_pa,
            pressures.compression_pressure_pa,
            mouth,
            bush,
            recess_pressure_pa,
            land_mode,
        )
        peak = max(peak, hypot(fx, fy))
    return peak
