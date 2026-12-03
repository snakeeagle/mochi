"""Bush oil films: clearances, 1-D Reynolds solver, curved and flat films, checks.

One file per component (2026-10-04). Merged from: ``bush_film``, ``physical_checks``,
``line_reynolds``, ``arc_film``, ``slider_film``.
Each section below starts with that module's original documentation.
"""

from __future__ import annotations

from dataclasses import dataclass
from math import isfinite, pi, sqrt

import numpy as np
from scipy.linalg import solve_banded

from mochi.common import inputs
from mochi.common.chamber import (
    RECESS_PRESSURE_PA,
    CycleTrace,
    port_timed_pressures,
    require_recess_pressure,
)
from mochi.common.geometry import RotaryGeometry, SwingBush, prescribed_state, vane_tip_round
from mochi.common.oil import LUBRICANT_VISCOSITY_PA_S

# ================================================================================================
# bush_film -- Swing-bush lubrication films as incompressible Couette + Poiseuille flow.
# ================================================================================================
# Each swing-bush piece runs on two ~10 micrometre oil films: a **curved** film
# between the bush outside diameter and the rotor's circular groove, and a
# **flat** film between the bush flat and the fixed vane. The bush holds a fixed
# attitude and only translates with the groove centre (PHYSICS.md section 3.4),
# so the two films are driven by different no-slip wall motions:
#
# * flat film: the bush translates along the fixed vane -> sliding speed is the
#   groove-centre translation rate (up to ~0.86 m/s at 30 Hz);
# * curved film: the rotor tilts +/-10.37 deg relative to the fixed-attitude bush
#   -> sliding speed is that orientation-swing rate times the bush radius
#   (up to ~0.27 m/s), **not** the full shaft speed.
#
# Each film is treated as a 1-D incompressible thin film of uniform gap ``h``:
# Couette shear from the wall motion plus a Poiseuille pressure that is set by the
# gas pressures at the two film ends (the chamber pressure at the chamber-side opening/OD end and
# the 4.0 MPa crank-side pressure at the inner end). With a uniform gap the pressure
# is linear between the two end pressures; the wall shear traction is ``mu U / h``.
# The film also reported: leakage flux (Couette + Poiseuille) and friction power.
#
# Lubricant: mochi.common.oil (2026-10-21) -- ISO VG 32 polyol ester oil, median of ten
# products, at the provisional 75 degC sump temperature: mu = 9.54 mPa*s, neat oil,
# refrigerant dilution not applied. Before: POE ISO VG68 at ~80 C, 0.010 Pa*s. See
# PHYSICS.md section 3.6. This is a quasi-static film model on the prescribed motion;
# it carries no hydrodynamic (wedge) load, which would need a Reynolds/eccentricity model.
# ``LUBRICANT_VISCOSITY_PA_S`` is imported from there and re-exported, since the film,
# bearing and verification defaults read it from this module.

# Axial running clearance per side, so the bush height is cylinder height minus
# both; sets the film "width" (the dimension along the bush axis).
AXIAL_CLEARANCE_M = inputs.current().geometry.axial.clearance_per_side_m  # inputs/geometry.toml

# Crank-angle step for the central-difference sliding velocities.
_VELOCITY_STEP_RAD = 1.0e-5


@dataclass(frozen=True, slots=True)
class FilmFace:
    """One lubrication film (flat or curved) on one bush piece (SI units).

    ``inlet_pressure_pa`` is the chamber-end gas pressure and
    ``outlet_pressure_pa`` the crank-end pressure; with a uniform gap the film
    pressure runs linearly between them. Positive ``slide_velocity`` and
    ``shear_stress`` share the same sign; ``friction_power_w`` is dissipative
    (non-negative). ``leakage_m3_s`` is signed toward increasing film coordinate.
    """

    name: str
    length_m: float
    film_thickness_m: float
    slide_velocity_m_s: float
    shear_stress_pa: float
    inlet_pressure_pa: float
    outlet_pressure_pa: float
    normal_force_n: float
    friction_force_n: float
    leakage_m3_s: float
    friction_power_w: float

    def pressure_at(self, fraction: float) -> float:
        """Linear film pressure at ``fraction`` in ``[0, 1]`` along the film."""

        return (
            self.inlet_pressure_pa + (self.outlet_pressure_pa - self.inlet_pressure_pa) * fraction
        )


@dataclass(frozen=True, slots=True)
class BushPieceFilm:
    """The flat and curved films of one bush piece (the IN or OUT side)."""

    side: str
    flat: FilmFace
    curved: FilmFace


@dataclass(frozen=True, slots=True)
class BushFilmState:
    """Both bush pieces' films at one crank angle, with bush totals."""

    crank_angle_rad: float
    viscosity_pa_s: float
    in_piece: BushPieceFilm
    out_piece: BushPieceFilm
    total_friction_power_w: float
    total_leakage_m3_s: float


def _central_difference(function, angle_rad: float, step_rad: float) -> float:
    return (function(angle_rad + step_rad) - function(angle_rad - step_rad)) / (2.0 * step_rad)


def flat_slide_velocity(geometry: RotaryGeometry, crank_angle_rad: float) -> float:
    """Bush translation speed along the vane (flat-film driver), m/s.

    The bush centre follows the groove centre ``cutout_center_m``; its vane-axis
    translation rate is ``omega * d(cutout_center_y)/d(theta)``.
    """

    def cutout_y(angle: float) -> float:
        return prescribed_state(geometry, angle).cutout_center_m[1]

    d_y = _central_difference(cutout_y, crank_angle_rad, _VELOCITY_STEP_RAD)
    return geometry.angular_speed_rad_s * d_y


def curved_slide_velocity(geometry: RotaryGeometry, crank_angle_rad: float) -> float:
    """Rotor-vs-bush sliding speed on the curved film, m/s.

    The fixed-attitude bush translates with the groove centre, so only the
    rotor's orientation swing shears the curved film:
    ``omega * d(rotor_orientation)/d(theta) * r_bush``.
    """

    def orientation(angle: float) -> float:
        return prescribed_state(geometry, angle).rotor_orientation_rad

    d_orientation = _central_difference(orientation, crank_angle_rad, _VELOCITY_STEP_RAD)
    return geometry.angular_speed_rad_s * d_orientation * SwingBush().piece_outer_radius_m


def _film_face(
    name: str,
    length_m: float,
    thickness_m: float,
    slide_velocity_m_s: float,
    height_m: float,
    viscosity_pa_s: float,
    inlet_pressure_pa: float,
    outlet_pressure_pa: float,
) -> FilmFace:
    shear_stress = viscosity_pa_s * slide_velocity_m_s / thickness_m
    pressure_gradient = (outlet_pressure_pa - inlet_pressure_pa) / length_m
    # Flux per unit width: Couette drag minus Poiseuille back-flow.
    flux_per_width = (
        0.5 * slide_velocity_m_s * thickness_m
        - (thickness_m**3 / (12.0 * viscosity_pa_s)) * pressure_gradient
    )
    return FilmFace(
        name=name,
        length_m=length_m,
        film_thickness_m=thickness_m,
        slide_velocity_m_s=slide_velocity_m_s,
        shear_stress_pa=shear_stress,
        inlet_pressure_pa=inlet_pressure_pa,
        outlet_pressure_pa=outlet_pressure_pa,
        normal_force_n=0.5 * (inlet_pressure_pa + outlet_pressure_pa) * length_m * height_m,
        friction_force_n=shear_stress * length_m * height_m,
        leakage_m3_s=flux_per_width * height_m,
        friction_power_w=abs(shear_stress * slide_velocity_m_s) * length_m * height_m,
    )


def film_thicknesses_m(geometry: RotaryGeometry, bush: SwingBush) -> tuple[float, float]:
    """Return ``(flat_film, curved_film)`` gaps from the shift geometry (m).

    Both are 0.010 mm for the supplied geometry: the flat film is
    ``flat_offset + shift - vane_half`` and the curved film is
    ``cutout_radius - bush_radius - shift`` (PHYSICS.md section 3.3).
    """

    flat_film = bush.flat_offset_m + bush.piece_shift_m - 0.5 * geometry.vane_width_m
    curved_film = geometry.cutout_radius_m - bush.piece_outer_radius_m - bush.piece_shift_m
    return flat_film, curved_film


def full_flat_contact_length_m(bush: SwingBush) -> float:
    """Full bush flat-face contact chord length against the vane flank (m)."""

    return 2.0 * sqrt(
        (bush.piece_outer_radius_m - bush.fillet_radius_m) ** 2
        - (bush.flat_offset_m + bush.fillet_radius_m) ** 2
    )


def flat_contact_length_m(
    geometry: RotaryGeometry,
    crank_angle_rad: float,
    bush: SwingBush | None = None,
) -> float:
    """Effective bush flat-face contact length on the vane flank at one crank angle.

    The bush flat spans the groove centre plus/minus half the full chord, but only
    the **straight** vane flank above the tip round carries it (``y >= y_tip + R``,
    :func:`mochi.common.geometry.vane_tip_round`). Near BDC the groove centre drops so
    the lowest part of the flat overhangs the R1.5 tip corner and the contact
    shortens from the full 11.94 mm to about 11.47 mm; it is full away from BDC.
    """

    bush = SwingBush() if bush is None else bush
    full_flat = full_flat_contact_length_m(bush)
    half_flat = 0.5 * full_flat
    groove_y = prescribed_state(geometry, crank_angle_rad).cutout_center_m[1]
    _, flank_top, _, _ = vane_tip_round(geometry)
    lower = max(groove_y - half_flat, flank_top)
    return max(min(groove_y + half_flat - lower, full_flat), 0.0)


def film_state(
    geometry: RotaryGeometry,
    crank_angle_rad: float,
    *,
    viscosity_pa_s: float = LUBRICANT_VISCOSITY_PA_S,
    bush: SwingBush | None = None,
    trace: CycleTrace | None = None,
    in_chamber_pressure_pa: float | None = None,
    out_chamber_pressure_pa: float | None = None,
    recess_pressure_pa: float = RECESS_PRESSURE_PA,
) -> BushFilmState:
    """Solve both bush pieces' films at one crank angle.

    The IN piece faces the suction chamber and the OUT piece the compression
    chamber; each film runs between that chamber pressure (chamber-side opening/OD end) and the
    crank-side pressure (inner end). Chamber pressures default to the port-timed
    rule (section 3.4) but can be overridden. Boundary-condition assignment is a
    first-cut modelling choice (the exact film-edge-to-gas-space topology is a
    deferred open item), hence the explicit pressure arguments.
    """

    if not isfinite(crank_angle_rad):
        raise ValueError("Crank angle must be finite.")
    if not isfinite(viscosity_pa_s) or viscosity_pa_s <= 0.0:
        raise ValueError("Viscosity must be a positive, finite value in Pa*s.")
    require_recess_pressure(recess_pressure_pa)
    geometry.validate()
    bush = SwingBush() if bush is None else bush
    bush.validate(geometry)

    flat_h, curved_h = film_thicknesses_m(geometry, bush)
    if flat_h <= 0.0 or curved_h <= 0.0:
        raise ValueError("Film thicknesses must be positive; check the bush shift geometry.")

    # The flat contact shortens near BDC as the bush overhangs the R1.5 vane-tip
    # round; the curved face (on the rotor groove) is unaffected.
    length_flat = flat_contact_length_m(geometry, crank_angle_rad, bush)
    length_curved = bush.piece_outer_radius_m * 2.0 * bush.half_arc_rad()
    height = geometry.cylinder_height_m - 2.0 * AXIAL_CLEARANCE_M

    velocity_flat = flat_slide_velocity(geometry, crank_angle_rad)
    velocity_curved = curved_slide_velocity(geometry, crank_angle_rad)

    if in_chamber_pressure_pa is None or out_chamber_pressure_pa is None:
        pressures = port_timed_pressures(geometry, crank_angle_rad, trace=trace)
        if in_chamber_pressure_pa is None:
            in_chamber_pressure_pa = pressures.suction_pressure_pa
        if out_chamber_pressure_pa is None:
            out_chamber_pressure_pa = pressures.compression_pressure_pa

    def piece(side: str, chamber_pressure_pa: float) -> BushPieceFilm:
        return BushPieceFilm(
            side=side,
            flat=_film_face(
                "flat",
                length_flat,
                flat_h,
                velocity_flat,
                height,
                viscosity_pa_s,
                chamber_pressure_pa,
                recess_pressure_pa,
            ),
            curved=_film_face(
                "curved",
                length_curved,
                curved_h,
                velocity_curved,
                height,
                viscosity_pa_s,
                chamber_pressure_pa,
                recess_pressure_pa,
            ),
        )

    in_piece = piece("IN", in_chamber_pressure_pa)
    out_piece = piece("OUT", out_chamber_pressure_pa)

    faces = (in_piece.flat, in_piece.curved, out_piece.flat, out_piece.curved)
    return BushFilmState(
        crank_angle_rad=crank_angle_rad,
        viscosity_pa_s=viscosity_pa_s,
        in_piece=in_piece,
        out_piece=out_piece,
        total_friction_power_w=sum(face.friction_power_w for face in faces),
        total_leakage_m3_s=sum(abs(face.leakage_m3_s) for face in faces),
    )


def friction_power_cycle_w(
    geometry: RotaryGeometry,
    *,
    samples: int = 360,
    viscosity_pa_s: float = LUBRICANT_VISCOSITY_PA_S,
    trace: CycleTrace | None = None,
) -> float:
    """Crank-angle-averaged total bush-film friction power over one revolution.

    A mechanical loss term to later subtract from the indicated power for a
    shaft-power estimate.
    """

    if samples < 8:
        raise ValueError("The friction-power average needs at least eight samples.")

    total = 0.0
    for index in range(samples):
        angle = 2.0 * pi * index / samples
        total += film_state(
            geometry, angle, viscosity_pa_s=viscosity_pa_s, trace=trace
        ).total_friction_power_w
    return total / samples


# ================================================================================================
# physical_checks -- Internal physical-plausibility checks for the film solvers.
# ================================================================================================
# These exist because of how the 2026-08 cavitation bug was found. The film pressure field had
# been running at a total **absolute** pressure of -11.6 MPa -- tension no lubricant can carry --
# for as long as the gas boundary conditions had been in place, and nothing in the code
# objected. (That window was part of a single working session and was never committed; the
# point is not how long it lasted but that nothing *could* have caught it.)
#
# It surfaced only when an external comparison made someone ask why a friction number
# looked large, and the actual evidence, once looked for, was entirely internal: the field
# itself was impossible on its own terms.
#
# So the lesson was not that the project needed a better reference. It was that a solver
# returning a physically impossible field should say so. The checks here are that voice: cheap,
# opt-in assertions over quantities whose valid range follows from physics rather than from
# tuning.
#
# They default to **off** in the solvers' hot path -- a coupled orbit evaluates these films tens
# of thousands of times -- and are meant to be switched on when a configuration is new or a
# result is surprising. :func:`check_pressure_field` is the one that would have caught the bug.


class PhysicalityError(ValueError):
    """A solver produced a field or state that cannot exist physically."""


def check_pressure_field(
    pressure: np.ndarray,
    *,
    reference_pressure_pa: float = 0.0,
    vapour_pressure_pa: float = 0.0,
    label: str = "film",
) -> None:
    """Raise when the film pressure implies impossible tension in the lubricant.

    ``pressure`` is the solved field, absolute -- which is what every film solver here
    now works in. ``reference_pressure_pa`` survives for a caller that still hands over a
    field relative to some immersion pressure; it defaults to zero and the absolute field is
    ``pressure + reference``. That field may not fall below ``vapour_pressure_pa``: a liquid
    cannot be pulled below its vapour pressure, it cavitates instead.

    This is the check that would have caught the 2026-08 bug, where disabling the cavitation
    clamp under a gas boundary let the diverging half-stroke of a reciprocating pad reach
    -11.6 MPa absolute.
    """

    absolute = np.asarray(pressure, dtype=float) + reference_pressure_pa
    worst = float(np.min(absolute))
    if worst < vapour_pressure_pa:
        raise PhysicalityError(
            f"{label}: absolute pressure reaches {worst / 1e6:.3f} MPa, below the vapour "
            f"pressure {vapour_pressure_pa / 1e6:.3f} MPa -- the lubricant would cavitate. "
            f"A cavitation clamp is missing or its floor is set below the vapour pressure."
        )


def check_film_positive(film: np.ndarray, *, label: str = "film") -> None:
    """Raise when the film thickness is non-positive anywhere (surfaces interpenetrating)."""

    film = np.asarray(film, dtype=float)
    worst = float(np.min(film))
    if not np.all(np.isfinite(film)) or worst <= 0.0:
        raise PhysicalityError(
            f"{label}: film thickness reaches {worst * 1e6:.4f} um -- the surfaces "
            f"interpenetrate. The geometry demands contact the model is not carrying."
        )


def check_eccentricity_ratio(ratio: float, *, limit: float = 1.0, label: str = "arc film") -> None:
    """Raise when an eccentricity ratio exceeds what the clearance geometrically allows.

    A ratio above 1 means the piece centre is further from the groove centre than the
    clearance -- geometrically impossible for rigid surfaces. Reaching it means the load path
    demands a contact reaction; if a hard clamp is absorbing that instead of a contact model,
    the clamp value is deciding the answer (see docs/bush_film_revision_2026-08.md section 5,
    where moving it 0.95 -> 0.999 swings the minimum film by 4900 %).
    """

    if not np.isfinite(ratio) or ratio > limit:
        raise PhysicalityError(
            f"{label}: eccentricity ratio {ratio:.3f} exceeds {limit:.3f} -- the piece is "
            f"further off centre than the clearance allows. A contact model, not a clamp, "
            f"has to carry this."
        )


def check_energy_sign(power_w: float, *, label: str = "friction") -> None:
    """Raise on negative dissipation -- friction cannot return energy to the system."""

    if not np.isfinite(power_w) or power_w < 0.0:
        raise PhysicalityError(
            f"{label}: dissipated power is {power_w:.4f} W. Friction cannot be negative."
        )


# ================================================================================================
# line_reynolds -- 1-D Reynolds *line* solver: axial-uniform pressure solved along the film line.
# ================================================================================================
# Shared machinery for the swing-bush films (:mod:`mochi.common.films`,
# :mod:`mochi.common.films`). Under the **axial-uniform (long-bearing)** assumption the
# pressure does not vary across the axial width -- it is solved as a 1-D boundary-value
# problem *along the film line* (circumferential ``beta`` for the curved arc, sliding
# ``s`` for the flat pad) and then multiplied by the axial height ``H`` for the force.
#
# This is the reduction requested for the bush films: at their aspect ratio (film-line
# length short, axial width ``H`` long, ``L/D > 1``) the Poiseuille pressure escapes
# **along the film line**, not axially, so ``dp/dz ~ 0`` and the 1-D problem is the
# line direction. It is the *opposite* reduction to the axial short-bearing
# (:mod:`mochi.common.verification`, Ocvirk) that is correct for the ``L/D < 1`` crank-pin
# journal, where the pressure escapes axially instead.
#
# The line problem is the variable-coefficient two-point BVP
#
#     d/dxi ( h^3 dp/dxi ) = g(xi),    p = 0 at both ends,
#
# with ``h(xi)`` the film thickness and ``g(xi)`` the (already-scaled) Reynolds source.
# It is discretised in **conservative flux form** on a uniform grid -- fluxes
# ``h^3 dp/dxi`` evaluated at the cell faces with the midpoint ``h`` -- giving a
# tridiagonal system solved by :func:`scipy.linalg.solve_banded`. **Gumbel
# (half-Sommerfeld) cavitation** then clamps ``p >= 0`` pointwise -- by default, and only
# when this solution is the whole field. Callers that superpose a gas bias on top pass
# ``cavitation=False`` and clamp the **total** themselves, because that is where the
# constraint lives. See PHYSICS.md Section 4.11.


def solve_line_pressure(
    film: np.ndarray, source: np.ndarray, step: float, *, cavitation: bool = True
) -> np.ndarray:
    """Solve ``d/dxi (film^3 dp/dxi) = source`` on a uniform grid, ``p = 0`` at the ends.

    ``film`` (``h > 0``) and ``source`` (``g``) are equal-length samples on a uniform
    grid of spacing ``step``. Returns the pressure (same length, zero at the two ends).
    The conservative flux discretisation with midpoint ``h^3`` faces is exact for a
    quadratic pressure and second-order in ``step`` for the variable-coefficient problem.

    ``cavitation`` (default ``True``) applies **Gumbel (half-Sommerfeld) cavitation**,
    clamping ``p >= 0`` -- correct only when this field *is* the total field and its
    ambient is the cavitation pressure.

    Set it ``False`` when a gas bias will be **superposed** on this solution, so that the
    caller can clamp the *total*. That is the only supported reason: an earlier version of
    this docstring said the unclamped full-Sommerfeld field was "the physical choice when a
    high gas pressure floods the film and suppresses cavitation", and that claim is false --
    measured at the real bush operating state it lets the total reach -566 MPa absolute
    (docs/bush_film_revision_2026-08.md section 2, and the fields in
    results/data/cavitation/). Cavitation constrains the total field, never the
    hydrodynamic part alone; leaving a superposed total unclamped is a bug, not a model
    choice.
    """

    film = np.asarray(film, dtype=float)
    source = np.asarray(source, dtype=float)
    if film.shape != source.shape or film.ndim != 1:
        raise ValueError("film and source must be 1-D arrays of the same length.")
    n = film.size
    if n < 3:
        raise ValueError("The line grid needs at least three points.")
    if not (np.all(np.isfinite(film)) and np.all(film > 0.0)):
        raise ValueError("Film thickness must be finite and positive everywhere.")
    if not np.all(np.isfinite(source)):
        raise ValueError("Source must be finite everywhere.")
    if not (np.isfinite(step) and step > 0.0):
        raise ValueError("Grid step must be a positive, finite length.")

    # h^3 at the interior cell faces (xi_{i+1/2}), length n - 1.
    faces = (0.5 * (film[:-1] + film[1:])) ** 3
    lower = faces[:-1]  # h^3_{i-1/2} for interior nodes i = 1 .. n-2
    upper = faces[1:]  # h^3_{i+1/2}
    diag = -(lower + upper)

    # Banded storage for solve_banded((1, 1), ...): row 0 super-, 1 diag, 2 sub-diagonal.
    ab = np.zeros((3, n - 2))
    ab[0, 1:] = upper[:-1]
    ab[1, :] = diag
    ab[2, :-1] = lower[1:]
    rhs = step * step * source[1:-1]

    pressure = np.zeros(n)
    pressure[1:-1] = solve_banded((1, 1), ab, rhs)
    if cavitation:
        np.maximum(pressure, 0.0, out=pressure)  # Gumbel (half-Sommerfeld) cavitation
    return pressure


def poiseuille_bias_pressure(
    film: np.ndarray, step: float, pressure_start: float, pressure_end: float
) -> np.ndarray:
    """Homogeneous (source-free) Reynolds field driven by unequal end pressures.

    The film ends open to gas at ``pressure_start`` / ``pressure_end`` (the local chamber
    or crank-side pressures, absolute). With no wedge/squeeze source the Reynolds equation
    ``d/dxi(h^3 dp/dxi) = 0`` has ``h^3 dp/dxi = Q`` constant, so

        p(xi) = p_start + (p_end - p_start) * C(xi) / C(L),   C(xi) = integral_0^xi h^-3 dxi',

    a pure pressure-driven (Poiseuille) throughflow field. Because the Reynolds equation
    is **linear in pressure**, the full film pressure is the superposition
    ``p = p_hydro (this module's :func:`solve_line_pressure`, p=0 ends) + p_gas`` -- valid
    while the total stays above the cavitation pressure, which the MPa-scale chamber
    pressures ensure. Returns the gas-bias pressure on the same grid; the end values are
    exactly ``pressure_start`` / ``pressure_end``. See PHYSICS.md Section 4.11.
    """

    film = np.asarray(film, dtype=float)
    if film.ndim != 1 or film.size < 3:
        raise ValueError("Film must be a 1-D array with at least three points.")
    if not (np.all(np.isfinite(film)) and np.all(film > 0.0)):
        raise ValueError("Film thickness must be finite and positive everywhere.")
    if not (np.isfinite(step) and step > 0.0):
        raise ValueError("Grid step must be a positive, finite length.")
    if not (np.isfinite(pressure_start) and np.isfinite(pressure_end)):
        raise ValueError("End pressures must be finite.")

    inv_h3 = film**-3.0
    # Cumulative trapezoidal integral C(xi) of h^-3, zero at the first node.
    cumulative = np.concatenate(([0.0], np.cumsum(0.5 * (inv_h3[:-1] + inv_h3[1:]) * step)))
    total = cumulative[-1]
    if total <= 0.0:  # degenerate; fall back to a linear ramp
        fraction = np.linspace(0.0, 1.0, film.size)
    else:
        fraction = cumulative / total
    return pressure_start + (pressure_end - pressure_start) * fraction


def poiseuille_shear_and_dissipation(
    film: np.ndarray,
    pressure: np.ndarray,
    step: float,
    viscosity_pa_s: float,
    *,
    scale: float = 1.0,
) -> tuple[np.ndarray, float]:
    """Pressure-driven part of the wall shear, and the dissipation that goes with it.

    The velocity profile between the walls is Couette **plus** Poiseuille,
    ``u(y) = U y/h + (dp/dx)(y^2 - h y)/(2 mu)``, so the wall shear stress is

        tau(y=0) = mu U/h - (h/2) dp/dx        (the stationary wall)
        tau(y=h) = mu U/h + (h/2) dp/dx        (the wall moving at U)

    and the dissipation picks up a second term (the cross term integrates to zero):

        integral over y of mu (du/dy)^2 = mu U^2/h + h^3 (dp/dx)^2 / (12 mu).

    Only the ``mu U/h`` half was ever modelled here. That is defensible where entrainment
    dominates and wrong where pressure does, which is exactly the split between the two bush
    films: the flat pad slides along the vane at ~0.54 m/s, while the curved piece nearly
    co-rotates with the rotor groove (relative slide ~0.17 m/s) and its film is squeeze- and
    pressure-driven.

    ``pressure`` is the solved field on the same uniform ``step`` grid as ``film``. ``scale``
    maps the grid coordinate to physical length (``x = scale * xi``): the arc passes its
    radius, since it is gridded on ``beta`` while the shear lives in ``x = r beta``; the flat
    pad leaves it at 1.

    Returns ``((h/2) dp/dx, integral h^3 (dp/dx)^2/(12 mu) dx)``. The force per area ON a
    wall along ``+x`` is ``tau`` at the lower wall and ``-tau`` at the upper one (the wall
    normal flips), so the pressure-driven part is ``-(h/2) dp/dx`` on **either** wall and
    only the Couette part, ``+mu U/h`` on the stationary wall and ``-mu U/h`` on the moving
    one, depends on which body moves. The second is per unit axial width; multiply by ``H``.

    A cavitated stretch is flat at the floor, so ``dp/dx`` is zero there and both terms drop
    out on their own -- no masking needed.
    """

    gradient = np.gradient(np.asarray(pressure, dtype=float), step) / scale
    traction = 0.5 * np.asarray(film, dtype=float) * gradient
    dissipation = float(
        np.trapezoid(film**3 * gradient**2 / (12.0 * viscosity_pa_s), dx=step * scale)
    )
    return traction, dissipation


# ================================================================================================
# arc_film -- Partial-arc oil-film force (curved swing-bush piece film), axial-uniform 1-D.
# ================================================================================================
# Each swing-bush piece is a **partial** journal: its convex OD arc runs in the
# concave rotor groove over a limited span (the piece is not a full ring, Section
# 3.3/4.11). This gives the 2-D film reaction on the piece as a function of the piece
# eccentricity ``(e_x, e_y) = O_p - O_h`` (piece centre relative to groove centre) and
# its rate.
#
# The pressure is solved with the **axial-uniform (long-bearing) 1-D Reynolds**
# reduction: at the bush aspect ratio the film escapes **circumferentially**, not
# axially (``L/D > 1``), so ``dp/dz ~ 0`` and the pressure is solved *along the arc*
# and multiplied by the axial height ``H``. This is the opposite reduction to the
# axial short-bearing (:mod:`mochi.common.verification`, Ocvirk), which is the correct one for
# the ``L/D < 1`` crank-pin journal. Film thickness
#
#     h(beta) = c - (e_x cos beta + e_y sin beta),
#
# with ``beta`` the **world azimuth** measured from ``+x``, increasing counter-clockwise
# (the grid always runs ``beta_start -> beta_end``). The caller owns where that interval
# sits, and this matters: the two bush pieces are **mirror images** about the vane, so a
# caller placing one at ``0`` and the other at ``pi`` gets intervals whose *ends mean
# opposite things* — one runs crank side->chamber-side opening, the other chamber-side
# opening->crank side. Any relative
# coordinate derived from ``beta`` must account for that (see PHYSICS.md 4.11 and
# ``results/data/README.txt``). Along the arc-length ``x = r beta``
# the Reynolds equation ``d/dx (h^3/(12 mu) dp/dx) = ubar dh/dx + dh/dt`` becomes
#
#     d/dbeta ( h^3 dp/dbeta ) = 12 mu r^2 S(beta),
#     S(beta) = Omega (e_x sin beta - e_y cos beta) - (edot_x cos beta + edot_y sin beta),
#
# ``Omega = ubar / r`` the entrainment (mean surface) angular speed of the rotor groove
# and piece. The arc is open to oil at both circumferential edges, so ``p = 0`` there;
# the line problem is solved by :func:`mochi.common.films.solve_line_pressure` with
# Gumbel (half-Sommerfeld) cavitation. The pressure acts radially inward on the piece
# over the wetted area ``dA = r H dbeta``, so
#
#     F_x = - r H integral p cos beta dbeta,
#     F_y = - r H integral p sin beta dbeta.
#
# The radial pressure passes through the arc's centre of curvature ``O_p``, so it
# contributes **no moment** about ``O_p``; the piece attitude is driven by the
# flat-film moment (:mod:`mochi.common.films`) and by the Couette shear below.
#
# The groove sweeping past the piece at ``shear_speed_rad_s`` also drives a tangential
# traction ``mu (Omega_rel r) / h``, reported both as a moment about ``O_p`` and as an
# in-plane **force**. Both matter here. Keeping a **partial** arc preserves a tangential
# asymmetry a full ring averages out, and running eccentric breaks the remaining
# cancellation, so the shear resultant is a real load on the piece rather than the pure
# torque a concentric full journal would give. See PHYSICS.md Section 4.11.


@dataclass(frozen=True, slots=True)
class ArcFilmForce:
    """Partial-arc film reaction on a bush piece (global frame, SI units)."""

    force_x_n: float
    force_y_n: float
    min_film_thickness_m: float  # of the film actually solved (floored, if a floor applies)
    max_pressure_pa: float
    # The true separation before any floor. Negative means the surfaces have closed and the
    # asperity contact -- not this film -- is carrying the load there.
    min_separation_m: float = 0.0
    throughflow_m3_s: float = 0.0  # pressure-driven (Poiseuille) leakage across the arc
    shear_moment_nm: float = 0.0  # Couette shear moment on the piece about O_p (rotor-swing drag)
    # The same Couette traction as a FORCE. The tangential resultant vanishes only when the
    # tangents sweep a full turn over a film that weights them all equally -- a CONCENTRIC
    # closed journal -- which is the case a full-bearing treatment quietly relies on when it
    # reports the shear moment alone. This film has neither property: it runs on the 86.5 deg
    # sealing land, where the tangents share a direction, and it runs eccentric, which
    # correlates 1/h with the tangent and is enough to break the cancellation on its own. The
    # resultant is a real in-plane force on the piece. Zero when ``shear_speed_rad_s`` is.
    shear_force_x_n: float = 0.0
    shear_force_y_n: float = 0.0
    #: The pressure-driven (Poiseuille) part of the shear above, ``-(h/2) dp/dx``, as a force and
    #: a moment about O_p. It is the one part of the wall traction that is NOT equal and
    #: opposite on the two walls: Poiseuille flow drags BOTH walls down the gradient, the
    #: difference being the end-gas push on the film. The rotor groove takes the same
    #: ``-(h/2) dp/dx`` as the piece, so its reaction is ``-(shear - poiseuille) + poiseuille``
    #: (PHYSICS.md 4.14, 2026-11-26).
    poiseuille_force_x_n: float = 0.0
    poiseuille_force_y_n: float = 0.0
    poiseuille_moment_nm: float = 0.0
    #: Viscous loss in this film, split so an A-B can see which half moved. Couette is
    #: ``mu U^2 integral dx/h``; Poiseuille is ``integral h^3 (dp/dx)^2/(12 mu) dx``, which
    #: does not involve U at all -- a squeeze-driven film dissipates even at zero slide.
    couette_dissipation_w: float = 0.0
    poiseuille_dissipation_w: float = 0.0
    # Solved field, populated only when ``return_field=True`` (diagnostics/export; a coupled
    # orbit evaluates this film tens of thousands of times and does not want the arrays).
    beta_rad: np.ndarray | None = None  # absolute arc azimuth
    film_m: np.ndarray | None = None
    pressure_pa: np.ndarray | None = None  # absolute, as the end pressures are


def arc_film_force(
    ecc_x_m: float,
    ecc_y_m: float,
    ecc_dot_x_m_s: float,
    ecc_dot_y_m_s: float,
    entrainment_speed_rad_s: float,
    *,
    beta_start_rad: float,
    beta_end_rad: float,
    radius_m: float,
    length_m: float,
    clearance_m: float,
    viscosity_pa_s: float = LUBRICANT_VISCOSITY_PA_S,
    n_beta: int = 361,
    pressure_start_pa: float = 0.0,
    pressure_end_pa: float = 0.0,
    cavitation_pressure_pa: float = 0.0,
    shear_speed_rad_s: float = 0.0,
    min_film_m: float = 0.0,
    check_physical: bool = False,
    reference_pressure_pa: float = 0.0,
    return_field: bool = False,
) -> ArcFilmForce:
    """Axial-uniform 1-D film reaction on a partial-arc (bush) piece.

    ``ecc = (e_x, e_y) = O_p - O_h`` is the piece-centre offset from the groove
    centre; the wetted arc runs from ``beta_start_rad`` to ``beta_end_rad``; ``length_m``
    is the axial height ``H``. The pressure is solved along the arc (axial-uniform) and integrated
    with the height, so the returned 2-D force on the piece is ``O(H)``; its reaction
    ``-F`` acts on the rotor groove.

    ``min_film_m`` holds the solved film open **point by point** where the surfaces have
    closed, and leaves it alone everywhere else. Left at zero the film must be open on its
    own and a closed one raises. Note what this does *not* do: it does not touch the
    eccentricity, so a caller can hand the same ``ecc`` to
    :func:`mochi.common.contact.greenwood_tripp_pressure` over the same arc and get the
    same ``h(beta)`` -- the film and the contact then describe one geometry rather than two.

    ``pressure_start_pa`` / ``pressure_end_pa`` are the gas pressures the arc ends open
    to (the local chamber / crank-side pressures, in the same reference as
    ``cavitation_pressure_pa``; ``pressure_start_pa`` sits at ``beta_start_rad`` and
    ``pressure_end_pa`` at ``beta_end_rad``). They add the
    Poiseuille gas-bias field (:func:`mochi.common.films.poiseuille_bias_pressure`) to
    the hydrodynamic pressure by superposition; both default to zero (the pure
    hydrodynamic film). ``throughflow_m3_s`` reports the resulting pressure-driven
    leakage ``H (p_start - p_end)/(12 mu integral h^-3 dx)``.

    ``cavitation_pressure_pa`` is the pressure below which the film cavitates, in the same
    absolute reference as the end pressures; the clamp is applied to the **total**
    (hydrodynamic + gas)
    field. The default ``0.0`` is classic Gumbel (half-Sommerfeld) cavitation.

    Set ``return_field=True`` to also get the solved arrays back (``position_m``/``beta_rad``,
    ``film_m``, ``pressure_pa``) for diagnostics and export; it is off by default because a
    coupled orbit evaluates these films tens of thousands of times.
    """

    for value in (ecc_x_m, ecc_y_m, ecc_dot_x_m_s, ecc_dot_y_m_s, entrainment_speed_rad_s):
        if not isfinite(value):
            raise ValueError("Eccentricity, its rate, and the speed must be finite.")
    span = beta_end_rad - beta_start_rad
    if not isfinite(span) or not (0.0 < span <= 2.0 * np.pi):
        raise ValueError("The arc must run beta_start -> beta_end with 0 < span <= 2*pi.")
    for name, value in (("radius", radius_m), ("length", length_m), ("clearance", clearance_m)):
        if not isfinite(value) or value <= 0.0:
            raise ValueError(f"Piece {name} must be a positive, finite length in metres.")
    if not isfinite(viscosity_pa_s) or viscosity_pa_s <= 0.0:
        raise ValueError("Viscosity must be a positive, finite value in Pa*s.")
    if n_beta < 16:
        raise ValueError("The arc grid needs at least 16 points.")

    beta = np.linspace(beta_start_rad, beta_end_rad, n_beta)
    cos_b, sin_b = np.cos(beta), np.sin(beta)
    film = clearance_m - (ecc_x_m * cos_b + ecc_y_m * sin_b)
    separation = float(np.min(film))
    if min_film_m > 0.0:
        # Reynolds is undefined once the surfaces close, so hold the film open where -- and
        # ONLY where -- it has closed. Everywhere else the geometry is untouched, which is
        # what lets the asperity contact evaluate the same h(beta) this does.
        film = np.maximum(film, min_film_m)
    elif separation <= 0.0:
        raise ValueError("Piece eccentricity exceeds the clearance (metal contact).")

    # S(beta) = ubar dh/dx + dh/dt with x = r*beta and Omega = ubar/r; the scaled line
    # source is g = 12 mu r^2 S (see module docstring). Finite-volume split over the cell
    # [beta_i - d/2, beta_i + d/2]: the wedge integrates to a difference of FACE films, so
    # the Couette fluxes telescope and the cell balance conserves mass exactly; the squeeze
    # dh/dt is a volume source and stays at the node (midpoint rule).
    d_beta = span / (n_beta - 1)
    face_hi, face_lo = beta + 0.5 * d_beta, beta - 0.5 * d_beta
    film_hi = clearance_m - (ecc_x_m * np.cos(face_hi) + ecc_y_m * np.sin(face_hi))
    film_lo = clearance_m - (ecc_x_m * np.cos(face_lo) + ecc_y_m * np.sin(face_lo))
    if min_film_m > 0.0:
        film_hi = np.maximum(film_hi, min_film_m)
        film_lo = np.maximum(film_lo, min_film_m)
    source = entrainment_speed_rad_s * (film_hi - film_lo) / d_beta - (
        ecc_dot_x_m_s * cos_b + ecc_dot_y_m_s * sin_b
    )
    line_source = 12.0 * viscosity_pa_s * radius_m**2 * source

    gas_present = pressure_start_pa != 0.0 or pressure_end_pa != 0.0
    # Reynolds is linear in p, so the hydrodynamic field is solved UNCLAMPED and the gas bias
    # superposed; cavitation is then applied to the **total**, which is where the physical
    # constraint lives (see mochi.common.films for the same treatment).
    pressure = solve_line_pressure(film, line_source, d_beta, cavitation=False)

    throughflow = 0.0
    if gas_present:
        gas = poiseuille_bias_pressure(film, d_beta, pressure_start_pa, pressure_end_pa)
        pressure = pressure + gas  # superposition (Reynolds linear in p)
        # Pressure-driven throughflow (Poiseuille slot leakage) along the arc, arc
        # length element dx = r dbeta, so the h^-3 integral carries the r factor.
        inv_h3_integral = float(np.trapezoid(film**-3.0, dx=radius_m * d_beta))
        throughflow = (
            length_m
            * (pressure_start_pa - pressure_end_pa)
            / (12.0 * viscosity_pa_s * inv_h3_integral)
        )
    np.maximum(pressure, cavitation_pressure_pa, out=pressure)
    if check_physical:
        check_film_positive(film, label="arc film")
        check_pressure_field(
            pressure, reference_pressure_pa=reference_pressure_pa, label="arc film"
        )

    force_x = -radius_m * length_m * float(np.trapezoid(pressure * cos_b, dx=d_beta))
    force_y = -radius_m * length_m * float(np.trapezoid(pressure * sin_b, dx=d_beta))
    # Couette shear moment on the piece about its centre O_p: the groove surface shears
    # the film at the relative rotation ``shear_speed_rad_s``, dragging the piece. The
    # tangential traction mu*(shear_speed*r)/h acts at lever r over dA = r H dbeta, so
    # M = mu * shear_speed * r^3 * H * integral(dbeta / h). This is the (viscous) moment
    # that couples the piece rotation to the rotor swing; zero when shear_speed = 0.
    #
    # The piece is the STATIONARY wall here -- the rotor groove sweeps past it at U -- so the
    # traction ON the piece is +mu U/h - (h/2) dp/dx. Only the Couette half depends on which
    # wall moves; the pressure-driven half is -(h/2) dp/dx on EITHER wall (Poiseuille flow
    # drags both walls down the gradient: tau_xy flips sign across the gap and so does the
    # wall normal). The flat pad takes the same -(h/2) dp/ds with -mu v/h (checked
    # 2026-10-12).
    poiseuille_traction, poiseuille_dissipation = poiseuille_shear_and_dissipation(
        film, pressure, d_beta, viscosity_pa_s, scale=radius_m
    )
    slide_speed = shear_speed_rad_s * radius_m
    shear_traction = viscosity_pa_s * slide_speed / film - poiseuille_traction  # Pa, along +beta
    # Loss, from the same quadrature the force uses so the two cannot drift apart. The line
    # element is dx = r dbeta, which is where the extra radius factor comes from.
    inverse_film_integral = float(np.trapezoid(1.0 / film, dx=d_beta))
    couette_dissipation = (
        viscosity_pa_s * slide_speed**2 * length_m * radius_m * inverse_film_integral
    )
    shear_moment = radius_m**2 * length_m * float(np.trapezoid(shear_traction, dx=d_beta))
    # Same traction resolved into the plane. The tangent at azimuth beta is (-sin, cos), so
    # the resultant vanishes only when the arc closes; on the sealing land it does not.
    shear_force_x = -radius_m * length_m * float(np.trapezoid(shear_traction * sin_b, dx=d_beta))
    shear_force_y = radius_m * length_m * float(np.trapezoid(shear_traction * cos_b, dx=d_beta))
    # The Poiseuille half alone (traction -(h/2) dp/dx on the piece; the same on the groove).
    pois_force_x = radius_m * length_m * float(np.trapezoid(poiseuille_traction * sin_b, dx=d_beta))
    pois_force_y = -radius_m * length_m * float(np.trapezoid(poiseuille_traction * cos_b, dx=d_beta))
    pois_moment = -(radius_m**2) * length_m * float(np.trapezoid(poiseuille_traction, dx=d_beta))
    return ArcFilmForce(
        force_x_n=force_x,
        force_y_n=force_y,
        min_film_thickness_m=float(np.min(film)),
        min_separation_m=separation,
        max_pressure_pa=float(np.max(pressure)),
        throughflow_m3_s=throughflow,
        shear_moment_nm=shear_moment,
        shear_force_x_n=shear_force_x,
        shear_force_y_n=shear_force_y,
        poiseuille_force_x_n=pois_force_x,
        poiseuille_force_y_n=pois_force_y,
        poiseuille_moment_nm=pois_moment,
        couette_dissipation_w=couette_dissipation,
        poiseuille_dissipation_w=length_m * poiseuille_dissipation,
        beta_rad=beta if return_field else None,
        film_m=film if return_field else None,
        pressure_pa=pressure if return_field else None,
    )


# ================================================================================================
# slider_film -- Flat slider oil-film force (swing-bush piece flat against the fixed vane), 1-D.
# ================================================================================================
# Each bush piece's flat face runs on the fixed vane flank -- a flat pad on a flat
# wall (Section 3.6/4.11). The pressure is solved with the **axial-uniform
# (long-bearing) 1-D Reynolds** reduction: at the pad aspect ratio the sliding length
# ``L_f`` is short and the axial height ``H`` long (``L/D > 1``), so the film escapes
# **along the sliding direction**, not axially -- ``dp/dz ~ 0`` and the pressure is
# solved along ``s`` and multiplied by ``H``. This is the correct reduction here (the
# opposite of the axial short-bearing used for the ``L/D < 1`` journal).
#
# At each position ``s`` along the flat (``s = 0`` at the pad centre, span ``L_f``,
# axial height ``H``) the film is
#
#     h(s) = (c_f - delta) + s * gamma,
#
# with ``delta`` the pad's normal approach toward the vane and ``gamma`` its in-plane
# tilt (the wedge = the piece attitude ``phi_k``). Along ``s`` the Reynolds equation
# ``d/ds (h^3/(12 mu) dp/ds) = ubar dh/ds + dh/dt`` becomes
#
#     d/ds ( h^3 dp/ds ) = 12 mu S(s),
#     S(s) = (U/2) gamma - delta_dot + s * gamma_dot,
#
# written in the PAD frame (``s``, ``delta``, ``gamma`` all ride the pad), with ``U`` the
# speed of the opposite wall past the pad and ``ubar = U/2`` the mean surface speed. That
# is the classic fixed-incline slider (pad at rest, runner at ``U``). The bush is the other
# way round: the pad moves and the vane is fixed, so with ``v`` the pad's own speed along
# the vane, ``U = -v`` -- the wedge carried along with the pad adds ``-v gamma`` to the
# world ``dh/dt``, and ``(v/2) gamma - v gamma = -(v/2) gamma``. ``pad_moves=True`` takes
# ``slide_speed`` as that ``v``; the shear below is written for it either way (see there).
# Before 2026-10-12 the production bush fed ``v`` as ``U``, which turned every
# converging wedge into a diverging one. The pad is open to oil at both ends, so
# ``p = 0`` there; the line problem is solved by
# :func:`mochi.common.films.solve_line_pressure` with Gumbel cavitation. Integrating
# the pressure over the pad (times ``H``) gives the **normal force** (pushing the piece
# off the vane) and the **moment** about the pad centre (the attitude-restoring moment
# for ``phi_k``):
#
#     F_n = H integral p ds,   M = H integral p * s ds.
#
# A parallel, non-approaching pad carries no hydrodynamic load (only Couette shear);
# load comes from the converging wedge (``gamma`` with sliding) or squeeze
# (``delta_dot``). See PHYSICS.md Section 4.11.


@dataclass(frozen=True, slots=True)
class SliderFilmForce:
    """Flat slider film reaction on a bush piece (SI units).

    ``normal_force_n`` pushes the piece away from the vane (restoring against the
    approach ``delta``); ``moment_nm`` is about the pad centre (restoring ``phi_k``).
    """

    normal_force_n: float
    moment_nm: float
    min_film_thickness_m: float  # of the film actually solved (floored, if a floor applies)
    # True separation before any floor; negative means the pad has closed onto the vane and
    # the asperity contact is carrying the load there.
    min_separation_m: float = 0.0
    throughflow_m3_s: float = 0.0  # pressure-driven (Poiseuille) leakage along the pad
    # Viscous drag on the piece, along the slide, signed so that it OPPOSES ``slide_speed``.
    # Couette **and** the pressure-driven (Poiseuille) part of the wall shear. The pad shears
    # the film against a stationary vane, so this is a real in-plane force on the piece and
    # not only a power term; it acts on the flat face, so it also torques the piece about
    # O_p once transferred there by the caller.
    shear_force_n: float = 0.0
    #: Viscous loss in this film, split so an A-B can see which half moved (same meaning as
    #: :class:`mochi.common.films.ArcFilmForce`).
    couette_dissipation_w: float = 0.0
    poiseuille_dissipation_w: float = 0.0
    # Solved field, populated only when ``return_field=True`` (diagnostics/export; a coupled
    # orbit evaluates this film tens of thousands of times and does not want the arrays).
    position_m: np.ndarray | None = None  # s from the flat centre (+ outer), over the pad
    film_m: np.ndarray | None = None
    pressure_pa: np.ndarray | None = None  # absolute, as the end pressures are
    #: The two halves of ``shear_force_n`` for the load ledger (frames.LoadTerm): Couette
    #: ``-H mu v int(1/h)`` (the vane takes it back) and Poiseuille ``-H int((h/2) dp/ds)`` (the
    #: vane takes it in the same direction). ``shear_force_n`` is computed as before, not as
    #: their sum, so it is unchanged to the bit.
    couette_force_n: float = 0.0
    poiseuille_force_n: float = 0.0


def flat_slider_film(
    approach_m: float,
    tilt_rad: float,
    approach_rate_m_s: float,
    tilt_rate_rad_s: float,
    slide_speed_m_s: float,
    *,
    length_m: float,
    height_m: float,
    clearance_m: float,
    viscosity_pa_s: float = LUBRICANT_VISCOSITY_PA_S,
    n_s: int = 201,
    pressure_start_pa: float = 0.0,
    pressure_end_pa: float = 0.0,
    cavitation_pressure_pa: float = 0.0,
    min_film_m: float = 0.0,
    check_physical: bool = False,
    reference_pressure_pa: float = 0.0,
    return_field: bool = False,
    pad_moves: bool = False,
    pad_centre_m: float = 0.0,
) -> SliderFilmForce:
    """Axial-uniform 1-D flat-slider film force and moment on a bush piece.

    ``approach_m`` (delta) is the pad's motion toward the vane (gap = ``c_f - delta``),
    ``tilt_rad`` (gamma) its attitude; their rates are ``approach_rate`` /
    ``tilt_rate``, and ``slide_speed`` is the sliding along the vane. ``length_m`` is
    the sliding span ``L_f`` and ``height_m`` the axial height ``H``. Returns the
    normal force (off the vane) and the moment about ``s = 0``.

    ``s`` is measured from the point where ``approach_m`` is taken; the pad covers
    ``pad_centre_m -+ length_m/2``. The bush passes the approach at the centre of the whole
    flat and ``pad_centre_m = w`` (the wetted pad is shifted toward the chamber when its crank side
    end runs dry; :func:`mochi.common.frames.wetted_pad`), so ``s``, ``position_m`` and the
    moment are all about the flat centre. ``pad_centre_m = 0`` is a pad centred on ``s = 0``.

    Which wall ``slide_speed`` belongs to decides the sign of the wedge. With
    ``pad_moves=False`` (default) it is the wall's speed past a pad at rest -- the classic
    fixed-incline slider, and what :mod:`mochi.film9.reference` passes. With ``pad_moves=True``
    it is the pad's own speed along a fixed wall -- the production bush on the vane -- and
    the wedge term changes sign (module comment above). The squeeze terms do not depend on
    it.

    **Two conventions cross this boundary, and they are not the same.** The two bush pieces
    are mirror images about the vane (the mirror is ``x -> -x``), so:

    * ``approach_m`` and its rate are **piece-local**: "toward the vane" is +x on one piece
      and -x on the other, so the caller has already applied the mirror and positive always
      means closing. ``normal_force_n`` comes back in the same convention -- positive always
      pushes off the vane -- and the caller maps it with ``cos/sin(arc_center)``.
    * ``slide_speed_m_s`` is **world**: the vane is fixed along +y and both pieces slide on
      it the same way, so this one is NOT mirrored. ``shear_force_n`` therefore comes back
      signed in the world sense too, and applying a piece-local direction to it flips the
      wrong piece.

    ``pressure_start_pa`` / ``pressure_end_pa`` are the gas pressures the pad ends
    (``s = -L_f/2`` and ``s = +L_f/2``) open to -- the local chamber and crank/bore
    pressures (absolute). They superpose the Poiseuille gas-bias field onto the
    hydrodynamic pressure (Reynolds is linear in ``p``; both default to zero). The
    pressure-driven leakage is reported in ``throughflow_m3_s``.

    ``cavitation_pressure_pa`` is the pressure below which the film cavitates, in the **same
    reference** as ``pressure_start_pa`` / ``pressure_end_pa``; the clamp is applied to
    the total
    (hydrodynamic + gas) field. The default ``0.0`` reproduces classic Gumbel
    (half-Sommerfeld) cavitation for the pure-hydrodynamic pad. When the ends are referenced
    to a pressurised ambient (e.g. the rotor-bore gas), pass the ambient's negative
    (``-p_ambient``) so the clamp sits at absolute zero rather than at the reference.

    Set ``return_field=True`` to also get the solved arrays back (``position_m``/``beta_rad``,
    ``film_m``, ``pressure_pa``) for diagnostics and export; it is off by default because a
    coupled orbit evaluates these films tens of thousands of times.
    """

    for value in (approach_m, tilt_rad, approach_rate_m_s, tilt_rate_rad_s, slide_speed_m_s):
        if not isfinite(value):
            raise ValueError("Pad state and its rates must be finite.")
    for name, value in (("length", length_m), ("height", height_m), ("clearance", clearance_m)):
        if not isfinite(value) or value <= 0.0:
            raise ValueError(f"Pad {name} must be a positive, finite length in metres.")
    if not isfinite(viscosity_pa_s) or viscosity_pa_s <= 0.0:
        raise ValueError("Viscosity must be a positive, finite value in Pa*s.")
    if n_s < 16:
        raise ValueError("The slider grid needs at least 16 points.")

    s = pad_centre_m + np.linspace(-0.5 * length_m, 0.5 * length_m, n_s)
    film = (clearance_m - approach_m) + s * tilt_rad
    separation = float(np.min(film))
    if min_film_m > 0.0:
        # Point-wise, so the pad's geometry is untouched wherever it is still open and the
        # asperity contact can be evaluated from the same approach/tilt over the same pad.
        film = np.maximum(film, min_film_m)
    elif separation <= 0.0:
        raise ValueError("Pad approach/tilt closes the film (metal contact).")

    # Same finite-volume split as the arc: wedge as a difference of face films (exactly
    # (U/2) gamma while h is linear and open; it differs only where the floor bites), squeeze
    # (-delta_dot + s gamma_dot) at the node.
    d_s = length_m / (n_s - 1)
    film_hi = (clearance_m - approach_m) + (s + 0.5 * d_s) * tilt_rad
    film_lo = (clearance_m - approach_m) + (s - 0.5 * d_s) * tilt_rad
    if min_film_m > 0.0:
        film_hi = np.maximum(film_hi, min_film_m)
        film_lo = np.maximum(film_lo, min_film_m)
    wall_speed = -slide_speed_m_s if pad_moves else slide_speed_m_s  # past the pad, pad frame
    source = 0.5 * wall_speed * (film_hi - film_lo) / d_s - approach_rate_m_s + s * tilt_rate_rad_s
    line_source = 12.0 * viscosity_pa_s * source

    gas_present = pressure_start_pa != 0.0 or pressure_end_pa != 0.0
    # Reynolds is linear in p, so the hydrodynamic field is solved UNCLAMPED and the gas
    # bias superposed; cavitation is then applied to the **total**, which is where the
    # physical constraint lives (a sub-cavitation total cannot exist, whatever its parts
    # are). Clamping only the hydrodynamic part -- or skipping the clamp because gas is
    # present -- lets a reciprocating pad keep a huge unphysical suction lobe on the
    # diverging half-stroke and slams it into contact.
    pressure = solve_line_pressure(film, line_source, d_s, cavitation=False)

    throughflow = 0.0
    if gas_present:
        gas = poiseuille_bias_pressure(film, d_s, pressure_start_pa, pressure_end_pa)
        pressure = pressure + gas  # superposition (Reynolds linear in p)
        inv_h3_integral = float(np.trapezoid(film**-3.0, dx=d_s))
        throughflow = (
            height_m
            * (pressure_start_pa - pressure_end_pa)
            / (12.0 * viscosity_pa_s * inv_h3_integral)
        )
    np.maximum(pressure, cavitation_pressure_pa, out=pressure)
    if check_physical:
        check_film_positive(film, label="slider film")
        check_pressure_field(
            pressure, reference_pressure_pa=reference_pressure_pa, label="slider film"
        )

    normal_force = height_m * float(np.trapezoid(pressure, dx=d_s))
    moment = height_m * float(np.trapezoid(pressure * s, dx=d_s))
    # Wall shear over the pad, integrated rather than evaluated at one thickness: the pad is
    # wedge-shaped and 1/h is where the shear lives, so a mean or minimum film misstates it.
    # Negative sign: the drag opposes the slide.
    #
    # The pad is the MOVING wall here -- it slides at v along a vane fixed in the cylinder --
    # so the traction ON the pad is -mu v/h - (h/2) dp/ds: tau_xy at the moving wall is
    # mu v/h + (h/2) dp/ds and the pad's normal points into the gap from the other side.
    # The pressure-driven half is -(h/2) dp/ds on either wall; only the Couette half
    # depends on which wall moves (the curved piece, the stationary wall, gets +mu U/h).
    # This is the force on the MOVING wall, so with ``pad_moves=False`` (pad at rest) it is
    # the runner's, not the pad's.
    poiseuille_traction, poiseuille_dissipation = poiseuille_shear_and_dissipation(
        film, pressure, d_s, viscosity_pa_s
    )
    inverse_film_integral = float(np.trapezoid(1.0 / film, dx=d_s))
    shear_force = -height_m * (
        viscosity_pa_s * slide_speed_m_s * inverse_film_integral
        + float(np.trapezoid(poiseuille_traction, dx=d_s))
    )
    # Loss, from the same quadrature the force uses so the two cannot drift apart.
    couette_dissipation = viscosity_pa_s * slide_speed_m_s**2 * height_m * inverse_film_integral
    return SliderFilmForce(
        normal_force_n=normal_force,
        moment_nm=moment,
        shear_force_n=shear_force,
        couette_dissipation_w=couette_dissipation,
        poiseuille_dissipation_w=height_m * poiseuille_dissipation,
        min_film_thickness_m=float(np.min(film)),
        min_separation_m=separation,
        throughflow_m3_s=throughflow,
        position_m=s if return_field else None,
        film_m=film if return_field else None,
        pressure_pa=pressure if return_field else None,
        couette_force_n=-height_m * (viscosity_pa_s * slide_speed_m_s * inverse_film_integral),
        poiseuille_force_n=-height_m * float(np.trapezoid(poiseuille_traction, dx=d_s)),
    )
