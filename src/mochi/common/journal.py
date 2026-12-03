"""Crank-pin journal: geometry and friction, Ocvirk film, rotor-only dynamics.

One file per component (2026-10-04). Merged from: ``journal_bearing``, ``ocvirk_bearing``,
``rotor_dynamics``.
Each section below starts with that module's original documentation.
"""

from __future__ import annotations

from dataclasses import dataclass
from math import atan2, cos, hypot, inf, isfinite, pi, sin, sqrt

import numpy as np
from scipy.integrate import solve_ivp

from mochi.common import frames, inputs
from mochi.common.chamber import (
    FULL_TURN_RAD,
    RECESS_PRESSURE_PA,
    CycleTrace,
    build_cycle_trace,
    seal_over_half_angle_rad,
    true_gas_load,
)
from mochi.common.films import LUBRICANT_VISCOSITY_PA_S
from mochi.common.geometry import RotaryGeometry, prescribed_state

#: Gas-load arguments of the stand-alone rotor models here (no bush film): the groove arc's
#: wetted lands carry the linear crank side -> chamber profile (mochi.common.chamber.groove_arc_gas_load).
_STANDALONE_GAS = {"recess_pressure_pa": RECESS_PRESSURE_PA, "land_mode": "linear"}

# ================================================================================================
# journal_bearing -- Crank-pin journal bearing friction (Petroff hydrodynamic model).
# ================================================================================================
# The crank eccentric journal carries the rotor reaction ``R_j`` (Section 4.6, peak
# ~3.3 kN) and is the dominant mechanical loss. This adds its friction torque to
# the drive torque using Petroff's concentric full-film law with the same POE VG68
# oil as the swing-bush film (Section 3.6). See PHYSICS.md Section 4.7.
#
# The oil is sheared at the **relative** angular speed between the crank pin
# (rotating clockwise at the shaft speed) and the rotor bore (counter-clockwise spin
# ``omega_rotor = omega * dphi/dtheta``). The two spins add, so
# ``omega_rel = omega * (1 + dphi/dtheta)`` (2026-10-08; before, ``1 - dphi/dtheta``).
# The rotor only swings ``+/-10.37`` deg, so this stays near the shaft speed
# (150-225 rad/s at 1800 rpm).
#
# Petroff's law (concentric journal, full film, load-independent):
#
#     T_j = 2 pi mu |omega_rel| r_j**3 L_j / c_j,
#
# with ``r_j`` the journal radius, ``L_j`` its length, ``c_j`` the radial
# clearance, ``mu`` the oil viscosity. The dissipation is ``P_j = T_j |omega_rel|``;
# referred to the shaft it adds ``P_j / omega`` to the drive torque. The Sommerfeld
# number is reported as a validity indicator (Petroff is the concentric
# ``S -> infinity`` limit; the torque itself does not depend on the load).
#
# The journal radius and length are taken from the CAD model (``r_j = 14.2 mm``,
# ``L_j = 21 mm``); the radial clearance is **not** drawn (the CAD shows a nominal
# full-contact fit), so it stays an assumed ``15 micron`` oil-film value, exposed
# for the caller to override. The radius clears the swing-bush groove,
# ``r_j < cutout_offset - cutout_radius = 17 mm``.

# Crank-pin journal geometry. Radius and length are from the CAD model; they
# clear the swing-bush groove (cutout_offset - cutout_radius = 25 - 8 = 17 mm).
# Revised 2026-10-01 from the design drawing: pin diameter 28.236 mm (was 28.4) and
# radial clearance 11 um (was an assumed 15 um).
# Values: inputs/geometry.toml [journal].
_JOURNAL = inputs.current().geometry.journal
JOURNAL_RADIUS_M = 0.5 * _JOURNAL.diameter_m
JOURNAL_LENGTH_M = _JOURNAL.length_m
JOURNAL_CLEARANCE_M = _JOURNAL.clearance_m

# Crank-angle step for the central-difference rotor spin rate.
_SPIN_STEP_RAD = 1.0e-5


@dataclass(frozen=True, slots=True)
class JournalFriction:
    """Crank-pin journal friction at one crank angle (SI units)."""

    crank_angle_rad: float
    relative_speed_rad_s: float
    friction_torque_nm: float
    friction_power_w: float
    sommerfeld_number: float


def journal_relative_speed_rad_s(geometry: RotaryGeometry, crank_angle_rad: float) -> float:
    """Relative sliding speed at the crank-pin/rotor journal, ``omega*(1 + dphi/dtheta)``.

    Sign conventions: the crank angle ``theta`` advances **clockwise** (``O_c = e(sin,
    cos)``) while the rotor orientation ``phi`` is counter-clockwise (``atan2``). In the
    counter-clockwise sense the pin spins at ``-omega`` and the bore at ``+phi_dot =
    omega dphi/dtheta``, so the oil shears at ``|-omega - phi_dot| = omega (1 +
    dphi/dtheta)`` (the shaft speed dominates, so the bracket stays positive). Before
    2026-10-08 this returned ``omega (1 - dphi/dtheta)``, treating the rotor spin as if it
    were in the shaft's sense -- the same range of values, shifted by 180 deg in crank angle.
    ``dphi/dtheta`` is the central difference of the rotor orientation (the +/-10.37 deg
    swing).
    """

    def orientation(angle: float) -> float:
        return prescribed_state(geometry, angle).rotor_orientation_rad

    d_orientation = (
        orientation(crank_angle_rad + _SPIN_STEP_RAD)
        - orientation(crank_angle_rad - _SPIN_STEP_RAD)
    ) / (2.0 * _SPIN_STEP_RAD)
    return geometry.angular_speed_rad_s * (1.0 + d_orientation)


def petroff_friction(
    geometry: RotaryGeometry,
    crank_angle_rad: float,
    *,
    load_n: float | None = None,
    viscosity_pa_s: float = LUBRICANT_VISCOSITY_PA_S,
    radius_m: float = JOURNAL_RADIUS_M,
    length_m: float = JOURNAL_LENGTH_M,
    clearance_m: float = JOURNAL_CLEARANCE_M,
) -> JournalFriction:
    """Return the Petroff journal friction torque, power, and Sommerfeld number.

    ``T_j = 2 pi mu |omega_rel| r**3 L / c`` (concentric, load-independent) and
    ``P_j = T_j |omega_rel|``. If ``load_n`` (the journal reaction magnitude
    ``|R_j|``) is given, the Sommerfeld number ``S = (mu N / P)(r/c)**2`` is
    returned with ``N = |omega_rel| / (2 pi)`` and projected pressure
    ``P = load / (2 r L)``; otherwise it is ``inf`` (no load, concentric limit).
    """

    if not isfinite(crank_angle_rad):
        raise ValueError("Crank angle must be finite.")
    if not isfinite(viscosity_pa_s) or viscosity_pa_s <= 0.0:
        raise ValueError("Viscosity must be a positive, finite value in Pa*s.")
    for name, value in (("radius", radius_m), ("length", length_m), ("clearance", clearance_m)):
        if not isfinite(value) or value <= 0.0:
            raise ValueError(f"Journal {name} must be a positive, finite length in metres.")
    geometry.validate()

    relative_speed = journal_relative_speed_rad_s(geometry, crank_angle_rad)
    speed = abs(relative_speed)
    torque = 2.0 * pi * viscosity_pa_s * speed * radius_m**3 * length_m / clearance_m
    power = torque * speed

    sommerfeld = inf
    if load_n is not None:
        if not isfinite(load_n) or load_n < 0.0:
            raise ValueError("Journal load must be a non-negative, finite force in newtons.")
        if load_n > 0.0:
            revolutions_per_s = speed / (2.0 * pi)
            projected_pressure = load_n / (2.0 * radius_m * length_m)
            sommerfeld = (
                viscosity_pa_s
                * revolutions_per_s
                / projected_pressure
                * (radius_m / clearance_m) ** 2
            )

    return JournalFriction(
        crank_angle_rad=crank_angle_rad,
        relative_speed_rad_s=relative_speed,
        friction_torque_nm=torque,
        friction_power_w=power,
        sommerfeld_number=sommerfeld,
    )


# ================================================================================================
# ocvirk_bearing -- Short-bearing (Ocvirk) crank-pin journal force -- eccentricity-coupled film.
# ================================================================================================
# Section 4.7 models the crank-pin journal friction with **Petroff's concentric
# law**, which is load-*independent* and, at the peak reaction (Sommerfeld
# ``S ~ 0.07``, a heavily loaded bearing running well off centre), *underestimates*
# the friction. This rung lifts the concentric assumption to the **short-bearing
# (Ocvirk) hydrodynamic film**: a closed-form oil-film force that depends on the
# journal eccentricity ratio ``epsilon = e / c_j`` (0 = centred, 1 = metal contact),
# its rate ``epsilon_dot``, and the film **entrainment speed** -- with no lubrication
# PDE solved (that is the later L2 Reynolds rung).
#
# The same force law serves two uses. ``eccentricity_cycle`` is **quasi-static**: it finds
# ``epsilon(theta)`` from a *steady force balance* at each crank angle (``epsilon_dot =
# 0``, no whirl). The dynamic models -- ``integrate_rotor_orbit`` here and the production
# ``mochi.film9.dynamics.integrate_rotor_bush_orbit`` -- integrate the journal velocity as a state
# and pass it through ``_film_force_on_rotor``, so the squeeze ``epsilon_dot`` and the
# whirl ``chi_dot`` of the line of centres are live there. See PHYSICS.md 4.9, 4.13, 4.14.
#
# **Derivation (short bearing / Ocvirk, pi-film).** With ``beta`` measured
# circumferentially from the point of maximum film thickness, the film is
# ``h = c(1 + epsilon cos beta)``. The short-bearing approximation keeps only the
# **axial** pressure-flow term of the Reynolds equation (valid for ``L/D <~ 0.5``;
# here ``L_j/2 r_j = 0.74`` -- an order-of-magnitude, not asymptotic, application),
# so the pressure integrates in closed form,
#
#     p(beta, y) = (6 mu / c^2) (y^2 - L^2/4) (epsilon_dot cos beta - epsilon Omega
#                  sin beta) / (1 + epsilon cos beta)^3,
#
# with ``Omega = (omega_j + omega_b)/2 - chi_dot`` the entrainment (mean surface)
# speed less the whirl ``chi_dot`` of the line of centres (code: ``attitude_rate``).
# Integrating the pressure over the journal with the **pi-film (Gumbel/half-Sommerfeld)**
# cavitation boundary gives the closed-form force, resolved into a component along the
# line of centres (``F_e``, the load-supporting direction toward maximum film) and
# perpendicular to it (``F_t``):
#
#     F_e = (mu r L^3 / c^2) [ epsilon_dot * P - epsilon Omega * Q ],
#     F_t = (mu r L^3 / c^2) [ epsilon_dot * Q - epsilon Omega * S ],
#
#     P = pi (1 + 2 eps^2) / (2 (1 - eps^2)^{5/2}),
#     Q = -2 eps / (1 - eps^2)^2,
#     S = pi / (2 (1 - eps^2)^{3/2}).
#
# For **pure rotation** (``epsilon_dot = 0``) this reduces to the textbook Ocvirk
# load capacity ``|W| = (mu Omega r L^3 / c^2) * eps sqrt(16 eps^2 + pi^2(1-eps^2)) /
# (2(1-eps^2)^2)`` (with ``Omega = omega/2`` for a fixed sleeve this is the familiar
# ``mu omega r L^3 / (4 c^2) * ...``) and the attitude angle
# ``tan(psi_j) = pi sqrt(1-eps^2) / (4 eps)`` (load line to line of centres; not a body
# attitude -- docs/notation.md).
#
# **Crank-pin kinematics.** The journal (crank pin) turns clockwise at the shaft speed
# ``omega``; the sleeve (rotor bore) turns counter-clockwise at ``omega dphi/dtheta``.
# The **entrainment** speed is their mean, clockwise, of magnitude
# ``|Omega| = omega (1 - dphi/dtheta)/2 = omega - |omega_rel|/2`` (``omega/2`` when the
# rotor does not spin; dynamic callers pass ``-|Omega|``), while the **shear/friction**
# is driven by the *relative* speed ``omega_rel = omega(1 + dphi/dtheta)`` -- the same
# speed the Petroff model uses.
#
# **Eccentric friction.** The Couette shear over the eccentric film integrates to
# ``T_f = 2 pi mu |omega_rel| r^3 L / (c sqrt(1 - eps^2))`` = Petroff's torque
# divided by ``sqrt(1 - eps^2)`` -- so as ``eps -> 0`` it **recovers Petroff exactly**
# (the reduction check of the validation ladder), and at the peak load it is larger,
# capturing what the concentric model misses. The pressure-flow shear term is
# second order and omitted at this (L1) fidelity.
#
# Geometry and lubricant are shared with Section 4.7 (drawing, 2026-10-01: ``r_j =
# 14.118`` mm, ``L_j = 21`` mm, ``c_j = 11`` micron; POE VG68 ``mu = 0.010`` Pa*s).
# ``L_j / 2 r_j = 0.74`` is beyond the formal short-bearing range ``L/D <~ 0.5``.

# Largest eccentricity ratio the equilibrium solver will report; ``eps -> 1`` is
# metal-to-metal contact (zero film), so a load the film cannot support at any
# eps < 1 is clamped here and flagged by a near-zero minimum film thickness.
_OCVIRK_MAX_ECCENTRICITY_RATIO = 1.0 - 1.0e-9


@dataclass(frozen=True, slots=True)
class OcvirkForce:
    """Short-bearing oil-film force at one journal state (SI units).

    ``radial_force_n`` (``F_e``) is along the line of centres toward *maximum* film
    thickness (the load-supporting direction); ``tangential_force_n`` (``F_t``) is
    perpendicular. ``attitude_angle_rad`` is the angle from the load line to the
    line of centres.
    """

    eccentricity_ratio: float
    eccentricity_rate_per_s: float
    entrainment_speed_rad_s: float
    radial_force_n: float
    tangential_force_n: float
    magnitude_n: float
    attitude_angle_rad: float
    min_film_thickness_m: float


def _check_dimensions(radius_m: float, length_m: float, clearance_m: float) -> None:
    for name, value in (("radius", radius_m), ("length", length_m), ("clearance", clearance_m)):
        if not isfinite(value) or value <= 0.0:
            raise ValueError(f"Journal {name} must be a positive, finite length in metres.")


def _film_integrals(eccentricity_ratio: float) -> tuple[float, float, float]:
    """The three pi-film Sommerfeld integrals ``P, Q, S`` at this eccentricity."""

    one_minus = 1.0 - eccentricity_ratio * eccentricity_ratio
    p_int = pi * (1.0 + 2.0 * eccentricity_ratio**2) / (2.0 * one_minus**2.5)
    q_int = -2.0 * eccentricity_ratio / one_minus**2
    s_int = pi / (2.0 * one_minus**1.5)
    return p_int, q_int, s_int


# Below this eccentricity ratio the closed-form moments (which divide by eps^2) lose
# digits; there the first-order expansion of 1/h^3 is used (both sides agree to ~1e-8).
_PI_FILM_CONCENTRIC_EPS = 1.0e-4


def _pi_film_integrals(
    eccentricity_ratio: float, eccentricity_rate_per_s: float, wedge_speed_rad_s: float
) -> tuple[float, float]:
    """Force integrals over the half of the journal where the film pressure is positive.

    The short-bearing pressure is ``p ~ -N(beta) / h^3`` (the axial factor is negative), with
    ``N = eps_dot cos(beta) - eps W sin(beta) = R cos(beta + delta)``, ``R = hypot(eps_dot,
    eps W)``, ``delta = atan2(eps W, eps_dot)``. So the positive (uncavitated) half is exactly
    ``beta in [pi/2 - delta, 3 pi/2 - delta]`` and its edges are where ``p = 0``: the
    Gumbel (pi-film) cut found analytically, no grid. Returns ``(I_e, I_t)`` =
    ``int N cos(beta) / h^3`` and ``int N sin(beta) / h^3`` over that half, so
    ``F_e = mu r L^3 / c^2 * I_e`` and ``F_t = mu r L^3 / c^2 * I_t``.

    Before 2026-10-09 the half was fixed at ``[0, pi]`` (the ``P, Q, S`` of
    :func:`_film_integrals`), which is the positive half only for ``eps_dot = 0`` and
    ``W > 0``: a reversed wedge then flipped the load-carrying radial force, and squeeze
    integrated a negative-pressure quarter while dropping a positive one.

    The moments ``int cos^2/h^3``, ``int sin^2/h^3``, ``int sin cos/h^3`` reduce to
    ``J_n = int dbeta / h^n`` (``n = 1, 2, 3``): ``J_1`` in its continuous form and
    ``J_{n+1} = [eps sin/h^n + (n - 1) J_{n-1} - (2n - 1) J_n] / (n (eps^2 - 1))``.
    """

    eps = eccentricity_ratio
    eps_dot = eccentricity_rate_per_s
    wedge = eps * wedge_speed_rad_s
    if eps_dot == 0.0 and wedge == 0.0:
        return 0.0, 0.0
    start = 0.5 * pi - atan2(wedge, eps_dot)
    end = start + pi
    if eps < _PI_FILM_CONCENTRIC_EPS:
        # 1/h^3 = 1 - 3 eps cos + O(eps^2), integrated over the half turn [start, start + pi]
        # (the cubes are the antiderivatives evaluated across it).
        s0, c0 = sin(start), cos(start)
        cos2 = 0.5 * pi + 6.0 * eps * (s0 - s0**3 / 3.0)
        sin2 = 0.5 * pi + 2.0 * eps * s0**3
        sin_cos = -2.0 * eps * c0**3
        return eps_dot * cos2 - wedge * sin_cos, eps_dot * sin_cos - wedge * sin2

    root = sqrt(1.0 - eps * eps)

    def moments(beta: float) -> tuple[float, float, float]:
        cos_b, sin_b = cos(beta), sin(beta)
        film = 1.0 + eps * cos_b
        j1 = (beta - 2.0 * atan2(eps * sin_b, 1.0 + root + eps * cos_b)) / root
        j2 = (eps * sin_b / film - j1) / (eps * eps - 1.0)
        j3 = (eps * sin_b / film**2 + j1 - 3.0 * j2) / (2.0 * (eps * eps - 1.0))
        cos2 = (j1 - 2.0 * j2 + j3) / (eps * eps)
        sin_cos = (1.0 / film - 0.5 / film**2) / (eps * eps)
        return cos2, j3 - cos2, sin_cos

    (c_hi, s_hi, sc_hi), (c_lo, s_lo, sc_lo) = moments(end), moments(start)
    cos2, sin2, sin_cos = c_hi - c_lo, s_hi - s_lo, sc_hi - sc_lo
    return eps_dot * cos2 - wedge * sin_cos, eps_dot * sin_cos - wedge * sin2


def crank_pin_entrainment_speed_rad_s(geometry: RotaryGeometry, crank_angle_rad: float) -> float:
    """Film entrainment (mean surface) speed at the crank-pin journal, as a **magnitude**.

    ``|Omega| = |omega_journal + omega_sleeve|/2 = |-omega + phi_dot|/2 = omega - |omega_rel|/2``
    with ``omega_rel = omega(1 + dphi/dtheta)`` the shear speed: the pin turns clockwise,
    the rotor bore counter-clockwise at ``phi_dot``, so the mean surface speed is
    ``omega(1 - dphi/dtheta)/2``, clockwise. It reduces to ``omega/2`` when the rotor does
    not spin. Callers that need a direction (the dynamic Ocvirk force, which works
    counter-clockwise-positive) must pass ``-|Omega|``.
    """

    shaft_speed = geometry.angular_speed_rad_s
    relative_speed = journal_relative_speed_rad_s(geometry, crank_angle_rad)
    return shaft_speed - 0.5 * abs(relative_speed)


def short_bearing_force(
    eccentricity_ratio: float,
    entrainment_speed_rad_s: float,
    *,
    eccentricity_rate_per_s: float = 0.0,
    viscosity_pa_s: float = LUBRICANT_VISCOSITY_PA_S,
    radius_m: float = JOURNAL_RADIUS_M,
    length_m: float = JOURNAL_LENGTH_M,
    clearance_m: float = JOURNAL_CLEARANCE_M,
) -> OcvirkForce:
    """Closed-form Ocvirk short-bearing film force at one journal state.

    ``eccentricity_ratio`` is ``e/c`` in ``[0, 1)``; ``entrainment_speed_rad_s`` is
    ``Omega`` (see :func:`crank_pin_entrainment_speed_rad_s`), signed counter-clockwise
    positive and already net of any whirl; ``eccentricity_rate_per_s`` is ``d eps/dt``
    (the squeeze term, 0 for a steady eccentricity). The pi-film is cut where the pressure
    actually changes sign (:func:`_pi_film_integrals`), so a reversed wedge and squeeze are
    both handled; for ``eps_dot = 0`` and ``Omega > 0`` this is the textbook ``P, Q, S``
    result. Returns the radial/tangential components, magnitude, attitude angle, and
    minimum film thickness.
    """

    if not (isfinite(eccentricity_ratio) and 0.0 <= eccentricity_ratio < 1.0):
        raise ValueError("Eccentricity ratio must be finite and in [0, 1).")
    if not isfinite(entrainment_speed_rad_s):
        raise ValueError("Entrainment speed must be finite.")
    if not isfinite(eccentricity_rate_per_s):
        raise ValueError("Eccentricity rate must be finite.")
    if not isfinite(viscosity_pa_s) or viscosity_pa_s <= 0.0:
        raise ValueError("Viscosity must be a positive, finite value in Pa*s.")
    _check_dimensions(radius_m, length_m, clearance_m)

    prefactor = viscosity_pa_s * radius_m * length_m**3 / clearance_m**2
    radial_integral, tangential_integral = _pi_film_integrals(
        eccentricity_ratio, eccentricity_rate_per_s, entrainment_speed_rad_s
    )
    radial = prefactor * radial_integral
    tangential = prefactor * tangential_integral
    return OcvirkForce(
        eccentricity_ratio=eccentricity_ratio,
        eccentricity_rate_per_s=eccentricity_rate_per_s,
        entrainment_speed_rad_s=entrainment_speed_rad_s,
        radial_force_n=radial,
        tangential_force_n=tangential,
        magnitude_n=hypot(radial, tangential),
        attitude_angle_rad=atan2(tangential, radial),
        min_film_thickness_m=clearance_m * (1.0 - eccentricity_ratio),
    )


def static_load_capacity_n(
    eccentricity_ratio: float,
    entrainment_speed_rad_s: float,
    *,
    viscosity_pa_s: float = LUBRICANT_VISCOSITY_PA_S,
    radius_m: float = JOURNAL_RADIUS_M,
    length_m: float = JOURNAL_LENGTH_M,
    clearance_m: float = JOURNAL_CLEARANCE_M,
) -> float:
    """Steady (``eps_dot = 0``) load the short-bearing film supports at this ``eps``.

    Monotonic in ``eccentricity_ratio`` (0 at centre, diverging as ``eps -> 1``),
    so it inverts uniquely for the running eccentricity of a given load.
    """

    return short_bearing_force(
        eccentricity_ratio,
        entrainment_speed_rad_s,
        viscosity_pa_s=viscosity_pa_s,
        radius_m=radius_m,
        length_m=length_m,
        clearance_m=clearance_m,
    ).magnitude_n


def equilibrium_eccentricity_ratio(
    load_n: float,
    entrainment_speed_rad_s: float,
    *,
    viscosity_pa_s: float = LUBRICANT_VISCOSITY_PA_S,
    radius_m: float = JOURNAL_RADIUS_M,
    length_m: float = JOURNAL_LENGTH_M,
    clearance_m: float = JOURNAL_CLEARANCE_M,
    tolerance: float = 1.0e-10,
    iterations: int = 100,
) -> float:
    """Eccentricity ratio at which the film supports ``load_n`` under pure rotation.

    Inverts :func:`static_load_capacity_n` by bisection (it is monotonic in ``eps``).
    A load larger than the film can carry for any ``eps < 1`` is clamped to
    :data:`_OCVIRK_MAX_ECCENTRICITY_RATIO` (metal contact); zero/negative load gives 0.
    """

    if not (isfinite(load_n) and load_n >= 0.0):
        raise ValueError("Journal load must be a non-negative, finite force in newtons.")
    if not isfinite(entrainment_speed_rad_s):
        raise ValueError("Entrainment speed must be finite.")
    _check_dimensions(radius_m, length_m, clearance_m)
    if load_n == 0.0 or entrainment_speed_rad_s == 0.0:
        return 0.0

    def capacity(eps: float) -> float:
        return static_load_capacity_n(
            eps,
            entrainment_speed_rad_s,
            viscosity_pa_s=viscosity_pa_s,
            radius_m=radius_m,
            length_m=length_m,
            clearance_m=clearance_m,
        )

    if capacity(_OCVIRK_MAX_ECCENTRICITY_RATIO) < load_n:
        return _OCVIRK_MAX_ECCENTRICITY_RATIO

    low, high = 0.0, _OCVIRK_MAX_ECCENTRICITY_RATIO
    for _ in range(iterations):
        if high - low < tolerance:
            break
        mid = 0.5 * (low + high)
        if capacity(mid) < load_n:
            low = mid
        else:
            high = mid
    return 0.5 * (low + high)


def eccentric_friction_torque_nm(
    eccentricity_ratio: float,
    relative_speed_rad_s: float,
    *,
    viscosity_pa_s: float = LUBRICANT_VISCOSITY_PA_S,
    radius_m: float = JOURNAL_RADIUS_M,
    length_m: float = JOURNAL_LENGTH_M,
    clearance_m: float = JOURNAL_CLEARANCE_M,
) -> float:
    """Couette friction torque over the eccentric film, ``T_petroff / sqrt(1-eps^2)``.

    Reduces to the Section 4.7 Petroff torque as ``eps -> 0`` and grows with
    eccentricity. The pressure-flow shear contribution is second order (omitted).
    """

    if not (isfinite(eccentricity_ratio) and 0.0 <= eccentricity_ratio < 1.0):
        raise ValueError("Eccentricity ratio must be finite and in [0, 1).")
    if not isfinite(relative_speed_rad_s):
        raise ValueError("Relative speed must be finite.")
    if not isfinite(viscosity_pa_s) or viscosity_pa_s <= 0.0:
        raise ValueError("Viscosity must be a positive, finite value in Pa*s.")
    _check_dimensions(radius_m, length_m, clearance_m)

    petroff = (
        2.0 * pi * viscosity_pa_s * abs(relative_speed_rad_s) * radius_m**3 * length_m / clearance_m
    )
    return petroff / sqrt(1.0 - eccentricity_ratio * eccentricity_ratio)


@dataclass(frozen=True, slots=True)
class EccentricityCycle:
    """Journal eccentricity, film thickness, and friction over one revolution (SI)."""

    crank_angle_rad: tuple[float, ...]
    load_n: tuple[float, ...]
    entrainment_speed_rad_s: tuple[float, ...]
    relative_speed_rad_s: tuple[float, ...]
    eccentricity_ratio: tuple[float, ...]
    min_film_thickness_m: tuple[float, ...]
    friction_torque_nm: tuple[float, ...]
    friction_power_w: tuple[float, ...]
    peak_eccentricity_ratio: float
    minimum_film_thickness_m: float
    mean_friction_power_w: float
    petroff_mean_friction_power_w: float
    frequency_hz: float
    samples: int


def eccentricity_cycle(
    geometry: RotaryGeometry,
    *,
    samples: int = 360,
    trace: CycleTrace | None = None,
    viscosity_pa_s: float = LUBRICANT_VISCOSITY_PA_S,
    radius_m: float = JOURNAL_RADIUS_M,
    length_m: float = JOURNAL_LENGTH_M,
    clearance_m: float = JOURNAL_CLEARANCE_M,
) -> EccentricityCycle:
    """Trace the running eccentricity, minimum film, and eccentric friction.

    At each crank angle in the separated range ``[alpha, 2*pi - alpha]`` (outside
    seal-over, as in :func:`mochi.common.chamber.peak_rotor_force_n`), the film is
    balanced against the true gas reaction ``|R_j(theta)|`` (Section 4.6) at the
    crank-pin entrainment speed to find the eccentricity ratio ``eps(theta)``, the
    minimum film ``c(1-eps)``, and the eccentric Couette friction. The mean
    friction power is reported alongside the Section 4.7 Petroff mean for the
    concentric-vs-eccentric comparison.
    """

    geometry.validate()
    if samples < 8:
        raise ValueError("The eccentricity sweep needs at least eight samples.")
    _check_dimensions(radius_m, length_m, clearance_m)

    trace = build_cycle_trace(geometry) if trace is None else trace
    half_angle = seal_over_half_angle_rad(geometry)
    span = FULL_TURN_RAD - 2.0 * half_angle

    angles: list[float] = []
    loads: list[float] = []
    entrainments: list[float] = []
    relatives: list[float] = []
    eccentricities: list[float] = []
    films: list[float] = []
    torques: list[float] = []
    powers: list[float] = []
    petroff_powers: list[float] = []
    for index in range(samples + 1):
        angle = half_angle + span * index / samples
        load = true_gas_load(geometry, angle, trace=trace, **_STANDALONE_GAS).rotor_force_mag_n
        entrainment = crank_pin_entrainment_speed_rad_s(geometry, angle)
        relative = journal_relative_speed_rad_s(geometry, angle)
        eccentricity = equilibrium_eccentricity_ratio(
            load,
            entrainment,
            viscosity_pa_s=viscosity_pa_s,
            radius_m=radius_m,
            length_m=length_m,
            clearance_m=clearance_m,
        )
        torque = eccentric_friction_torque_nm(
            eccentricity,
            relative,
            viscosity_pa_s=viscosity_pa_s,
            radius_m=radius_m,
            length_m=length_m,
            clearance_m=clearance_m,
        )
        petroff_torque = eccentric_friction_torque_nm(
            0.0,
            relative,
            viscosity_pa_s=viscosity_pa_s,
            radius_m=radius_m,
            length_m=length_m,
            clearance_m=clearance_m,
        )
        angles.append(angle)
        loads.append(load)
        entrainments.append(entrainment)
        relatives.append(relative)
        eccentricities.append(eccentricity)
        films.append(clearance_m * (1.0 - eccentricity))
        torques.append(torque)
        powers.append(torque * abs(relative))
        petroff_powers.append(petroff_torque * abs(relative))

    mean_power = _trapezoid_mean(angles, powers)
    petroff_mean_power = _trapezoid_mean(angles, petroff_powers)
    return EccentricityCycle(
        crank_angle_rad=tuple(angles),
        load_n=tuple(loads),
        entrainment_speed_rad_s=tuple(entrainments),
        relative_speed_rad_s=tuple(relatives),
        eccentricity_ratio=tuple(eccentricities),
        min_film_thickness_m=tuple(films),
        friction_torque_nm=tuple(torques),
        friction_power_w=tuple(powers),
        peak_eccentricity_ratio=max(eccentricities),
        minimum_film_thickness_m=min(films),
        mean_friction_power_w=mean_power,
        petroff_mean_friction_power_w=petroff_mean_power,
        frequency_hz=geometry.frequency_hz,
        samples=samples,
    )


def _trapezoid_mean(angles: list[float], values: list[float]) -> float:
    """Trapezoidal average of ``values`` over the sampled ``angles`` span."""

    total = 0.0
    for index in range(len(angles) - 1):
        step = angles[index + 1] - angles[index]
        total += 0.5 * (values[index] + values[index + 1]) * step
    return total / (angles[-1] - angles[0])


# ================================================================================================
# rotor_dynamics -- Rotor lateral equation of motion and its time integration (D2 dynamics).
# ================================================================================================
# The project's **first real mechanical time integration**: the rotor bore no longer
# sits exactly on the prescribed crank pin but moves within the crank-pin journal
# clearance under gas load, oil-film reaction, and its own inertia. At constant drive
# speed ``omega`` the state is the **bearing eccentricity** vector (Section 4.10)
#
#     e = O_b - O_c = (e_x, e_y),   |e| <= c_j,
#
# the rotor-bore centre relative to the prescribed crank pin ``O_c(theta) =
# e_throw (sin theta, cos theta)``, ``theta = omega t``. With the rotor mass ``m_r``
# the absolute rotor centre is ``O_b = O_c + e`` and Newton's second law gives
#
#     m_r ( e'' - omega^2 O_c ) = F_gas(theta) + F_film(e, e'),
#
# i.e. ``m_r e'' = F_gas + F_film + m_r omega^2 O_c`` -- the last term is the orbital
# **centrifugal load** ``m_r e_throw omega^2`` the quasi-static model dropped (Section
# 4.8). ``F_gas(theta)`` is the chamber-side opening-aware gas force (Section 4.5); ``F_film`` is
# the Ocvirk short-bearing reaction (Section 4.9) evaluated at the instantaneous
# eccentricity and its rate -- so the squeeze term ``eps_dot`` is now **driven live**.
#
# **Stiffness and the squeeze-film lag.** The squeeze film is strongly damping and
# stiff, so the system is integrated with an implicit method (``scipy.integrate.
# solve_ivp``, BDF). The centrifugal (inertia) load ``m_r e_throw omega^2 ~ 44 N`` is
# only ~2 % of the ~2.5 kN gas reaction, so inertia is a small correction. The
# **dominant dynamic effect is the squeeze-film lag**: the film's finite squeeze
# response has a time constant that is a fixed fraction of the cycle (``tau/T ~ 0.26``,
# independent of speed, mass, and clearance -- a geometric function of eccentricity),
# so the rotor cannot follow the fast quasi-static swing. It **attenuates and
# phase-lags** it -- peak eccentricity ~0.50 (vs the quasi-static ~0.71) and a larger
# minimum film (~7.4 vs ~4.4 um). **Reduction check:** under a constant (frozen) load
# the orbit relaxes exactly to the Section 4.9 quasi-static equilibrium; the
# operating-speed deviation is the genuine squeeze-film effect, so the quasi-static
# model **overestimates** the peak eccentricity.
#
# **Friction.** Feeding the dynamic ``eps(theta)`` into the eccentric-friction law
# (Section 4.9) gives the realistic cycle-mean journal loss ``~10.2 W`` -- between the
# concentric Petroff (``~9.1 W``) and the quasi-static eccentric estimate (``~10.7 W``),
# reported on ``RotorOrbit`` for comparison. See PHYSICS.md Section 4.13.

# Rotor (roller) mass, PHYSICS.md Section 4.8 (2026-11-26). The CAD mass 0.275 kg was
# taken at the CAD default steel density (7850 kg/m^3); the roller is SKD11 (7700 kg/m^3),
# so the CAD value is rescaled by the density ratio only (uniform density, no surface
# integral -- the modelled rotor geometry is simplified). Editable per call.
# Values: inputs/parts.toml [roller], inputs/materials.toml.
_IN = inputs.current()
CAD_DEFAULT_DENSITY_KG_M3 = _IN.material(_IN.parts.roller.cad_density).density_kg_m3  # behind CAD
ROTOR_MATERIAL_DENSITY_KG_M3 = _IN.part_material("roller").density_kg_m3  # SKD11
ROTOR_CAD_MASS_KG = _IN.parts.roller.cad_mass_kg  # CAD at CAD_DEFAULT_DENSITY_KG_M3
ROTOR_MASS_KG = ROTOR_CAD_MASS_KG * ROTOR_MATERIAL_DENSITY_KG_M3 / CAD_DEFAULT_DENSITY_KG_M3

# Crankshaft (eccentric part) centre of mass from the rotation axis, CAD (user, 2026-11-26).
# The pin section centre is e = 4.5 mm from the axis, but the CM is only 0.925 mm off it, so
# the crank's own centrifugal load is m_crank * omega^2 * 0.925 mm (about 1/5 of using e).
# It goes to the main bearings; no model in this package uses it (the crank is prescribed).
# The crank material/mass is not fixed yet.
CRANK_CM_RADIUS_M = _IN.parts.crank.cm_radius_m  # inputs/parts.toml [crank]

# Largest eccentricity ratio the film force is evaluated at; nearer contact the
# closed form diverges, so the state is clamped here (the run should stay well below).
_MAX_ECCENTRICITY_RATIO = 0.995


@dataclass(frozen=True, slots=True)
class RotorOrbit:
    """Rotor lateral orbit over the final steady revolution (SI units)."""

    crank_angle_rad: tuple[float, ...]
    eccentricity_x_m: tuple[float, ...]
    eccentricity_y_m: tuple[float, ...]
    eccentricity_ratio: tuple[float, ...]
    min_film_thickness_m: tuple[float, ...]
    quasi_static_eccentricity_ratio: tuple[float, ...]
    peak_eccentricity_ratio: float
    minimum_film_thickness_m: float
    quasi_static_peak_eccentricity_ratio: float
    centrifugal_load_n: float
    dynamic_journal_friction_w: float
    quasi_static_journal_friction_w: float
    petroff_journal_friction_w: float
    mass_kg: float
    clearance_m: float
    revolutions: int
    frequency_hz: float


def _film_force_on_rotor(
    e_x: float,
    e_y: float,
    v_x: float,
    v_y: float,
    entrainment_speed_rad_s: float,
    clearance_m: float,
    *,
    viscosity_pa_s: float | None = None,
    radius_m: float | None = None,
    length_m: float | None = None,
) -> tuple[float, float]:
    """Ocvirk short-bearing oil-film reaction on the rotor, in the global frame.

    Maps the Cartesian state to the ``(eps, Omega, eps_dot)`` the closed form uses:
    the whirl rate ``chi_dot`` of the line of centres (``attitude_rate`` below; not the
    attitude angle ``psi_j``) reduces the entrainment, and ``eps_dot`` is
    the eccentricity-magnitude rate. The force on the journal is
    ``F_e e_hat + F_t (z x e_hat)``; the reaction on the rotor is its negative.

    The three optional bearing dimensions exist for the **reference machine**
    (:mod:`mochi.film9.reference`), whose roller rides a different journal. Left at
    ``None`` they fall through to :func:`mochi.common.journal.short_bearing_force`'s own
    defaults, so this machine's callers are untouched. They are here because the reference
    harness previously carried a line-for-line copy of this mapping -- including a literal
    ``0.995`` where this module keeps :data:`_MAX_ECCENTRICITY_RATIO` -- and a copied
    equation is one that stops matching without anything failing.
    """

    magnitude = hypot(e_x, e_y)
    if magnitude <= 1.0e-12:
        return 0.0, 0.0
    eccentricity_ratio = min(magnitude / clearance_m, _MAX_ECCENTRICITY_RATIO)
    radial_hat = (e_x / magnitude, e_y / magnitude)
    tangent_hat = (-radial_hat[1], radial_hat[0])  # z x e_hat
    eccentricity_rate = (e_x * v_x + e_y * v_y) / (magnitude * clearance_m)
    attitude_rate = (e_x * v_y - e_y * v_x) / (magnitude * magnitude)

    optional = {
        name: value
        for name, value in (
            ("viscosity_pa_s", viscosity_pa_s),
            ("radius_m", radius_m),
            ("length_m", length_m),
        )
        if value is not None
    }
    force = short_bearing_force(
        eccentricity_ratio,
        entrainment_speed_rad_s - attitude_rate,
        eccentricity_rate_per_s=eccentricity_rate,
        clearance_m=clearance_m,
        **optional,
    )
    f_e, f_t = force.radial_force_n, force.tangential_force_n
    on_rotor_x = -(f_e * radial_hat[0] + f_t * tangent_hat[0])
    on_rotor_y = -(f_e * radial_hat[1] + f_t * tangent_hat[1])
    return on_rotor_x, on_rotor_y


def _prescribe_gas_and_speed(
    geometry, samples, trace
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Sample F_gas(theta) and the entrainment speed on a periodic grid.

    The gas force is undefined in the small seal-over window (chambers merge), so the
    grid runs over the separated range and the seal-over seam is bridged linearly by
    a wrap point at theta = 0 / 2*pi -- adequate because the window is a few degrees
    and the rotor is overdamped.
    """

    half_angle = seal_over_half_angle_rad(geometry)
    inner = np.linspace(half_angle, FULL_TURN_RAD - half_angle, samples)
    gas_x = np.empty(samples)
    gas_y = np.empty(samples)
    for index, angle in enumerate(inner):
        force = true_gas_load(geometry, float(angle), trace=trace, **_STANDALONE_GAS).rotor_force_n
        gas_x[index] = force[0]
        gas_y[index] = force[1]
    # Bridge the seal-over seam with a wrap point at 0 and 2*pi (mean of the ends).
    bridge_x = 0.5 * (gas_x[0] + gas_x[-1])
    bridge_y = 0.5 * (gas_y[0] + gas_y[-1])
    grid = np.concatenate(([0.0], inner, [FULL_TURN_RAD]))
    gx = np.concatenate(([bridge_x], gas_x, [bridge_x]))
    gy = np.concatenate(([bridge_y], gas_y, [bridge_y]))

    # Signed for the counter-clockwise-positive Ocvirk force: the mean surface speed is
    # clockwise (crank pin clockwise, the rotor's counter-rotation only halves it), so
    # -|Omega|, as the production model passes (mochi.film9.dynamics, 2026-10-08).
    speed = np.array([-crank_pin_entrainment_speed_rad_s(geometry, float(a)) for a in grid])
    return grid, gx, gy, speed


def integrate_rotor_orbit(
    geometry,
    *,
    mass_kg: float = ROTOR_MASS_KG,
    clearance_m: float = JOURNAL_CLEARANCE_M,
    revolutions: int = 4,
    samples: int = 360,
    grid_samples: int = 360,
    trace=None,
    rtol: float = 1.0e-6,
    atol: float = 1.0e-12,
) -> RotorOrbit:
    """Integrate the rotor lateral EOM to its steady periodic orbit.

    Runs ``revolutions`` crank turns from the quasi-static equilibrium at the start
    angle (the overdamped transient decays within ~1 turn) and returns the final
    revolution sampled at ``samples`` points, alongside the quasi-static eccentricity
    for the reduction check. Uses an implicit stiff integrator (BDF).
    """

    geometry.validate()
    if not (mass_kg > 0.0 and clearance_m > 0.0):
        raise ValueError("Mass and clearance must be positive.")
    if revolutions < 1 or samples < 8 or grid_samples < 16:
        raise ValueError("Need revolutions >= 1, samples >= 8, grid_samples >= 16.")

    trace = build_cycle_trace(geometry) if trace is None else trace
    omega = geometry.angular_speed_rad_s
    throw = geometry.eccentricity_m
    grid, gas_x, gas_y, speed = _prescribe_gas_and_speed(geometry, grid_samples, trace)

    def gas_at(theta: float) -> tuple[float, float]:
        wrapped = theta % FULL_TURN_RAD
        return float(np.interp(wrapped, grid, gas_x)), float(np.interp(wrapped, grid, gas_y))

    def speed_at(theta: float) -> float:
        return float(np.interp(theta % FULL_TURN_RAD, grid, speed))

    def rhs(t: float, state: np.ndarray) -> list[float]:
        e_x, e_y, v_x, v_y = state
        theta = omega * t
        gx, gy = gas_at(theta)
        entrainment = speed_at(theta)
        pin_x, pin_y = frames.crank_pin_position(throw, theta)
        film_x, film_y = _film_force_on_rotor(e_x, e_y, v_x, v_y, entrainment, clearance_m)
        accel_x = (gx + film_x + mass_kg * omega * omega * pin_x) / mass_kg
        accel_y = (gy + film_y + mass_kg * omega * omega * pin_y) / mass_kg
        return [v_x, v_y, accel_x, accel_y]

    # Quasi-static equilibrium at the start angle for the initial condition and the
    # reduction-check reference (film force -F_gas => e at attitude F_gas_angle - psi).
    def quasi_static_state(theta: float) -> tuple[float, float, float]:
        gx, gy = gas_at(theta)
        load = hypot(gx, gy)
        entrainment = speed_at(theta)
        eps = equilibrium_eccentricity_ratio(load, entrainment, clearance_m=clearance_m)
        if eps <= 0.0:
            return 0.0, 0.0, 0.0
        psi = short_bearing_force(eps, entrainment, clearance_m=clearance_m).attitude_angle_rad
        direction = atan2(gy, gx) - psi
        return eps, eps * clearance_m * cos(direction), eps * clearance_m * sin(direction)

    start_theta = grid[1]  # first separated angle
    _, e0_x, e0_y = quasi_static_state(start_theta)
    t_start = start_theta / omega
    period = 1.0 / geometry.frequency_hz
    t_end = t_start + revolutions * period
    t_eval = np.linspace(t_end - period, t_end, samples)

    solution = solve_ivp(
        rhs,
        (t_start, t_end),
        [e0_x, e0_y, 0.0, 0.0],
        method="BDF",
        t_eval=t_eval,
        rtol=rtol,
        atol=atol,
    )
    if not solution.success:
        raise RuntimeError(f"Rotor orbit integration failed: {solution.message}")

    ex = solution.y[0]
    ey = solution.y[1]
    angles = (omega * t_eval) % FULL_TURN_RAD
    ecc_ratio = np.hypot(ex, ey) / clearance_m
    films = clearance_m * (1.0 - np.minimum(ecc_ratio, 1.0))
    quasi = np.array([quasi_static_state(float(a))[0] for a in angles])

    # Journal friction from the eccentric Couette law (Section 4.9). The t_eval grid
    # is uniform over one period, so a simple sample mean is the cycle mean. Compare
    # the dynamic eccentricity to the quasi-static estimate and the concentric Petroff.
    omega_rel = np.array([journal_relative_speed_rad_s(geometry, float(a)) for a in angles])

    def friction_mean(eps_series: np.ndarray) -> float:
        total = 0.0
        for eps, speed in zip(eps_series, omega_rel, strict=True):
            capped = min(float(eps), _MAX_ECCENTRICITY_RATIO)
            total += eccentric_friction_torque_nm(capped, float(speed)) * abs(float(speed))
        return total / len(omega_rel)

    return RotorOrbit(
        crank_angle_rad=tuple(float(a) for a in angles),
        eccentricity_x_m=tuple(float(v) for v in ex),
        eccentricity_y_m=tuple(float(v) for v in ey),
        eccentricity_ratio=tuple(float(v) for v in ecc_ratio),
        min_film_thickness_m=tuple(float(v) for v in films),
        quasi_static_eccentricity_ratio=tuple(float(v) for v in quasi),
        peak_eccentricity_ratio=float(ecc_ratio.max()),
        minimum_film_thickness_m=float(films.min()),
        quasi_static_peak_eccentricity_ratio=float(quasi.max()),
        centrifugal_load_n=mass_kg * omega * omega * throw,
        dynamic_journal_friction_w=friction_mean(ecc_ratio),
        quasi_static_journal_friction_w=friction_mean(quasi),
        petroff_journal_friction_w=friction_mean(np.zeros_like(ecc_ratio)),
        mass_kg=mass_kg,
        clearance_m=clearance_m,
        revolutions=revolutions,
        frequency_hz=geometry.frequency_hz,
    )
