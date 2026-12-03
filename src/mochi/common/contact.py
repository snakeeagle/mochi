"""Contact: Greenwood-Tripp asperity contact and the rotor-cylinder seal.

One file per component (2026-10-04). Merged from: ``asperity_contact``, ``rotor_cylinder``.
Each section below starts with that module's original documentation.
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass
from math import cos, hypot, isfinite, pi, sin, sqrt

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
from mochi.common.geometry import RotaryGeometry, prescribed_state
from mochi.common.journal import (
    JOURNAL_CLEARANCE_M,
    ROTOR_MASS_KG,
    _film_force_on_rotor,
    _prescribe_gas_and_speed,
)
from mochi.common.oil import LUBRICANT_VISCOSITY_PA_S

#: Gas-load arguments of the stand-alone rotor models here (no bush film): the groove arc's
#: wetted lands carry the linear crank side -> chamber profile (mochi.common.chamber.groove_arc_gas_load).
_STANDALONE_GAS = {"recess_pressure_pa": RECESS_PRESSURE_PA, "land_mode": "linear"}

# ================================================================================================
# asperity_contact -- Greenwood-Tripp statistical asperity contact for mixed-lubrication bush films.
# ================================================================================================
# When a bush film (the curved rotor-groove arc or the flat vane pad) is squeezed into the
# surface roughness (film parameter Lambda = h_min/sigma < ~3), the asperities carry part of
# the load. This module gives that **asperity contact pressure** as a function of the local
# mean separation ``h``, grounded in measurable surface parameters rather than an arbitrary
# pressure scale.
#
# Greenwood-Tripp (elastic, Gaussian summit heights):
#
#     p_asp(h) = K * E' * sqrt(sigma / beta) * F_{5/2}(h / sigma)
#     K        = (16*sqrt(2)/15) * pi * (eta * beta * sigma)^2
#
# with ``sigma`` the composite (summit) roughness, ``beta`` the summit radius, ``eta`` the
# areal summit density, ``E'`` the reduced elastic modulus, and ``F_{5/2}`` the standardized
# Gaussian summit integral. ``F_{5/2}`` uses the widely-used engineering fit
#
#     F_{5/2}(H) ~ 4.4086e-5 * (4 - H)^6.804   (H < 4),   0 otherwise,
#
# which extends naturally to ``H < 0`` (deep contact). The result feeds the hydrodynamic
# Reynolds film by **load sharing** (the total film + asperity force supports the load),
# replacing the hard contact clamps. See PHYSICS.md Section 4.11 / docs/mixed_lubrication.
#
# Two different dimensionless numbers travel with this model, and they are easy to confuse:
#
# * ``H = h/sigma`` -- the separation in roughness units, the argument of ``F_{5/2}`` above.
#   Elsewhere in this repo (and in the tribology literature generally) the same quantity is
#   called the **film parameter** ``Lambda``, with Tallian's (1967) regime reading: below 1
#   boundary, 1-3 mixed, above 3 full film. ``H`` and ``Lambda`` are the same number; only the
#   naming convention differs, Greenwood-Tripp's versus the rolling-bearing literature's.
# * ``eta*beta*sigma`` -- the **roughness parameter**, Greenwood-Tripp's own group, which sets
#   the pressure scale rather than the regime. This one is not ``Lambda`` under another name.
#
# The dimensionless roughness group ``eta*beta*sigma`` is ~0.02-0.06 for ground steel; the
# individual ``beta``/``eta`` below are literature-typical placeholders to be refined by a
# surface measurement (the friction is sensitive to them -- run a sensitivity sweep).

#: Inputs (``inputs/contact.toml``, ``materials.toml``, ``parts.toml``, ``lubricant.toml``).
_IN = inputs.current()
_ASPERITY = _IN.contact.asperity

# Literature-typical ground-steel summit parameters (refine by measurement).
DEFAULT_SUMMIT_RADIUS_M = _ASPERITY.summit_radius_m  # beta
DEFAULT_SUMMIT_DENSITY_PER_M2 = _ASPERITY.summit_density_per_m2  # eta (eta*beta*sigma ~ 0.05)
# Generic steel-steel; the R22 model uses the per-pair values below (E_PRIME_BUSH_*). Kept here
# (not an R22 input): mochi.film9.reference and the generic AsperityParams() default use it.
DEFAULT_REDUCED_MODULUS_PA = 115.0e9  # E' for steel-steel: 1/E' = 2(1-nu^2)/E
# Plastic-flow cap on the asperity pressure (~steel hardness scale) so a transient deep
# incursion during the stiff ODE's Newton iterations cannot overflow.
_MAX_ASPERITY_PRESSURE_PA = _ASPERITY.pressure_cap_pa


@dataclass(frozen=True, slots=True)
class AsperityParams:
    """Surface/material parameters for the Greenwood-Tripp asperity contact (SI units)."""

    roughness_m: float = _ASPERITY.roughness_m  # composite summit roughness sigma
    summit_radius_m: float = DEFAULT_SUMMIT_RADIUS_M  # beta
    summit_density_per_m2: float = DEFAULT_SUMMIT_DENSITY_PER_M2  # eta
    reduced_modulus_pa: float = DEFAULT_REDUCED_MODULUS_PA  # E'

    def validate(self) -> None:
        for name in (
            "roughness_m",
            "summit_radius_m",
            "summit_density_per_m2",
            "reduced_modulus_pa",
        ):
            value = getattr(self, name)
            if not (np.isfinite(value) and value > 0.0):
                raise ValueError(f"AsperityParams.{name} must be a positive, finite number.")

    @property
    def roughness_parameter(self) -> float:
        """The dimensionless roughness group ``eta*beta*sigma`` (~0.02-0.06 for ground steel)."""
        return self.summit_density_per_m2 * self.summit_radius_m * self.roughness_m


#: Module-level default so the parameters are constructed once, not per call.
#: Generic steel-steel; the R22 model uses the per-face objects below.
DEFAULT_ASPERITY = AsperityParams()

# Elastic constants of the R22 swing compressor parts (inputs/materials.toml via parts.toml).
_ROLLER, _BUSH, _CYLINDER = (_IN.part_material(p) for p in ("roller", "bush_piece", "cylinder"))
ROLLER_YOUNGS_MODULUS_PA, ROLLER_POISSON = _ROLLER.youngs_modulus_pa, _ROLLER.poisson  # SKD11
BUSH_YOUNGS_MODULUS_PA, BUSH_POISSON = _BUSH.youngs_modulus_pa, _BUSH.poisson  # SKH51
CYLINDER_YOUNGS_MODULUS_PA, CYLINDER_POISSON = (  # STS 440C, cylinder and vane
    _CYLINDER.youngs_modulus_pa,
    _CYLINDER.poisson,
)


def gt_reduced_modulus_pa(e1: float, nu1: float, e2: float, nu2: float) -> float:
    """Greenwood-Tripp composite modulus: 1/E' = (1-nu1^2)/E1 + (1-nu2^2)/E2."""
    return 1.0 / ((1.0 - nu1**2) / e1 + (1.0 - nu2**2) / e2)


def hertz_reduced_modulus_pa(e1: float, nu1: float, e2: float, nu2: float) -> float:
    """Hertz / Dowson-Higginson modulus: E' = 2 / [(1-nu1^2)/E1 + (1-nu2^2)/E2]."""
    return 2.0 * gt_reduced_modulus_pa(e1, nu1, e2, nu2)


def _pair_e_prime_pa(pair_name: str) -> float:
    """E' of a contact pair of ``inputs/contact.toml``, by its definition (gt or hertz)."""

    pair = _IN.contact.pairs[pair_name]
    a, b = _IN.material(pair.a), _IN.material(pair.b)
    law = gt_reduced_modulus_pa if pair.definition == "gt" else hertz_reduced_modulus_pa
    return law(a.youngs_modulus_pa, a.poisson, b.youngs_modulus_pa, b.poisson)


#: Bush curved face on the rotor groove (SKH51-SKD11), G-T definition. 114.2 GPa.
E_PRIME_BUSH_ROLLER_PA = _pair_e_prime_pa("bush_curved")
#: Bush flat face on the vane (SKH51-STS 440C), G-T definition. 110.7 GPa.
E_PRIME_BUSH_VANE_PA = _pair_e_prime_pa("bush_flat")
#: Rotor-cylinder seal (SKD11-STS 440C), Hertz definition. 223.7 GPa.
E_PRIME_SEAL_PA = _pair_e_prime_pa("seal")

#: G-T parameters per bush face (roughness and summit statistics unchanged).
BUSH_CURVED_ASPERITY = AsperityParams(reduced_modulus_pa=E_PRIME_BUSH_ROLLER_PA)
BUSH_FLAT_ASPERITY = AsperityParams(reduced_modulus_pa=E_PRIME_BUSH_VANE_PA)


def greenwood_tripp_pressure(h_m, params: AsperityParams | None = None):
    """Asperity contact pressure ``p_asp(h)`` (Pa), vectorised over the separation ``h_m``.

    ``h_m`` is the local mean film/separation (can be <= 0 for deep contact). Returns 0 where
    the surfaces are more than ~4 sigma apart (no asperity contact), and is capped at a
    plastic-flow pressure for numerical safety in deep incursions.
    """

    params = DEFAULT_ASPERITY if params is None else params
    sigma = params.roughness_m
    lam = np.asarray(h_m, dtype=float) / sigma  # H = h/sigma
    base = np.maximum(4.0 - lam, 0.0)
    f_five_halves = 4.4086e-5 * base**6.804  # standardized Gaussian summit integral (fit)
    k = (16.0 * sqrt(2.0) / 15.0) * pi * params.roughness_parameter**2
    pressure = k * params.reduced_modulus_pa * sqrt(sigma / params.summit_radius_m) * f_five_halves
    return np.minimum(pressure, _MAX_ASPERITY_PRESSURE_PA)


# ================================================================================================
# rotor_cylinder -- Rotor-cylinder sealing-line contact: sliding kinematics and boundary friction.
# ================================================================================================
# The rotor outer diameter seals against the cylinder bore along a line near the vane.
# Unlike a conventional **rolling-piston** compressor -- where the roller spins on the
# shaft and *rolls* on the cylinder with little slip -- this is a **swing** compressor:
# the rotor is tied to the fixed vane through the swing bush, so it **swings**
# (+/-10.37 deg orientation, *net-zero rotation per revolution*) instead of spinning.
# A body that does not rotate cannot roll, so the sealing line **slides**. The contact
# tangential sliding speed at the point ``P = O_b + R_r n_hat`` (``n_hat = O_b/|O_b|``)
# is, with the cylinder stationary,
#
#     v_slide(theta) = O_b_dot . t_hat + phi_orient_dot * R_r
#                    = -e omega + omega (dphi_orient/dtheta) R_r,
#
# the first term the orbital sliding (``-e omega = -0.85`` m/s, constant) and the second
# the swing modulation (``+/-1.15`` m/s). Over a cycle ``|v_slide|`` averages ~0.95 m/s
# (peak ~2.0) -- i.e. the seal genuinely rubs, so this loss is potentially comparable to
# the crank-pin journal loss, not a small rolling correction.
#
# **Friction law and the contact force.** In **boundary** lubrication the loss is
# ``P = mu * N_c * |v_slide|`` integrated over the cycle; ``v_slide`` (kinematics) and
# ``mu`` (assumed) are direct, and the contact normal force ``N_c`` -- statically
# indeterminate on its own (the crank-pin bearing, this contact, and the bush/vane
# over-constrain the rotor) -- is resolved **self-consistently** by
# :func:`integrate_sealing_contact`: a compliant Hertz line contact
# (:func:`hertz_line_contact_force_n`) is added to the Section 4.13 rotor EOM, so the
# load splits between the journal film and the contact by their true stiffnesses. That
# also removes the ~6 um free-orbit bore-penetration artifact (it collapses to the
# physical ~1.4 um Hertz deflection). The centrifugal ``m omega^2 e ~ 44 N`` (always
# outward) keeps the seal largely engaged, giving ``N_c`` mean ~140 N and a
# rotor-cylinder loss of ~5-7 W -- first-order, comparable to the crank-pin journal.
# :func:`contact_normal_force_n` is a cheaper quasi-static (rigid-contact) estimate;
# :func:`rotor_cylinder_friction_power_w` / :func:`mixed_ehl_friction_power_w` apply the
# boundary / mixed closures to any ``N_c(theta)``.
#
# **Friction coefficient.** Steel-on-steel, refrigerant-oil boundary lubrication:
# ``mu ~ 0.1`` (dry-ish boundary 0.1-0.15). Mixed-lubrication analyses of rolling-piston
# roller-cylinder / vane-roller contacts report **0.04-0.08** for the asperity-borne
# component (Greenwood-Tripp asperity load + Patir-Cheng average-flow film). Editable
# via :data:`ROTOR_CYLINDER_FRICTION_COEFF`. See PHYSICS.md Section 4.15 and the
# references there (Yanagisawa & Shimizu 1985; the 2024 mixed-lubrication review).

# Steel-on-steel boundary-lubrication friction coefficient (editable). Compressor
# mixed-lubrication studies of the roller-cylinder / vane-roller contact report
# 0.04-0.08 for the asperity-borne part; 0.1 is a conservative pure-boundary value.
ROTOR_CYLINDER_FRICTION_COEFF = _IN.contact.friction.seal

# Mixed-EHL defaults for the (nearly conformal) rotor-cylinder line contact.
# Film parameter Lambda = h_min / sigma uses the COMPOSITE RMS roughness (Rq), not Ra:
# from the Ra 0.3 um design spec on both surfaces, Rq = 1.25 Ra = 0.375 um each and the
# composite is sqrt(2) * 0.375 = 0.53 um. (Editable per call via ``roughness_m``.)
COMPOSITE_ROUGHNESS_M = _ASPERITY.roughness_m  # composite RMS, from Ra 0.3 um (design standard)
PRESSURE_VISCOSITY_COEFF_PA = _IN.lubricant.pressure_viscosity_coeff_per_pa  # POE, ~15 GPa^-1
# Generic steel-steel; the R22 seal uses E_PRIME_SEAL_PA (SKD11-STS 440C).
REDUCED_MODULUS_PA = 210.0e9 / (1.0 - 0.3**2)  # steel-steel, E' = E/(1-nu^2)

# Palmgren steel line-contact elastic approach: delta[mm] = coeff * Q[N]^0.9 / L[mm]^0.8.
# This is the compliant contact law that closes the indeterminate N_c self-consistently.
# Generic steel-steel; the R22 seal uses SEAL_PALMGREN_COEFF below.
PALMGREN_LINE_CONTACT_COEFF = 3.84e-5

# Palmgren's line-contact law is a bearing-steel fit; its material enters only through the
# coefficient. Hertz line-contact approach scales as 1/E' to leading order, so the R22 seal
# (SKD11 on STS 440C) uses the coefficient scaled by the steel-steel / actual E' ratio. The
# steel-steel reference is E 210 GPa, nu 0.30 (inputs/contact.toml [seal], the same values as
# REDUCED_MODULUS_PA above); taking bearing steel at E 207 GPa would give a ratio of 1.017
# instead of 1.032 -- small either way.
_SEAL = _IN.contact.seal
SEAL_PALMGREN_COEFF = (
    _SEAL.palmgren_base_coeff
    * (_SEAL.palmgren_base_youngs_modulus_pa / (1.0 - _SEAL.palmgren_base_poisson**2))
    / E_PRIME_SEAL_PA
)  # 3.96e-5

# Central-difference half-step for the orientation swing rate (analytic pose).
_ORIENTATION_STEP_RAD = 1.0e-5


def contact_sliding_speed_m_s(geometry: RotaryGeometry, crank_angle_rad: float) -> float:
    """Signed tangential sliding speed at the rotor-cylinder sealing line (m/s).

    ``v_slide = -e omega + omega (dphi_orient/dtheta) R_r`` (module docstring). Negative
    is the dominant orbital-sliding sense; the swing term modulates it. The cylinder is
    stationary, so this is the rotor surface speed at the contact.
    """

    if not isfinite(crank_angle_rad):
        raise ValueError("Crank angle must be finite.")
    geometry.validate()
    omega = geometry.angular_speed_rad_s
    throw = geometry.eccentricity_m
    rotor_radius = geometry.rotor_radius_m
    step = _ORIENTATION_STEP_RAD

    def orientation(angle: float) -> float:
        return prescribed_state(geometry, angle).rotor_orientation_rad

    d_orientation = (orientation(crank_angle_rad + step) - orientation(crank_angle_rad - step)) / (
        2.0 * step
    )
    return -throw * omega + omega * d_orientation * rotor_radius


def cycle_mean_abs_sliding_speed_m_s(geometry: RotaryGeometry, *, samples: int = 360) -> float:
    """Cycle-mean ``|v_slide|`` at the sealing line (the boundary-friction speed)."""

    if samples < 8:
        raise ValueError("Need at least 8 samples.")
    angles = np.linspace(0.0, 2.0 * np.pi, samples, endpoint=False)
    speeds = np.array([contact_sliding_speed_m_s(geometry, float(a)) for a in angles])
    return float(np.mean(np.abs(speeds)))


def rotor_cylinder_friction_power_w(
    geometry: RotaryGeometry,
    normal_force_n: float | Callable[[float], float],
    *,
    friction_coefficient: float = ROTOR_CYLINDER_FRICTION_COEFF,
    samples: int = 360,
) -> float:
    """Cycle-mean boundary friction power ``<mu * N_c * |v_slide|>`` (W).

    ``normal_force_n`` is the contact normal force ``N_c`` -- the input the model does
    **not** yet resolve (statically indeterminate; needs the contact/EHL rung). Pass a
    constant (N) or a callable ``theta -> N`` once an ``N_c(theta)`` estimate exists.
    ``friction_coefficient`` defaults to the editable boundary value.
    """

    if not (isfinite(friction_coefficient) and friction_coefficient >= 0.0):
        raise ValueError("Friction coefficient must be finite and non-negative.")
    if samples < 8:
        raise ValueError("Need at least 8 samples.")
    angles = np.linspace(0.0, 2.0 * np.pi, samples, endpoint=False)
    total = 0.0
    for angle in angles:
        theta = float(angle)
        load = normal_force_n(theta) if callable(normal_force_n) else normal_force_n
        if not (isfinite(load) and load >= 0.0):
            raise ValueError("Contact normal force must be finite and non-negative.")
        total += friction_coefficient * load * abs(contact_sliding_speed_m_s(geometry, theta))
    return total / samples


def contact_normal_force_n(
    geometry: RotaryGeometry,
    crank_angle_rad: float,
    *,
    trace: CycleTrace | None = None,
    rotor_mass_kg: float = ROTOR_MASS_KG,
) -> float:
    """Quasi-static rotor-cylinder contact normal force ``N_c(theta)`` (N).

    ``N_c`` is statically indeterminate in general; this is the **rigid-contact /
    journal-tangential** estimate: with the bore pinned so the OD just touches the bore
    (no penetration), the crank-pin journal reacts the *tangential* gas load and the
    contact reacts the net *outward radial* load -- the gas radial component plus the
    orbital centrifugal ``m omega^2 e`` (44 N, always outward). Clamped at zero where
    the net radial pulls the rotor **off** the bore (the seal lifts, ``N_c = 0``). A
    time-accurate value would come from the coupled contact/EHL rung; a stiff dynamic
    penalty contact gives a similar mean and a higher transient peak.

    Returns 0 in the seal-over window (gas load undefined).
    """

    geometry.validate()
    half_angle = seal_over_half_angle_rad(geometry)
    wrapped = crank_angle_rad % FULL_TURN_RAD
    if wrapped < half_angle or wrapped > FULL_TURN_RAD - half_angle:
        return 0.0
    trace = build_cycle_trace(geometry) if trace is None else trace
    force_x, force_y = true_gas_load(geometry, wrapped, trace=trace, **_STANDALONE_GAS).rotor_force_n
    omega = geometry.angular_speed_rad_s
    radial = (
        force_x * sin(wrapped)
        + force_y * cos(wrapped)
        + rotor_mass_kg * omega * omega * geometry.eccentricity_m
    )
    return max(radial, 0.0)


def mixed_ehl_friction_power_w(
    geometry: RotaryGeometry,
    normal_force_n: float | Callable[[float], float],
    *,
    roughness_m: float = COMPOSITE_ROUGHNESS_M,
    pressure_viscosity_pa: float = PRESSURE_VISCOSITY_COEFF_PA,
    reduced_modulus_pa: float = REDUCED_MODULUS_PA,
    viscosity_pa_s: float = LUBRICANT_VISCOSITY_PA_S,
    boundary_coefficient: float = ROTOR_CYLINDER_FRICTION_COEFF,
    samples: int = 360,
) -> float:
    """Cycle-mean mixed-lubrication friction power at the sealing line (W).

    The rotor-cylinder contact is nearly conformal (equivalent radius
    ``R_eq = R_r R_cyl / (R_cyl - R_r) ~ 291`` mm), so a partial EHL film forms. Per
    crank angle the Dowson-Higginson line-contact minimum film ``h_min`` gives the
    specific film thickness ``Lambda = h_min / sigma`` (entrainment ``ubar = |v|/2``,
    the bore stationary); the load and friction split between the film (viscous shear
    ``mu_0 v / h_min`` over the Hertz zone) and the asperities (Greenwood-Tripp-style
    load fraction ``f_a = clip((3 - Lambda)/2, 0, 1)``, carrying ``mu_boundary``). It
    reduces to pure boundary as ``Lambda -> 0`` and to viscous-only as ``Lambda >= 3``.
    ``normal_force_n`` is ``N_c`` (scalar or ``theta -> N``); see
    :func:`contact_normal_force_n`.
    """

    for name, value in (
        ("roughness", roughness_m),
        ("pressure-viscosity", pressure_viscosity_pa),
        ("reduced modulus", reduced_modulus_pa),
        ("viscosity", viscosity_pa_s),
    ):
        if not (isfinite(value) and value > 0.0):
            raise ValueError(f"The {name} parameter must be positive and finite.")
    if samples < 8:
        raise ValueError("Need at least 8 samples.")

    angles = np.linspace(0.0, 2.0 * np.pi, samples, endpoint=False)
    total = 0.0
    for angle in angles:
        theta = float(angle)
        load = normal_force_n(theta) if callable(normal_force_n) else normal_force_n
        speed = abs(contact_sliding_speed_m_s(geometry, theta))
        total += (
            _mixed_ehl_friction_force_n(
                geometry,
                load,
                speed,
                roughness_m=roughness_m,
                pressure_viscosity_pa=pressure_viscosity_pa,
                reduced_modulus_pa=reduced_modulus_pa,
                viscosity_pa_s=viscosity_pa_s,
                boundary_coefficient=boundary_coefficient,
            )
            * speed
        )
    return total / samples


def ehl_film_thickness_m(
    geometry: RotaryGeometry,
    load_n: float,
    sliding_speed_m_s: float,
    *,
    pressure_viscosity_pa: float = PRESSURE_VISCOSITY_COEFF_PA,
    reduced_modulus_pa: float = REDUCED_MODULUS_PA,
    viscosity_pa_s: float = LUBRICANT_VISCOSITY_PA_S,
) -> float:
    """Dowson-Higginson minimum EHL film thickness for the rotor-cylinder line contact.

    ``h_min/R = 2.65 U*^0.7 G*^0.54 W*^-0.13`` at equivalent radius ``R_eq = R_r R_cyl /
    (R_cyl - R_r) ~ 291`` mm (nearly conformal), entrainment ``ubar = |v|/2`` (the bore
    stationary). This is the *hard*-EHL film that rides in the elastically deflected
    contact; the film parameter ``Lambda = h_min / sigma`` then sets the lubrication
    regime. Returns ``+inf`` for no load / no sliding (no metal proximity).
    """

    if load_n <= 0.0 or sliding_speed_m_s <= 1.0e-12:
        return float("inf")
    radius_eq = geometry.rotor_radius_m * geometry.cylinder_radius_m / geometry.radial_clearance_m
    load_per_length = load_n / geometry.cylinder_height_m
    u_star = viscosity_pa_s * (0.5 * sliding_speed_m_s) / (reduced_modulus_pa * radius_eq)
    g_star = pressure_viscosity_pa * reduced_modulus_pa
    w_star = load_per_length / (reduced_modulus_pa * radius_eq)
    return radius_eq * 2.65 * u_star**0.7 * g_star**0.54 * w_star**-0.13


def _mixed_ehl_friction_force_n(
    geometry: RotaryGeometry,
    load_n: float,
    sliding_speed_m_s: float,
    *,
    roughness_m: float,
    pressure_viscosity_pa: float,
    reduced_modulus_pa: float,
    viscosity_pa_s: float,
    boundary_coefficient: float,
) -> float:
    """Mixed-lubrication friction *force* at one operating point (shared by the cycle
    average and the self-consistent orbit). Dowson-Higginson ``h_min`` -> film parameter
    -> Greenwood-Tripp-style asperity fraction + viscous shear over the Hertz zone.
    """

    if load_n <= 0.0 or sliding_speed_m_s <= 1.0e-12:
        return 0.0
    radius_eq = geometry.rotor_radius_m * geometry.cylinder_radius_m / geometry.radial_clearance_m
    length = geometry.cylinder_height_m
    load_per_length = load_n / length
    h_min = ehl_film_thickness_m(
        geometry,
        load_n,
        sliding_speed_m_s,
        pressure_viscosity_pa=pressure_viscosity_pa,
        reduced_modulus_pa=reduced_modulus_pa,
        viscosity_pa_s=viscosity_pa_s,
    )
    asperity_fraction = float(np.clip((3.0 - h_min / roughness_m) / 2.0, 0.0, 1.0))
    half_width = sqrt(4.0 * load_per_length * radius_eq / (pi * reduced_modulus_pa))
    viscous_force = viscosity_pa_s * sliding_speed_m_s / h_min * (2.0 * half_width * length)
    return boundary_coefficient * asperity_fraction * load_n + viscous_force


# ---------------------------------------------------------------------------
# Self-consistent sealing-contact rung (compliant contact solved in the rotor EOM)
# ---------------------------------------------------------------------------


def hertz_line_contact_force_n(
    approach_m: float,
    length_m: float,
    *,
    coeff: float = PALMGREN_LINE_CONTACT_COEFF,
) -> float:
    """Steel line-contact load from the elastic approach (Palmgren, inverted).

    ``delta[mm] = coeff * Q[N]^0.9 / L[mm]^0.8`` gives ``Q = (delta L^0.8 / coeff)^{1/0.9}``.
    Zero for a non-positive approach (the surfaces are apart). This is the *physical*
    contact stiffness that replaces the arbitrary penalty and closes ``N_c``.
    """

    if approach_m <= 0.0:
        return 0.0
    return (approach_m * 1.0e3 * (length_m * 1.0e3) ** 0.8 / coeff) ** (1.0 / 0.9)


@dataclass(frozen=True, slots=True)
class SealContactOrbit:
    """Rotor-cylinder sealing contact over the steady revolution (SI units)."""

    crank_angle_rad: tuple[float, ...]
    normal_force_n: tuple[float, ...]
    penetration_m: tuple[float, ...]  # signed: > 0 contact (Hertz), < 0 seal lifts (gap)
    sliding_speed_m_s: tuple[float, ...]
    boundary_friction_power_w: float
    mixed_ehl_friction_power_w: float
    mean_normal_force_n: float
    peak_normal_force_n: float
    max_penetration_m: float
    max_liftoff_m: float
    contact_fraction: float
    # EHL line-contact film in the (elastically deflected) contact -- sets the regime.
    mean_ehl_film_thickness_m: float
    mean_film_parameter: float  # Lambda = h_min / roughness; < 3 mixed, < 1 boundary
    friction_coefficient: float
    roughness_m: float


def integrate_sealing_contact(
    geometry: RotaryGeometry,
    *,
    trace: CycleTrace | None = None,
    revolutions: int = 3,
    samples: int = 360,
    grid_samples: int = 180,
    friction_coefficient: float = ROTOR_CYLINDER_FRICTION_COEFF,
    roughness_m: float = COMPOSITE_ROUGHNESS_M,
    rotor_mass_kg: float = ROTOR_MASS_KG,
    journal_clearance_m: float = JOURNAL_CLEARANCE_M,
    contact_smoothing_m: float = 3.0e-8,
    rtol: float = 1.0e-5,
) -> SealContactOrbit:
    """Solve the rotor-cylinder contact **self-consistently** in the rotor lateral EOM.

    The compliant Hertz line contact (:func:`hertz_line_contact_force_n`) is added to the
    Section 4.13 rotor EOM as a one-sided radial reaction plus sliding friction, and the
    whole system is integrated to its steady orbit. The load then distributes between the
    crank-pin journal film and the contact by their true stiffnesses -- no arbitrary
    penalty -- so ``N_c(theta)`` is determined and the ~6 um free-orbit penetration
    collapses to the physical Hertz deflection (sub-micron). Because the orbital
    **centrifugal** load (``m omega^2 e ~ 44 N``, always outward) presses the rotor onto
    the bore, the seal stays largely engaged; the gas modulates ``N_c`` and can briefly
    lift it (a leakage gap). The contact onset is smoothed over ``contact_smoothing_m``
    for the stiff solver; results are insensitive to it. Returns the boundary and
    mixed-EHL friction over the final revolution.
    """

    geometry.validate()
    if revolutions < 1 or samples < 8 or grid_samples < 16:
        raise ValueError("Need revolutions >= 1, samples >= 8, grid_samples >= 16.")
    if not (rotor_mass_kg > 0.0 and journal_clearance_m > 0.0 and roughness_m > 0.0):
        raise ValueError("Mass, clearance, and roughness must be positive.")

    trace = build_cycle_trace(geometry) if trace is None else trace
    omega = geometry.angular_speed_rad_s
    throw = geometry.eccentricity_m
    length = geometry.cylinder_height_m
    grid, gas_x, gas_y, speed = _prescribe_gas_and_speed(geometry, grid_samples, trace)
    smoothing = contact_smoothing_m

    def contact_load(bore_radius: float) -> float:
        overlap = bore_radius - throw  # signed penetration
        softened = 0.5 * (overlap + hypot(overlap, smoothing))  # smooth one-sided max
        return hertz_line_contact_force_n(softened, length, coeff=SEAL_PALMGREN_COEFF)

    def rhs(t: float, state: np.ndarray) -> list[float]:
        e_x, e_y, v_x, v_y = state
        theta = omega * t
        wrapped = theta % FULL_TURN_RAD
        gas_fx = float(np.interp(wrapped, grid, gas_x))
        gas_fy = float(np.interp(wrapped, grid, gas_y))
        entrainment = float(np.interp(wrapped, grid, speed))
        pin_x, pin_y = frames.crank_pin_position(throw, theta)
        bore_x, bore_y = pin_x + e_x, pin_y + e_y
        bore_r = hypot(bore_x, bore_y)
        u_x, u_y = bore_x / bore_r, bore_y / bore_r
        load = contact_load(bore_r)
        slide = contact_sliding_speed_m_s(geometry, theta)
        tangent = -np.sign(slide)
        contact_x = -load * u_x - friction_coefficient * load * tangent * (-u_y)
        contact_y = -load * u_y - friction_coefficient * load * tangent * u_x
        film_x, film_y = _film_force_on_rotor(e_x, e_y, v_x, v_y, entrainment, journal_clearance_m)
        accel_x = (gas_fx + film_x + contact_x + rotor_mass_kg * omega**2 * pin_x) / rotor_mass_kg
        accel_y = (gas_fy + film_y + contact_y + rotor_mass_kg * omega**2 * pin_y) / rotor_mass_kg
        return [v_x, v_y, accel_x, accel_y]

    start_theta = grid[1]
    t_start = start_theta / omega
    period = 1.0 / geometry.frequency_hz
    t_end = t_start + revolutions * period
    t_eval = np.linspace(t_end - period, t_end, samples)
    t_eval[0] = max(t_eval[0], t_start)
    atol = np.array([1.0e-11, 1.0e-11, 1.0e-6, 1.0e-6])
    solution = solve_ivp(
        rhs,
        (t_start, t_end),
        [0.0, 0.0, 0.0, 0.0],
        method="BDF",
        t_eval=t_eval,
        rtol=rtol,
        atol=atol,
    )
    if not solution.success:
        raise RuntimeError(f"Sealing-contact integration failed: {solution.message}")

    angles = (omega * t_eval) % FULL_TURN_RAD
    bore_x = throw * np.sin(angles) + solution.y[0]
    bore_y = throw * np.cos(angles) + solution.y[1]
    penetration = np.hypot(bore_x, bore_y) - throw
    normal = np.array([contact_load(float(r)) for r in np.hypot(bore_x, bore_y)])
    slide = np.array([abs(contact_sliding_speed_m_s(geometry, float(a))) for a in angles])

    boundary = float(np.mean(friction_coefficient * normal * slide))
    mixed = float(
        np.mean(
            [
                _mixed_ehl_friction_force_n(
                    geometry,
                    float(n),
                    float(v),
                    roughness_m=roughness_m,
                    pressure_viscosity_pa=PRESSURE_VISCOSITY_COEFF_PA,
                    reduced_modulus_pa=E_PRIME_SEAL_PA,
                    viscosity_pa_s=LUBRICANT_VISCOSITY_PA_S,
                    boundary_coefficient=friction_coefficient,
                )
                * v
                for n, v in zip(normal, slide, strict=True)
            ]
        )
    )
    films = np.array(
        [
            ehl_film_thickness_m(geometry, float(n), float(v), reduced_modulus_pa=E_PRIME_SEAL_PA)
            for n, v in zip(normal, slide, strict=True)
        ]
    )
    loaded = np.isfinite(films) & (normal > 1.0)
    mean_film = float(films[loaded].mean()) if loaded.any() else float("inf")
    return SealContactOrbit(
        crank_angle_rad=tuple(float(a) for a in angles),
        normal_force_n=tuple(float(n) for n in normal),
        penetration_m=tuple(float(p) for p in penetration),
        sliding_speed_m_s=tuple(float(v) for v in slide),
        boundary_friction_power_w=boundary,
        mixed_ehl_friction_power_w=mixed,
        mean_normal_force_n=float(normal.mean()),
        peak_normal_force_n=float(normal.max()),
        max_penetration_m=float(penetration.max()),
        max_liftoff_m=float(-penetration.min()),
        contact_fraction=float(np.mean(normal > 1.0)),
        mean_ehl_film_thickness_m=mean_film,
        mean_film_parameter=mean_film / roughness_m,
        friction_coefficient=friction_coefficient,
        roughness_m=roughness_m,
    )
