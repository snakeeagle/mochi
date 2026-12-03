"""Reference solutions for the film solvers: long bearing, numerical short bearing.

One file per component (2026-10-04). Merged from: ``long_bearing``, ``reynolds_1d``.
Each section below starts with that module's original documentation.
"""

from __future__ import annotations

from dataclasses import dataclass
from math import atan2, hypot, isfinite

import numpy as np

from mochi.common.films import LUBRICANT_VISCOSITY_PA_S
from mochi.common.journal import JOURNAL_CLEARANCE_M, JOURNAL_LENGTH_M, JOURNAL_RADIUS_M

# ================================================================================================
# long_bearing -- Infinitely-long (Sommerfeld) journal-bearing analytical film force.
# ================================================================================================
# The **long-bearing** (axial-uniform) limit ``L/D -> inf``: the Poiseuille pressure
# escapes only *circumferentially* (``dp/dz ~ 0``), so the pressure is a 1-D function of
# the circumferential angle alone. This is the exact reduction the swing-bush **curved**
# film uses (:mod:`mochi.common.films`, Section 4.11), and the analytical counterpart -- at
# the opposite aspect ratio -- to the short-bearing Ocvirk model
# (:mod:`mochi.common.journal`, Section 4.9). It is the **closed-form benchmark** for
# ``arc_film``.
#
# Steady, pure entrainment (no squeeze). With the film measured from the maximum-film
# point, ``h(theta) = c(1 + eps cos theta)`` (thickest at ``theta = 0``, thinnest at
# ``theta = pi``), the exact **Sommerfeld pressure** is
#
#     p(theta) = (6 mu U R / c^2) * eps sin(theta) (2 + eps cos(theta))
#                                 / [(2 + eps^2)(1 + eps cos(theta))^2],
#
# ``U = 2 R Omega`` the mean surface speed for entrainment ``Omega`` (so ``ubar = U/2 =
# R Omega``, matching ``arc_film``'s ``entrainment_speed_rad_s``). Two textbook closures:
#
# * **full-Sommerfeld** -- keep ``p`` over the whole ``0..2pi``; by antisymmetry the load
#   is purely tangential (attitude ``90 deg``, radial load zero). Physical only for a
#   fully flooded, cavitation-free film.
# * **half-Sommerfeld (Gumbel)** -- clamp ``p >= 0``; only the converging half
#   ``0..pi`` carries load. The attitude angle is the pure-number invariant
#   ``tan(phi) = pi sqrt(1 - eps^2) / (2 eps)`` (independent of ``mu, U, R, L, c``).
#
# The load is the pressure resultant over the wetted arc (radius ``R``, axial length
# ``L``), reported in the natural frame: ``radial_force_n`` is the film force on the
# journal along the maximum-film direction (opposing the eccentricity, restoring, the
# same sense as ``arc_film``'s force on the piece); ``tangential_force_n`` is the
# cross-load. Because ``p`` is written from the exact closed form and only *integrated*
# numerically, this is an analytical reference independent of ``arc_film``'s
# finite-difference solve. See PHYSICS.md Section 4.11.


@dataclass(frozen=True, slots=True)
class LongBearingLoad:
    """Infinitely-long journal-bearing film load in the natural frame (SI units)."""

    radial_force_n: float  # along the maximum-film direction (opposes eccentricity)
    tangential_force_n: float
    magnitude_n: float
    attitude_angle_rad: float  # from the line of centres to the load, in (0, pi/2]
    max_pressure_pa: float
    min_film_thickness_m: float


def sommerfeld_pressure(
    eccentricity_ratio: float,
    theta_rad,
    *,
    radius_m: float,
    clearance_m: float,
    entrainment_speed_rad_s: float,
    viscosity_pa_s: float = LUBRICANT_VISCOSITY_PA_S,
):
    """Exact full-Sommerfeld long-bearing pressure at ``theta`` (from the max-film point).

    Accepts a scalar or array ``theta_rad`` and returns the same shape. This is the
    fully flooded (non-cavitated) pressure; the half-Sommerfeld field is
    ``max(p, 0)``.
    """

    eps = eccentricity_ratio
    theta = np.asarray(theta_rad, dtype=float)
    surface_speed = 2.0 * radius_m * entrainment_speed_rad_s
    prefactor = 6.0 * viscosity_pa_s * surface_speed * radius_m / clearance_m**2
    cos_t, sin_t = np.cos(theta), np.sin(theta)
    return (
        prefactor * eps * sin_t * (2.0 + eps * cos_t) / ((2.0 + eps**2) * (1.0 + eps * cos_t) ** 2)
    )


def long_bearing_load(
    eccentricity_ratio: float,
    entrainment_speed_rad_s: float,
    *,
    radius_m: float,
    length_m: float,
    clearance_m: float,
    viscosity_pa_s: float = LUBRICANT_VISCOSITY_PA_S,
    condition: str = "half",
    n_theta: int = 4001,
) -> LongBearingLoad:
    """Closed-form long-bearing film load by integrating the exact Sommerfeld pressure.

    ``condition="half"`` is the Gumbel (half-Sommerfeld) converging half ``0..pi``;
    ``"full"`` is the fully flooded ``0..2pi`` (radial load vanishes, attitude
    ``90 deg``). The pressure acts radially inward over ``dA = R L d theta``, so the
    force on the journal is ``F = -R L integral p (cos theta, sin theta) d theta`` --
    the same convention as :func:`mochi.common.films.arc_film_force`.
    """

    if not (0.0 <= eccentricity_ratio < 1.0):
        raise ValueError("Eccentricity ratio must be in [0, 1).")
    for name, value in (("radius", radius_m), ("length", length_m), ("clearance", clearance_m)):
        if not (value > 0.0):
            raise ValueError(f"Bearing {name} must be a positive length in metres.")
    if viscosity_pa_s <= 0.0:
        raise ValueError("Viscosity must be a positive value in Pa*s.")
    if condition not in ("half", "full"):
        raise ValueError("condition must be 'half' (Gumbel) or 'full' (Sommerfeld).")
    if n_theta < 16:
        raise ValueError("Need at least 16 circumferential samples.")

    upper = np.pi if condition == "half" else 2.0 * np.pi
    theta = np.linspace(0.0, upper, n_theta)
    pressure = sommerfeld_pressure(
        eccentricity_ratio,
        theta,
        radius_m=radius_m,
        clearance_m=clearance_m,
        entrainment_speed_rad_s=entrainment_speed_rad_s,
        viscosity_pa_s=viscosity_pa_s,
    )
    if condition == "half":
        pressure = np.maximum(pressure, 0.0)  # Gumbel cavitation (converging half only)

    scale = radius_m * length_m
    radial = -scale * float(np.trapezoid(pressure * np.cos(theta), theta))
    tangential = -scale * float(np.trapezoid(pressure * np.sin(theta), theta))
    return LongBearingLoad(
        radial_force_n=radial,
        tangential_force_n=tangential,
        magnitude_n=hypot(radial, tangential),
        attitude_angle_rad=atan2(abs(tangential), radial),
        max_pressure_pa=float(np.max(pressure)),
        min_film_thickness_m=clearance_m * (1.0 - eccentricity_ratio),
    )


def half_sommerfeld_attitude_rad(eccentricity_ratio: float) -> float:
    """Half-Sommerfeld long-bearing attitude angle ``atan(pi sqrt(1-eps^2)/(2 eps))``.

    The pure-number invariant that any correct long-bearing (Gumbel) solver must
    reproduce, independent of ``mu, U, R, L, c``.
    """

    eps = eccentricity_ratio
    if not (0.0 < eps < 1.0):
        raise ValueError("Eccentricity ratio must be in (0, 1).")
    from math import atan, sqrt

    return atan(np.pi * sqrt(1.0 - eps * eps) / (2.0 * eps))


# ================================================================================================
# reynolds_1d -- 1-D finite-width (short-bearing) Reynolds solver for the crank-pin journal film.
# ================================================================================================
# Step (i) of the Section 4.10 1D->2D ladder: numerically integrate the **axial**
# (short-bearing) Reynolds equation on a finite-difference grid with **Gumbel
# (half-Sommerfeld) cavitation**, and validate the result against the Section 4.9
# Ocvirk closed form. Dropping the circumferential pressure-flow term leaves, at each
# circumferential angle ``beta``, a 1-D axial problem
#
#     d/dz ( h^3/(12 mu) dp/dz ) = S(beta),
#     S(beta) = c ( eps_dot cos beta - eps Omega sin beta ),   p(+/- L/2) = 0,
#
# with the film thickness ``h(beta) = c (1 + eps cos beta)`` measured, as in Section
# 4.9, from the point of maximum film thickness. Because ``h`` does not vary along
# ``z`` for an aligned journal the axial solution is a parabola; solving it by a
# tridiagonal finite difference (exact for the quadratic) and integrating the
# pressure over the wetted surface **must reproduce the Ocvirk force**. The value of
# this rung is that it exercises the numerical machinery -- tridiagonal axial solve,
# cavitation clamp, and pressure-force integration -- that the later **2-D**
# (circumferential + axial + tilt) Reynolds solver reuses; here that machinery is
# checked against a closed form. The force is resolved, like Section 4.9, into a
# component along the line of centres (``F_e``, toward maximum film) and perpendicular
# (``F_t``):
#
#     F_e = - r oint ( int p dz ) cos beta d beta,
#     F_t = - r oint ( int p dz ) sin beta d beta.
#
# Geometry and lubricant default to the crank-pin journal (Section 4.7). Cavitation
# is Gumbel here to match the Section 4.9 pi-film; the physical Swift-Stieber
# boundary and the asymmetric/4 MPa reference (Section 4.10) belong to the 2-D rung.
# See PHYSICS.md Section 4.12.


@dataclass(frozen=True, slots=True)
class ShortBearingSolution:
    """Numerical short-bearing (1-D axial Reynolds) journal force (SI units).

    ``radial_force_n`` (``F_e``) is along the line of centres toward maximum film;
    ``tangential_force_n`` (``F_t``) is perpendicular -- the same convention as
    :func:`mochi.common.journal.short_bearing_force`.
    """

    eccentricity_ratio: float
    entrainment_speed_rad_s: float
    eccentricity_rate_per_s: float
    radial_force_n: float
    tangential_force_n: float
    magnitude_n: float
    n_circumferential: int
    n_axial: int


def _simpson(values: np.ndarray, step: float) -> np.ndarray:
    """Composite Simpson integral of ``values`` along axis 0 (odd sample count)."""

    n = values.shape[0]
    weights = np.ones(n)
    weights[1:-1:2] = 4.0
    weights[2:-1:2] = 2.0
    weights *= step / 3.0
    return np.tensordot(weights, values, axes=([0], [0]))


def solve_short_bearing_1d(
    eccentricity_ratio: float,
    entrainment_speed_rad_s: float,
    *,
    eccentricity_rate_per_s: float = 0.0,
    viscosity_pa_s: float = LUBRICANT_VISCOSITY_PA_S,
    radius_m: float = JOURNAL_RADIUS_M,
    length_m: float = JOURNAL_LENGTH_M,
    clearance_m: float = JOURNAL_CLEARANCE_M,
    n_circumferential: int = 720,
    n_axial: int = 41,
) -> ShortBearingSolution:
    """Solve the short-bearing (axial 1-D) Reynolds film numerically.

    Returns the journal force in the ``(F_e, F_t)`` convention of
    :func:`mochi.common.journal.short_bearing_force`, which it reproduces (Gumbel
    cavitation). ``n_axial`` must be odd (composite Simpson).
    """

    if not (isfinite(eccentricity_ratio) and 0.0 <= eccentricity_ratio < 1.0):
        raise ValueError("Eccentricity ratio must be finite and in [0, 1).")
    if not isfinite(entrainment_speed_rad_s):
        raise ValueError("Entrainment speed must be finite.")
    if not isfinite(eccentricity_rate_per_s):
        raise ValueError("Eccentricity rate must be finite.")
    if not isfinite(viscosity_pa_s) or viscosity_pa_s <= 0.0:
        raise ValueError("Viscosity must be a positive, finite value in Pa*s.")
    for name, value in (("radius", radius_m), ("length", length_m), ("clearance", clearance_m)):
        if not isfinite(value) or value <= 0.0:
            raise ValueError(f"Journal {name} must be a positive, finite length in metres.")
    if n_circumferential < 16:
        raise ValueError("The circumferential grid needs at least 16 points.")
    if n_axial < 5 or n_axial % 2 == 0:
        raise ValueError("The axial grid needs an odd number of points (>= 5) for Simpson.")

    beta = np.linspace(0.0, 2.0 * np.pi, n_circumferential, endpoint=False)
    cos_b, sin_b = np.cos(beta), np.sin(beta)
    film = clearance_m * (1.0 + eccentricity_ratio * cos_b)
    source = clearance_m * (
        eccentricity_rate_per_s * cos_b - eccentricity_ratio * entrainment_speed_rad_s * sin_b
    )
    # Axial ODE p'' = 12 mu S / h^3 (constant in z at each beta), p = 0 at z = +/- L/2.
    curvature = 12.0 * viscosity_pa_s * source / film**3  # (n_circumferential,)

    n_interior = n_axial - 2
    step = length_m / (n_axial - 1)
    tridiag = (
        np.diag(np.full(n_interior, -2.0))
        + np.diag(np.ones(n_interior - 1), 1)
        + np.diag(np.ones(n_interior - 1), -1)
    )
    rhs = (step * step * curvature)[None, :] * np.ones((n_interior, 1))
    interior = np.linalg.solve(tridiag, rhs)  # (n_interior, n_circumferential)

    pressure = np.zeros((n_axial, n_circumferential))
    pressure[1:-1, :] = interior
    np.maximum(pressure, 0.0, out=pressure)  # Gumbel (half-Sommerfeld) cavitation

    axial_integral = _simpson(pressure, step)  # (n_circumferential,)
    d_beta = 2.0 * np.pi / n_circumferential
    radial = -radius_m * d_beta * float(np.sum(axial_integral * cos_b))
    tangential = -radius_m * d_beta * float(np.sum(axial_integral * sin_b))

    return ShortBearingSolution(
        eccentricity_ratio=eccentricity_ratio,
        entrainment_speed_rad_s=entrainment_speed_rad_s,
        eccentricity_rate_per_s=eccentricity_rate_per_s,
        radial_force_n=radial,
        tangential_force_n=tangential,
        magnitude_n=float(np.hypot(radial, tangential)),
        n_circumferential=n_circumferential,
        n_axial=n_axial,
    )
