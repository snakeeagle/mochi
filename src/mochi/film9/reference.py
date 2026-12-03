"""Reference machine (J08/T02): kinematics, coupled orbit, validation harness.

One file per component (2026-10-04). Merged from: ``reference_swing``,
``reference_bush_dynamics``, ``reference_harness``.
Each section below starts with that module's original documentation.
"""

from __future__ import annotations

import pathlib
from dataclasses import dataclass, field
from math import asin, atan2, cos, pi, sin, sqrt

import numpy as np
from scipy.integrate import solve_ivp

from mochi.common.contact import (
    DEFAULT_ASPERITY,
    ROTOR_CYLINDER_FRICTION_COEFF,
    AsperityParams,
    hertz_line_contact_force_n,
)
from mochi.common.films import arc_film_force, flat_slider_film
from mochi.common.journal import _film_force_on_rotor
from mochi.common.rigid_body import cycle_sample_times, rigid_body_accelerations
from mochi.film9.dynamics import _curved_asperity_contact, _flat_asperity_contact

# ================================================================================================
# reference_swing -- Kinematics and blade gas load of the *reference* swing compressor (Tanaka rig).
# ================================================================================================
# This is the machine of the single-case film-thickness validation (see
# ``single_case_validation_plan.md``): a **Daikin-type swing** compressor, where the blade is
# integral with the roller and the bush pivots in a seat in the cylinder. That is the mirror of
# the machine this project models (fixed vane, bush riding in the rotor groove), so this module
# deliberately lives apart from :mod:`mochi.common.geometry` -- it exists to drive the *bush film
# module* with the reference machine's motion and load, not to model our compressor.
#
# Geometry from Tanaka et al. (2002) Purdue C10-4 Table 3 (rig) and the bush drawing of
# Tanaka et al. (2008) Trans. JSRAE 25(4) Fig.2; operating conditions from the 2008 standard
# case. Every value that is *not* in either paper is flagged in :class:`SwingReference` and is
# meant to be swept, not trusted.
#
# **Kinematics.** With the cylinder centre at the origin, the bush pivot fixed at distance
# ``a`` and the roller centre orbiting at the eccentricity ``e``,
#
#     rho(theta)   = sqrt(a^2 + e^2 - 2 a e cos theta)      (roller centre -> bush centre)
#     psi(theta)   = atan2(-e sin theta, a - e cos theta)   (blade swing angle)
#     ell(theta)   = rho - R_b - R_o                        (blade length exposed to the gas)
#
# ``ell`` runs from 0 at top dead centre to ``2e`` at bottom dead centre -- the blade stroke --
# which is the check :func:`SwingReference.validate` makes. The blade slides through the bush
# slot at ``U = d rho/dt`` and the bush swings with it at ``psi_dot``, so both the entrainment
# and the squeeze at the bush-blade film follow from these.
#
# **Gas load.** The chamber volumes come from the same true-geometry sweep this project uses
# elsewhere: at azimuth ``phi`` from the cylinder centre the roller surface sits at
# ``r(phi) = e cos(phi - phi_r) + sqrt(R_o^2 - e^2 sin^2(phi - phi_r))``, so the chamber area is
# ``(1/2) int (R_c^2 - r^2) dphi``. The compression chamber is then polytropic from suction
# until it reaches the discharge pressure. The blade carries the chamber pressure difference
# over its exposed length, giving the force and the moment about the bush pivot that the bush
# films must react.

MM = 1.0e-3


@dataclass(frozen=True)
class SwingReference:
    """Reference-machine geometry and operating point (SI units).

    Sourced values carry their citation; the rest are estimates to sweep.
    """

    # --- geometry, Tanaka 2002 Table 3 (rig) ---
    cylinder_radius_m: float = 22.0 * MM  # R_c
    roller_radius_m: float = 16.8 * MM  # R_o
    eccentricity_m: float = 5.2 * MM  # e = R_c - R_o
    bush_radius_m: float = 6.0 * MM  # R_b  (also J08 Fig.2 "R6")
    blade_thickness_m: float = 4.0 * MM  # blade width a
    axial_length_m: float = 25.0 * MM  # L_p (also J08 Fig.2 "25")

    # --- bush pad, J08 Fig.2 (dimensioned drawing) ---
    pad_length_m: float = 10.0 * MM  # bush flat height, along the sliding direction
    sensor_spacing_m: float = 4.5 * MM  # L in J08 Eq.(1); sensors at +/- L/2

    # --- operating point, J08 standard case ---
    suction_pressure_pa: float = 0.4e6
    discharge_pressure_pa: float = 1.6e6
    frequency_hz: float = 28.0
    polytropic_index: float = 1.18  # R410A, typical; sweep

    # --- ESTIMATED, not in either paper -- sweep these ---
    bush_pivot_distance_m: float = 28.0 * MM
    """Distance from the cylinder centre to the bush pivot, ``a``. **Estimated.** Neither
    paper gives it. Taken as ``R_c + R_b`` so the bush's inner surface is flush with the
    bore, which is the only placement that neither intrudes into the swept volume nor leaves
    a step. Sets the swing amplitude (``asin(e/a)`` ~ 10.7 deg), so sweep it."""

    @property
    def angular_speed_rad_s(self) -> float:
        return 2.0 * pi * self.frequency_hz

    @property
    def swing_amplitude_rad(self) -> float:
        """Peak blade/bush swing angle, ``asin(e/a)`` for ``a > e``."""
        return abs(np.arcsin(self.eccentricity_m / self.bush_pivot_distance_m))

    def validate(self) -> None:
        """Check the geometric identities the reference machine must satisfy."""
        if not abs((self.cylinder_radius_m - self.roller_radius_m) - self.eccentricity_m) < 1e-9:
            raise ValueError("Reference geometry: e must equal R_c - R_o.")
        if self.bush_pivot_distance_m <= self.eccentricity_m:
            raise ValueError("Bush pivot distance must exceed the eccentricity.")
        # The blade stroke must come out as 2e (TDC fully retracted, BDC fully extended).
        stroke = self.blade_exposure_m(pi) - self.blade_exposure_m(0.0)
        if abs(stroke - 2.0 * self.eccentricity_m) > 1e-9:
            raise ValueError(f"Blade stroke {stroke:.6e} m should be 2e.")
        if not (self.sensor_spacing_m < self.pad_length_m):
            raise ValueError("The sensors must sit inside the pad.")

    # ------------------------------------------------------------------
    # Kinematics
    # ------------------------------------------------------------------

    def roller_to_bush_m(self, theta: float) -> float:
        """``rho(theta)``: roller centre to bush pivot."""
        a, e = self.bush_pivot_distance_m, self.eccentricity_m
        return sqrt(a * a + e * e - 2.0 * a * e * cos(theta))

    def swing_angle_rad(self, theta: float) -> float:
        """Blade (and bush) swing angle about the bush pivot; zero at TDC/BDC."""
        a, e = self.bush_pivot_distance_m, self.eccentricity_m
        return atan2(-e * sin(theta), a - e * cos(theta))

    def blade_exposure_m(self, theta: float) -> float:
        """Blade length exposed to the gas: 0 at TDC, ``2e`` at BDC."""
        return self.roller_to_bush_m(theta) - self.bush_radius_m - self.roller_radius_m

    def slide_speed_m_s(self, theta: float) -> float:
        """``U = d rho/dt`` -- the blade sliding through the bush slot."""
        a, e = self.bush_pivot_distance_m, self.eccentricity_m
        return self.angular_speed_rad_s * a * e * sin(theta) / self.roller_to_bush_m(theta)

    def swing_rate_rad_s(self, theta: float) -> float:
        """``psi_dot`` -- the bush's own angular velocity in its seat."""
        a, e = self.bush_pivot_distance_m, self.eccentricity_m
        rho = self.roller_to_bush_m(theta)
        return self.angular_speed_rad_s * e * (e - a * cos(theta)) / (rho * rho)

    # ------------------------------------------------------------------
    # Chamber volumes and gas load
    # ------------------------------------------------------------------

    def chamber_area_m2(self, theta: float, n: int = 2001) -> float:
        """Crescent area swept between the blade and the contact point, at shaft angle theta.

        Integrates ``(1/2)(R_c^2 - r(phi)^2)`` over the azimuth from the blade to the roller
        contact, with ``r(phi)`` the roller surface seen from the cylinder centre.
        """
        rc, ro, e = self.cylinder_radius_m, self.roller_radius_m, self.eccentricity_m
        phi = np.linspace(0.0, theta, n) if theta > 0.0 else np.zeros(n)
        off = phi - theta  # azimuth relative to the roller-centre direction
        r = e * np.cos(off) + np.sqrt(np.maximum(ro * ro - e * e * np.sin(off) ** 2, 0.0))
        return 0.5 * float(np.trapezoid(rc * rc - r * r, x=phi)) if theta > 0.0 else 0.0

    def compression_pressure_pa(self, theta: float) -> float:
        """Polytropic compression from suction, capped at the discharge pressure.

        The compression chamber is the one closed off behind the blade; its volume shrinks
        from the full crescent at TDC to zero at TDC of the next turn.
        """
        full = self.chamber_area_m2(2.0 * pi)
        volume = self.chamber_area_m2(2.0 * pi - theta) if theta > 0.0 else full
        if volume <= 0.0:
            return self.discharge_pressure_pa
        ratio = full / volume
        p = self.suction_pressure_pa * ratio**self.polytropic_index
        return min(p, self.discharge_pressure_pa)

    def blade_gas_load(self, theta: float) -> tuple[float, float]:
        """``(force_n, moment_nm)`` the gas puts on the blade, about the bush pivot.

        The pressure difference across the blade acts over its exposed length ``ell`` and the
        axial length; its centroid sits ``R_b + ell/2`` from the bush pivot, which is the
        moment arm the bush films have to react.
        """
        ell = max(self.blade_exposure_m(theta), 0.0)
        d_p = self.compression_pressure_pa(theta) - self.suction_pressure_pa
        force = d_p * ell * self.axial_length_m
        arm = self.bush_radius_m + 0.5 * ell
        return force, force * arm

    def roller_gas_load(self, theta: float) -> tuple[float, float]:
        """World-frame gas force on the **roller outer surface**, ``(F_x, F_y)`` in newtons.

        The blade is not the only thing the gas pushes on, and it is by far the smaller of
        the two: the pressure difference also acts across the roller's whole outer diameter,
        which is ``2 R_o = 33.6`` mm against a blade exposure that never exceeds ``2e =
        10.4`` mm.

        **Absolute pressures, over the two arcs that actually exist.** A uniform pressure
        over a *closed* contour integrates to zero, so a difference-only form would be exact
        if the roller's outer surface were a full circle. It is not: the blade occupies
        ``2 asin(a/2R_o)`` = 13.7 deg of it, and over that gap the uniform part no longer
        cancels -- at the 1.6 MPa back pressure it is worth of order ``p a L`` = 160 N. So
        each arc is integrated at its own absolute pressure instead.

        The arcs meet at the roller-cylinder contact (azimuth ``theta`` from the roller
        centre) and at the two edges of the blade root (``psi -+ delta``). The compression
        chamber runs from the contact round to the blade, which is the span
        :meth:`compression_pressure_pa` takes its volume over.

        For an arc from ``b1`` to ``b2`` at absolute pressure ``p`` the inward load is

            F = -p R_o L (sin b2 - sin b1,  cos b1 - cos b2).

        Its moment about the roller centre is zero -- every normal on a circular arc passes
        through the centre -- so the roller needs no extra moment term for this load.
        """

        psi = self.swing_angle_rad(theta)
        delta = asin(min(0.5 * self.blade_thickness_m / self.roller_radius_m, 1.0))
        scale = -self.roller_radius_m * self.axial_length_m

        def arc(start: float, end: float, pressure: float) -> tuple[float, float]:
            return (
                scale * pressure * (sin(end) - sin(start)),
                scale * pressure * (cos(start) - cos(end)),
            )

        suction = arc(psi + delta, theta, self.suction_pressure_pa)
        compression = arc(theta, 2.0 * pi + psi - delta, self.compression_pressure_pa(theta))
        return suction[0] + compression[0], suction[1] + compression[1]


# ================================================================================================
# reference_bush_dynamics -- Nine-DOF roller + two-piece bush dynamics for the reference
#   (J08/T02) swing rig.
# ================================================================================================
# This is :mod:`mochi.film9.dynamics` rewritten for the **reference machine**, so
# that the
# J08 validation is solved with the same formulation as the machine this project models rather
# than with a reduced one. The 2026-08-14 harness (:mod:`mochi.film9.reference`) collapsed
# the rig to four freedoms -- one bush, one bush translation, no roller attitude -- and the
# collapse is what made its agreement meaningless: with a single positional freedom the bush
# can only move **along** the load line, and a journal film's load capacity there is exactly
# zero by symmetry. What held the bush up instead was a pair of algebraic limiters.
#
# T02's own nomenclature says the rig has the same topology this model gives it: ``P0``/``P1``
# (suction-side bush against cylinder / against blade), ``P2``/``P3`` (discharge-side bush),
# contact forces ``F1``-``F4`` at the two edges of each bush, a piston attitude angle ``alpha``
# and an eccentricity ratio ``eps``. The introduction calls them "oscillatory motion bushes",
# plural. The 2026-08-14 harness modelled one of the two.
#
# **The nine freedoms**, mirroring ``rotor_bush_dynamics`` one for one:
#
# ======  ==========================================  ==========================================
# state   this module (reference rig)                 rotor_bush_dynamics (this project)
# ======  ==========================================  ==========================================
# 0, 1    roller centre - crank pin centre ``e_j``    rotor bore eccentricity ``e_j``
# 2       roller attitude deviation ``dphi_r``        rotor attitude deviation ``dphi_r``
# 3-5     suction piece centre + attitude             IN piece centre + attitude
# 6-8     discharge piece centre + attitude           OUT piece centre + attitude
# ======  ==========================================  ==========================================
#
# **Geometry.** The two pieces are circular segments of one disc: radius ``R_b`` = 6 mm, chord
# at ``R_b - H`` = 2 mm from the centre, segment height ``H`` = 4 mm (J08 Fig.2). Their chords
# face each other 4 mm apart, which is the blade width, so the nominal slot is a zero-clearance
# fit and the flat clearance comes from the pair being pushed apart. Each piece's arc centre
# therefore sits ``c_flat`` off the seat centre, and **that same offset is its curved-film
# eccentricity** -- the two clearances are one geometry, as they are in production
# (``flat_gap`` / ``curved_gap``), not two independent swept numbers.
#
# **Pressure frame.** Everything is referenced to the bush's immersion pressure, which J08
# states is the back pressure and equal to the discharge pressure. In that frame every surface
# the model does not resolve sits at exactly zero and telescopes out of the contour integral,
# so only the two films carry a term. The pads differ: the suction piece's outboard end opens
# to the suction chamber (a constant ``p_s - p_back``), the discharge piece's to the
# compression chamber (``p_c(theta) - p_back``, time varying). The 2026-08-14 harness had only
# the first of those.

STEEL_DENSITY_KG_M3 = 7850.0

#: Sides, as production names them: +1 is the suction piece, -1 the discharge piece. The two
#: are mirror images about the blade, exactly as IN/OUT are about the vane, so anything
#: measured ACROSS the blade carries this factor and anything ALONG it does not.
SUCTION, DISCHARGE = 1.0, -1.0

#: Boundary friction coefficients, T02 Table 2 (read from the paper: mu_c = mu_p = 0.15).
MU_BLADE = 0.15
MU_SEAT = 0.15

#: Regularisation speed for the boundary-friction direction, the same device
#: ``rotor_bush_dynamics`` uses: Coulomb friction is discontinuous at zero sliding speed and
#: both pairs reverse twice a revolution.
_FRICTION_SLIDE_REF_M_S = 1.0e-3  # pad slides on the blade at up to ~0.90 m/s
#: The seat pair reverses too -- the bush swings +-10.7 deg in its seat, so its relative
#: spin passes through zero twice a revolution exactly as the pad's slide does. Production
#: regularises both; this module regularised only the pad until now.
_FRICTION_SPIN_REF_RAD_S = 1.0e-2  # bush swings in its seat at up to ~40 rad/s

#: Where the film arithmetic stops and contact takes over, as in production.
_MIN_FILM_M = 0.05e-6

#: Width over which the roller-cylinder contact switches on, the same smoothing production
#: uses. Without it the Hertz reaction has a kink at first touch and the integrator stalls.
_CONTACT_SMOOTHING_M = 3.0e-8


@dataclass(frozen=True, slots=True)
class RigGeometry:
    """Rig geometry and the three clearances, in one place.

    ``flat_clearance_m`` is the nominal gap between one piece's chord and the blade face;
    it is also how far that piece's arc centre sits off the seat centre, so it sets the
    curved eccentricity too. ``seat_clearance_m`` is the radial gap between the piece's
    6 mm outer radius and the seat bore.
    """

    reference: SwingReference = field(default_factory=SwingReference)
    flat_clearance_m: float = 20.0e-6
    seat_clearance_m: float = 40.0e-6
    journal_clearance_m: float = 20.0e-6
    pad_length_m: float = 8.0e-3
    segment_height_m: float = 4.0e-3
    viscosity_pa_s: float = 2.8e-3
    #: Roller bore radius. **Invented**: no source gives it, and the journal's load capacity
    #: goes as its cube (docs/reference_bush_validation.md section 4 item 6).
    roller_bore_fraction: float = 0.45

    @property
    def bush_radius_m(self) -> float:
        return self.reference.bush_radius_m

    @property
    def chord_offset_m(self) -> float:
        """``d_f``: arc centre to chord, ``R_b - H`` = 2 mm."""

        return self.bush_radius_m - self.segment_height_m

    @property
    def segment_half_angle_rad(self) -> float:
        """Half the arc the curved face actually spans, ``arccos((R_b - H)/R_b)`` = 70.53 deg."""

        return float(np.arccos(self.chord_offset_m / self.bush_radius_m))

    @property
    def roller_bore_m(self) -> float:
        return self.roller_bore_fraction * self.reference.roller_radius_m

    def piece_mass_properties(self) -> tuple[float, float, float]:
        """``(mass, inertia about the arc centre, CM offset from it)`` for one segment.

        Closed forms over the true shape, not a disc: the 2026-08-14 harness used
        ``M R^2 / 2``, which is 16.9 % below the true polar inertia (equivalently, the true
        value is 20.3 % above the disc's), and put the CM on the arc centre (it is 3.66 mm
        off, which is the whole translation-rotation coupling).
        """

        radius, chord = self.bush_radius_m, self.chord_offset_m
        alpha = self.segment_half_angle_rad
        height = self.reference.axial_length_m
        area = radius**2 * alpha - chord * np.sqrt(max(radius**2 - chord**2, 0.0))
        mass = STEEL_DENSITY_KG_M3 * area * height
        sin_a = np.sin(alpha)
        cm = 4.0 * radius * sin_a**3 / (3.0 * (2.0 * alpha - np.sin(2.0 * alpha)))
        x = np.linspace(chord, radius, 2001)
        y = np.sqrt(np.maximum(radius**2 - x * x, 0.0))
        inertia = STEEL_DENSITY_KG_M3 * height * 2.0 * float(np.trapezoid(x**2 * y + y**3 / 3.0, x))
        return float(mass), float(inertia), float(cm)

    def roller_mass_properties(self) -> tuple[float, float]:
        """``(mass, polar inertia about the roller centre)`` for the annular roller.

        The blade's own mass is not added: it is a 4 mm x ~10 mm bar against a 33.6 mm
        annulus, and carrying it would need a blade length the drawings do not give.
        """

        outer, bore = self.reference.roller_radius_m, self.roller_bore_m
        height = self.reference.axial_length_m
        mass = STEEL_DENSITY_KG_M3 * np.pi * (outer**2 - bore**2) * height
        inertia = 0.5 * mass * (outer**2 + bore**2)
        return float(mass), float(inertia)


@dataclass(frozen=True, slots=True)
class RigOrbit:
    """What one converged revolution of the rig reports."""

    crank_angle_deg: np.ndarray
    film_upper_um: np.ndarray
    film_lower_um: np.ndarray
    tilt_deg: np.ndarray
    piece_centre_gap_um: np.ndarray
    seat_eccentricity_ratio: np.ndarray
    journal_eccentricity_ratio: np.ndarray
    flat_asperity_load_n: np.ndarray
    seat_asperity_load_n: np.ndarray


def _pad_equilibrium(geo: RigGeometry, theta: float, asperity: AsperityParams, n_s: int):
    """``(gap, tilt)`` where one pad's own normal force and moment both vanish.

    The integrator needs this because the nominal pose is nowhere near equilibrium and the
    piece's polar inertia is 1.4e-7 kg m^2: the gas ramp alone applies ~0.16 N.m about the
    pad centre (analytically ``|dp| L_f^2 H / 12``), which is 1e6 rad/s^2 of angular
    acceleration, and with the centre of mass 3.66 mm off the arc centre that rotation drags
    the translation with it. Started at the nominal 20 um parallel gap the pieces reach the
    seat wall in 2 ms; started here they begin where the film can hold them.

    Balanced against the **pad alone**, not the whole piece. The seat contributes little at
    moderate eccentricity and including it would make this a five-unknown problem for no
    gain: the integrator only needs a starting point, not the answer.
    """

    from scipy.optimize import brentq

    ref = geo.reference
    slide = -ref.slide_speed_m_s(theta)
    gauge = ref.suction_pressure_pa - ref.discharge_pressure_pa

    def pad(gap: float, tilt: float):
        film = flat_slider_film(
            geo.flat_clearance_m - gap,
            tilt,
            0.0,
            0.0,
            slide,
            length_m=geo.pad_length_m,
            height_m=ref.axial_length_m,
            clearance_m=geo.flat_clearance_m,
            viscosity_pa_s=geo.viscosity_pa_s,
            n_s=n_s,
            pressure_start_pa=gauge,
            pressure_end_pa=0.0,
            cavitation_pressure_pa=-ref.discharge_pressure_pa,
            min_film_m=_MIN_FILM_M,
        )
        contact_n, contact_m = _flat_asperity_contact(
            geo.flat_clearance_m - gap,
            tilt,
            geo.flat_clearance_m,
            asperity,
            geo.pad_length_m,
            ref.axial_length_m,
            n_s,
        )
        # The piece is not held by its pad alone: whatever the pad pushes out with, the seat
        # has to push back, and the seat only develops that reaction at high eccentricity.
        # Balancing the pad on its own finds a 3.3 um film with 110 N left over, which is not
        # a state the piece can sit in.
        seat = arc_film_force(
            gap,
            0.0,
            0.0,
            0.0,
            ref.swing_rate_rad_s(theta),
            beta_start_rad=-geo.segment_half_angle_rad,
            beta_end_rad=geo.segment_half_angle_rad,
            radius_m=geo.bush_radius_m,
            length_m=ref.axial_length_m,
            clearance_m=geo.seat_clearance_m,
            viscosity_pa_s=geo.viscosity_pa_s,
            n_beta=101,
            cavitation_pressure_pa=-ref.discharge_pressure_pa,
            min_film_m=_MIN_FILM_M,
        )
        seat_cx, _, _ = _curved_asperity_contact(
            gap,
            0.0,
            -geo.segment_half_angle_rad,
            geo.segment_half_angle_rad,
            geo.bush_radius_m,
            ref.axial_length_m,
            geo.seat_clearance_m,
            asperity,
            101,
        )
        return (
            film.normal_force_n + contact_n + seat.force_x_n + seat_cx,
            film.moment_nm + contact_m,
        )

    def tilt_for_zero_moment(gap: float) -> float | None:
        """A **parallel** pad makes no pressure at all, so the wedge is not optional here:
        at zero tilt the gas ramp's moment stands alone and spins the piece."""

        limit = 0.7 * gap / (0.5 * geo.pad_length_m)
        grid = np.linspace(-limit, limit, 25)
        moments = [pad(gap, float(t))[1] for t in grid]
        for left, right, m_l, m_r in zip(
            grid[:-1], grid[1:], moments[:-1], moments[1:], strict=True
        ):
            if m_l == 0.0 or m_l * m_r < 0.0:
                return float(brentq(lambda t, g=gap: pad(g, t)[1], left, right, xtol=1e-12))
        return None

    # Only a narrow window has an equilibrium at all. Above ~0.3 c_flat the pad has no
    # tilt that zeroes its moment -- it sits parallel, makes no hydrodynamic pressure, and
    # the gas ramp's moment stands alone -- so a piece that drifts out there spins. The
    # window is where the net force crosses zero, between the wedge pushing the piece off
    # the blade and the ramp pulling it on.
    gaps = np.linspace(0.05 * geo.flat_clearance_m, 0.35 * geo.flat_clearance_m, 40)
    previous = None
    for gap in gaps:
        tilt = tilt_for_zero_moment(float(gap))
        if tilt is None:
            continue
        force = pad(float(gap), tilt)[0]
        if previous is not None and previous[1] * force < 0.0:
            # Bracketed the force root. Take the thinner side: it is the one where a tilt
            # root still exists, which is what keeps the attitude equation well posed.
            return previous[0], previous[2]
        previous = (float(gap), force, tilt)
    if previous is not None:
        return previous[0], previous[2]
    return 0.3 * geo.flat_clearance_m, 0.0


def _cross_z(r, force) -> float:
    """``(r x F)_z`` for planar vectors. NumPy 2 dropped the 2-D cross product."""

    return float(r[0] * force[1] - r[1] * force[0])


def _unit(angle: float) -> tuple[np.ndarray, np.ndarray]:
    """``(rho_hat, n_hat)``: along the blade, and across it (the direction the gap opens)."""

    rho = np.array([np.cos(angle), np.sin(angle)])
    return rho, np.array([-rho[1], rho[0]])


def integrate_rig_orbit(
    geometry: RigGeometry | None = None,
    *,
    revolutions: int = 5,
    samples: int = 144,
    angles_deg: np.ndarray | None = None,
    asperity: AsperityParams = DEFAULT_ASPERITY,
    tangential_forces: bool = True,
    cm_coupling: bool = True,
    n_s: int = 121,
    n_beta: int = 101,
    rtol: float = 1.0e-5,
    start_theta: float = 0.5 * np.pi,
    method: str = "Radau",
) -> RigOrbit | None:
    """Integrate the nine-DOF rig to its periodic orbit. ``None`` if it does not converge.

    ``start_theta`` defaults to 90 deg rather than TDC for a concrete reason: the blade's
    sliding speed is ``omega a e sin(theta) / rho``, so at ``theta = 0`` it is **exactly
    zero** and the pads have no entrainment and no load capacity at all -- while the gas
    ramp is already pressing on them at full strength. Starting there asks the integrator
    to resolve a collapse, not an orbit. Production makes the same choice for its own
    reason (the first angle clear of the seal-over seam).
    """

    geo = RigGeometry() if geometry is None else geometry
    ref = geo.reference
    omega = ref.angular_speed_rad_s
    pivot = np.array([ref.bush_pivot_distance_m, 0.0])
    back_pa = ref.discharge_pressure_pa
    eta = geo.viscosity_pa_s
    height = ref.axial_length_m
    radius = geo.bush_radius_m
    half_arc = geo.segment_half_angle_rad
    blade_half = 0.5 * ref.blade_thickness_m
    chord = geo.chord_offset_m

    piece_mass, piece_inertia, cm_offset = geo.piece_mass_properties()
    roller_mass, roller_inertia = geo.roller_mass_properties()

    def reference_attitude(theta: float) -> tuple[float, float, float]:
        """Prescribed blade angle and its first two derivatives in time."""

        step = 1.0e-6
        psi = ref.swing_angle_rad(theta)
        rate = ref.swing_rate_rad_s(theta)
        accel = (
            (ref.swing_rate_rad_s(theta + step) - ref.swing_rate_rad_s(theta - step))
            / (2.0 * step)
            * omega
        )
        return psi, rate, accel

    def piece_loads(
        side,
        centre,
        centre_vel,
        phi,
        phi_dot,
        roller_c,
        roller_v,
        psi_r,
        psi_r_dot,
        chamber_gauge,
        slide,
    ):
        """Every force and moment on one piece, plus its reaction on the roller."""

        rho_p, n_p = _unit(psi_r)  # blade frame: the pad plane is spanned by rho_p
        # --- flat film against the blade -------------------------------------------------
        # Signed offset of the piece's arc centre from the blade centreline, on its own side.
        offset = side * float((centre - roller_c) @ n_p)
        gap = offset + (chord - blade_half)
        # The squeeze rate is the piece against the **blade material point under the pad**,
        # not against the roller centre. The roller centre sweeps at the crank speed
        # (0.915 m/s here) and its component across the blade is 0.167 m/s, but the blade is
        # rigid and rotating, and that rotation cancels the sweep exactly at the pivot --
        # which is the kinematic constraint that defines the swing angle in the first place.
        # Using the centre's velocity instead leaves 0.167 m/s of spurious squeeze, worth
        # 146 kN on a 3.6 um film.
        lever = centre - roller_c
        blade_vel = roller_v + psi_r_dot * np.array([-lever[1], lever[0]])
        gap_rate = side * float((centre_vel - blade_vel) @ n_p)
        # The pad's sliding speed is the RELATIVE speed of the two surfaces along the blade,
        # not the prescribed ``d rho/dt``. Production uses the piece's own state velocity for
        # the same reason. It matters here for more than tidiness: the prescribed form goes
        # through zero exactly at TDC and BDC by construction, which plants a Coulomb
        # reversal at a fixed crank angle and stalls the integrator there. The relative form
        # is state-dependent, so the crossing moves with the solution instead of being nailed
        # to a fixed angle, and the piece's own travel along the blade is finally counted.
        slide_rel = float((blade_vel - centre_vel) @ rho_p)
        tilt = side * (phi - psi_r)
        tilt_rate = side * (phi_dot - psi_r_dot)
        flat = flat_slider_film(
            geo.flat_clearance_m - gap,
            tilt,
            -gap_rate,
            tilt_rate,
            slide_rel,
            length_m=geo.pad_length_m,
            height_m=height,
            clearance_m=geo.flat_clearance_m,
            viscosity_pa_s=eta,
            n_s=n_s,
            pressure_start_pa=chamber_gauge,
            pressure_end_pa=0.0,
            cavitation_pressure_pa=-back_pa,
            min_film_m=_MIN_FILM_M,
        )
        film_normal = flat.normal_force_n
        film_shear = flat.shear_force_n
        film_moment = flat.moment_nm
        flat_contact_n, flat_contact_m = _flat_asperity_contact(
            geo.flat_clearance_m - gap,
            tilt,
            geo.flat_clearance_m,
            asperity,
            geo.pad_length_m,
            height,
            n_s,
        )
        # Normal force pushes the piece off the blade, i.e. along +side*n_p.
        normal = film_normal + flat_contact_n
        force = side * normal * n_p
        # Moment about the piece's arc centre: the pad moment plus the transfer of the
        # normal resultant through the chord offset (the pad plane is chord from O_p).
        moment = side * (film_moment + flat_contact_m)

        # --- curved film and contact against the seat -----------------------------------
        ecc = centre - pivot
        ecc_dot = centre_vel
        outward = side * np.array([-np.sin(phi), np.cos(phi)])
        beta_c = float(np.arctan2(outward[1], outward[0]))
        # The seat film is NOT sealed at both ends. The piece is a half-disc whose chord
        # faces the blade, so its two arc corners sit on the blade line: one of them is at
        # the bore-side chamber-side opening of the pocket, open to this piece's own chamber, and
        # the other
        # is buried in the cylinder wall at the back pressure. Which corner is the bore-side
        # one flips with the piece, because the two are mirror images about the blade.
        #
        # Leaving both ends at the back pressure -- as the first draft of this module did,
        # and as the 2026-08-14 harness did -- gives the seat film no gas boundary at all.
        seat_gas_start = 0.0 if side > 0.0 else chamber_gauge
        seat_gas_end = chamber_gauge if side > 0.0 else 0.0
        seat = arc_film_force(
            float(ecc[0]),
            float(ecc[1]),
            float(ecc_dot[0]),
            float(ecc_dot[1]),
            phi_dot,
            beta_start_rad=beta_c - half_arc,
            beta_end_rad=beta_c + half_arc,
            pressure_start_pa=seat_gas_start,
            pressure_end_pa=seat_gas_end,
            radius_m=radius,
            length_m=height,
            clearance_m=geo.seat_clearance_m,
            viscosity_pa_s=eta,
            n_beta=n_beta,
            cavitation_pressure_pa=-back_pa,
            min_film_m=_MIN_FILM_M,
        )
        seat_cx, seat_cy, seat_load = _curved_asperity_contact(
            float(ecc[0]),
            float(ecc[1]),
            beta_c - half_arc,
            beta_c + half_arc,
            radius,
            height,
            geo.seat_clearance_m,
            asperity,
            n_beta,
        )
        force = force + np.array([seat.force_x_n + seat_cx, seat.force_y_n + seat_cy])
        moment = moment + seat.shear_moment_nm

        # --- friction, fed back as forces the way production does -------------------------
        if tangential_forces:
            # Along the blade. ``shear_force_n`` already carries Couette AND the Poiseuille
            # half of the wall shear; the boundary term is T02 Table 2's mu_p = 0.15 on the
            # asperity load, regularised because the pad reverses twice a revolution.
            drag = film_shear
            boundary = (
                MU_BLADE
                * abs(flat_contact_n)
                * (-slide_rel / np.hypot(slide_rel, _FRICTION_SLIDE_REF_M_S))
            )
            tangential = (drag + boundary) * rho_p
            force = force + tangential
            # The traction acts on the chord, which sits ``chord`` off the arc centre along
            # the piece's own outward normal, so it torques the piece about O_p.
            moment = moment + _cross_z(side * chord * n_p, tangential)
            # The seat's Couette traction is a real in-plane force on a partial arc running
            # eccentric, not just a torque (mochi.common.films says why).
            force = force + np.array([seat.shear_force_x_n, seat.shear_force_y_n])
            # Boundary friction on the seat, which this module was missing entirely. The
            # seat is stationary, so the surface moves at ``-phi_dot`` relative to the piece;
            # the traction is the contact resultant turned 90 deg into the drag direction.
            # The MOMENT uses the distributed load, not the resultant: friction acts on every
            # element whichever way its normal points, so the radial cancellation that shrinks
            # the resultant says nothing about how much friction there is.
            spin_drag = -phi_dot / float(np.hypot(phi_dot, _FRICTION_SPIN_REF_RAD_S))
            force = force + spin_drag * MU_SEAT * np.array([seat_cy, -seat_cx])
            moment = moment + spin_drag * MU_SEAT * seat_load * radius
        return force, moment, flat, seat, flat_contact_n, seat_load, gap, tilt

    def rhs(t, state):
        theta = omega * t
        psi_ref, psi_rate_ref, psi_accel_ref = reference_attitude(theta)
        e_j = np.array(state[0:2])
        dphi_r = state[2]
        psi_r = psi_ref + dphi_r
        psi_r_dot = psi_rate_ref + state[11]
        pin = ref.eccentricity_m * np.array([np.cos(theta), np.sin(theta)])
        pin_vel = ref.eccentricity_m * omega * np.array([-np.sin(theta), np.cos(theta)])
        roller_c = pin + e_j
        roller_v = pin_vel + np.array(state[9:11])

        slide = -ref.slide_speed_m_s(theta)
        suction_gauge = ref.suction_pressure_pa - back_pa
        discharge_gauge = ref.compression_pressure_pa(theta) - back_pa

        total_on_roller = np.zeros(2)
        moment_on_roller = 0.0
        out = []
        for index, (side, gauge) in enumerate(
            ((SUCTION, suction_gauge), (DISCHARGE, discharge_gauge))
        ):
            base = 3 + 3 * index
            centre = np.array(state[base : base + 2])
            phi = state[base + 2]
            centre_vel = np.array(state[9 + base : 9 + base + 2])
            phi_dot = state[9 + base + 2]
            force, moment, flat, seat, contact_n, seat_load, gap, tilt = piece_loads(
                side,
                centre,
                centre_vel,
                phi,
                phi_dot,
                roller_c,
                roller_v,
                psi_r,
                psi_r_dot,
                gauge,
                slide,
            )
            cm_dir = side * np.array([-np.sin(phi), np.cos(phi)])
            offset = cm_offset * cm_dir if cm_coupling else np.zeros(2)
            ax, ay, alpha = rigid_body_accelerations(
                piece_mass,
                piece_inertia,
                float(force[0]),
                float(force[1]),
                float(moment),
                float(offset[0]),
                float(offset[1]),
                float(phi_dot),
            )
            out.append((ax, ay, alpha))
            # Reaction on the roller, and its moment about the roller centre.
            total_on_roller = total_on_roller - force
            lever = pivot - roller_c
            moment_on_roller = moment_on_roller - _cross_z(lever, force)

        # --- roller ----------------------------------------------------------------------
        gas_blade, _ = ref.blade_gas_load(theta)
        rho_p, n_p = _unit(psi_r)
        total_on_roller = total_on_roller + gas_blade * n_p
        # The blade load acts on the exposed stretch between the bush and the roller, whose
        # centroid sits ``R_b + ell/2`` from the pivot back along the blade. About the ROLLER
        # centre that is a real moment; ``blade_gas_load`` reports it about the pivot, which
        # is not the point this body's equation is written about.
        exposure = max(ref.blade_exposure_m(theta), 0.0)
        blade_centroid = pivot - (radius + 0.5 * exposure) * rho_p
        moment_on_roller = moment_on_roller + _cross_z(blade_centroid - roller_c, gas_blade * n_p)
        roller_gx, roller_gy = ref.roller_gas_load(theta)
        total_on_roller = total_on_roller + np.array([roller_gx, roller_gy])
        # --- roller against the cylinder bore: Hertz line contact ------------------------
        # The rig has the same rolling-piston geometry this project's machine does --
        # R_c - R_o = 22.0 - 16.8 = 5.2 mm is exactly the throw e -- so the roller just
        # kisses the bore at every crank angle and the penetration is whatever the journal
        # clearance lets the centre wander. Leaving it out, as the first draft of this module
        # did, leaves the roller held by its crank-pin film alone against a 961 N gas load on
        # its own outer diameter.
        centre_radius = float(np.hypot(roller_c[0], roller_c[1]))
        if centre_radius > 0.0:
            normal_c = roller_c / centre_radius
            tangent_c = np.array([-normal_c[1], normal_c[0]])
            overlap = centre_radius + ref.roller_radius_m - ref.cylinder_radius_m
            softened = 0.5 * (overlap + float(np.hypot(overlap, _CONTACT_SMOOTHING_M)))
            seal_load = hertz_line_contact_force_n(softened, height)
            total_on_roller = total_on_roller - seal_load * normal_c
            # The contact point rides the roller, so its speed carries the swing as well as
            # the orbit: v = v_roller . t + psi_dot R_o (PHYSICS.md 4.15).
            seal_slide = float(roller_v @ tangent_c) + psi_r_dot * ref.roller_radius_m
            seal_friction = -(
                ROTOR_CYLINDER_FRICTION_COEFF
                * seal_load
                * seal_slide
                / float(np.hypot(seal_slide, _FRICTION_SLIDE_REF_M_S))
            )
            total_on_roller = total_on_roller + seal_friction * tangent_c
            moment_on_roller = moment_on_roller + seal_friction * ref.roller_radius_m

        jx, jy = _film_force_on_rotor(
            float(e_j[0]),
            float(e_j[1]),
            float(state[9]),
            float(state[10]),
            0.5 * omega,
            geo.journal_clearance_m,
            viscosity_pa_s=eta,
            radius_m=geo.roller_bore_m,
            length_m=height,
        )
        total_on_roller = total_on_roller + np.array([jx, jy])
        rax, ray, ralpha = rigid_body_accelerations(
            roller_mass,
            roller_inertia,
            float(total_on_roller[0]),
            float(total_on_roller[1]),
            float(moment_on_roller),
            0.0,
            0.0,
            float(psi_r_dot),
        )
        # e_j'' = a_roller - a_pin (the pin's own centripetal acceleration).
        pin_accel = -(omega**2) * pin
        derivs = [
            *state[9:18],
            rax - pin_accel[0],
            ray - pin_accel[1],
            ralpha - psi_accel_ref,
            *[value for triple in out for value in triple],
        ]
        return derivs

    period = 1.0 / ref.frequency_hz
    end = revolutions * period
    t_start = start_theta / omega
    times = cycle_sample_times(t_start + end, period, samples, t_start)

    gap0, tilt0 = _pad_equilibrium(geo, start_theta, asperity, n_s)
    psi0, rate0, _ = reference_attitude(start_theta)
    rho0, n0 = _unit(psi0)
    state0 = np.zeros(18)
    for index, side in enumerate((SUCTION, DISCHARGE)):
        base = 3 + 3 * index
        centre = pivot + side * gap0 * n0
        state0[base : base + 2] = centre
        state0[base + 2] = psi0 + side * tilt0
        # Start each piece riding the blade, so the squeeze films begin unloaded -- the same
        # reason production starts its pieces at the groove velocity. The nominal centre is
        # ``pivot + side*c_flat*n(psi)``, so its velocity is ``-side*c_flat*psi_dot*rho``.
        state0[9 + base : 9 + base + 2] = -side * gap0 * rate0 * rho0
        state0[9 + base + 2] = rate0
    atol = np.full(18, 1.0e-11)
    atol[2] = 1.0e-9
    atol[9:18] = 1.0e-6
    # ``method`` is a real choice here, not a default worth inheriting. BDF is a MULTISTEP
    # method: it predicts from a polynomial through previous steps, and when the solution
    # changes character abruptly -- which is what a contact engaging does -- that history is
    # wrong, the order collapses and the step thrashes. Radau is a one-step implicit
    # Runge-Kutta (L-stable, stiffly accurate), so it carries no history to invalidate.
    #
    # A Jacobian sparsity pattern was tried and does nothing: the three roller rows depend on
    # all eighteen columns, so no two columns can share a finite-difference group and the
    # pattern degenerates to the dense one.
    try:
        solution = solve_ivp(
            rhs, (t_start, t_start + end), state0, method=method, t_eval=times, rtol=rtol, atol=atol
        )
    except Exception:
        return None
    if not solution.success or not np.all(np.isfinite(solution.y)):
        return None
    return _report(geo, solution, times, angles_deg, asperity, n_s, n_beta)


def _report(geo, solution, times, angles_deg, asperity, n_s, n_beta) -> RigOrbit:
    """Turn the converged states into the quantities J08 reports."""

    ref = geo.reference
    omega = ref.angular_speed_rad_s
    pivot = np.array([ref.bush_pivot_distance_m, 0.0])
    sensor = 0.5 * ref.sensor_spacing_m
    blade_half = 0.5 * ref.blade_thickness_m
    chord = geo.chord_offset_m

    gaps, tilts, seat_eps, journal_eps = [], [], [], []
    for column, t in enumerate(times):
        theta = omega * t
        state = solution.y[:, column]
        psi_r = ref.swing_angle_rad(theta) + state[2]
        _, n_p = _unit(psi_r)
        pin = ref.eccentricity_m * np.array([np.cos(theta), np.sin(theta)])
        roller_c = pin + state[0:2]
        centre = np.array(state[3:5])
        phi = state[5]
        offset = SUCTION * float((centre - roller_c) @ n_p)
        gaps.append(offset + (chord - blade_half))
        tilts.append(SUCTION * (phi - psi_r))
        seat_eps.append(float(np.hypot(*(centre - pivot))) / geo.seat_clearance_m)
        journal_eps.append(float(np.hypot(*state[0:2])) / geo.journal_clearance_m)

    gaps = np.asarray(gaps)
    tilts = np.asarray(tilts)
    angle = np.degrees(omega * times) % 360.0
    order = np.argsort(angle)
    if angles_deg is None:
        angles_deg = angle[order]
    upper = np.interp(
        angles_deg, angle[order], ((gaps + sensor * tilts) * 1e6)[order], period=360.0
    )
    lower = np.interp(
        angles_deg, angle[order], ((gaps - sensor * tilts) * 1e6)[order], period=360.0
    )
    return RigOrbit(
        crank_angle_deg=np.asarray(angles_deg, dtype=float),
        film_upper_um=upper,
        film_lower_um=lower,
        tilt_deg=np.degrees(np.interp(angles_deg, angle[order], tilts[order], period=360.0)),
        piece_centre_gap_um=np.interp(angles_deg, angle[order], (gaps * 1e6)[order], period=360.0),
        seat_eccentricity_ratio=np.interp(
            angles_deg, angle[order], np.asarray(seat_eps)[order], period=360.0
        ),
        journal_eccentricity_ratio=np.interp(
            angles_deg, angle[order], np.asarray(journal_eps)[order], period=360.0
        ),
        flat_asperity_load_n=np.zeros_like(upper),
        seat_asperity_load_n=np.zeros_like(upper),
    )


# ================================================================================================
# reference_harness -- Reference-machine bush-film validation harness (Tanaka J08 / T02 swing rig).
# ================================================================================================
# This is the model behind ``docs/reference_bush_validation.md``: a four-freedom time
# integration of the **reference** machine -- a Daikin-type swing compressor whose blade is
# integral with the roller and whose bush pivots in a cylinder seat. That machine is the
# *mirror* of the one this project models (fixed vane, bush riding the rotor groove), so the
# harness validates the **bush film module**, not the coupled model. It shares exactly three
# leaf solvers with ``mochi.film9.dynamics`` --
# :func:`mochi.common.films.arc_film_force`,
# :func:`mochi.common.films.flat_slider_film` and
# :func:`mochi.common.journal.short_bearing_force` -- and writes everything above them itself.
#
# The roller carries two freedoms of its own, driven the way the rotor's are: gas load on the
# blade, the crank-pin journal film, the bush reaction, and the centrifugal term.
#
#     m_r e''  =  F_gas(blade)  +  F_journal(e, e')  -  F_flat  +  m_r w^2 r_pin
#
# The flat film gap follows both bodies: ``h = (bush offset) - (blade offset along the pad
# normal)``. Four unknowns (flat clearance, seat clearance, effective pad length, journal
# clearance) against 144 measured points, with the waveform phase to reproduce.
#
# **Why this lives in ``src/`` rather than in the script that used to hold it.** The harness
# had no test at all, and its best-fit parameters were printed to stdout and lost -- the
# 2026-08-14 waveform survived only as ``refs/fit_roller.npy`` with no record of what produced
# it. Importable code can be pinned by a regression test; a script body cannot.

#: Digitised J08 Fig.8, resampled onto a 5 deg grid (3 x 72: angle, h_upper, h_lower in um).
#: Tracked in git; ``docs/reference_bush_validation.md`` section 6 records its provenance.
MEASUREMENT_PATH = pathlib.Path(__file__).resolve().parents[3] / "refs" / "fig8_grid.npy"

REF = SwingReference()

#: Film boundary value at the pad's inner end, and its cavitation floor. NOTE this is a
#: *relative* frame: it is the suction-minus-discharge difference, negative, and the seat
#: film gets no gas boundary at all. ``mochi.film9.dynamics`` runs absolute (crank side
#: 4.0 MPa, floor 0.0 absolute). Moving this harness to an absolute frame is a pending step.
GAUGE = REF.suction_pressure_pa - REF.discharge_pressure_pa
W = REF.angular_speed_rad_s

#: T02 Table 2's refrigerant-dissolved value. J08 measured film temperature (61 C) but not
#: viscosity, so this is borrowed rather than sourced for the J08 operating point.
ETA = 2.8e-3

# Bush: circular segment of radius R_b, height 4 mm (J08 Fig.2), steel, full axial length.
_R, _H = REF.bush_radius_m, 4.0e-3
_seg = _R**2 * np.arccos((_R - _H) / _R) - (_R - _H) * np.sqrt(2 * _R * _H - _H**2)
M_B = 7850.0 * _seg * REF.axial_length_m
#: What the 2026-08-14 harness used: a **full disc's** polar inertia. The piece is a
#: segment, not a disc, and the disc sits 16.9 % below the true value (equivalently the true
#: value is 20.3 % above the disc's) -- not a rounding error on a quantity that divides the
#: attitude equation.
I_B_DISC = 0.5 * M_B * _R**2

#: Half-angle of the segment's arc, ``arccos((R_b - H)/R_b)`` = 70.53 deg. The curved face
#: exists only over this span; the 2026-08-14 harness solved the seat film over a flat
#: +-90 deg, i.e. over 39 deg of arc with no material behind it.
SEGMENT_HALF_ANGLE_RAD = float(np.arccos((_R - _H) / _R))

#: Centre of mass of the segment, measured from the arc centre ``O_p`` toward the curved
#: face: ``4 R sin^3(a) / (3 (2a - sin 2a))`` = 3.6569 mm = 0.61 R_b. Assumed zero before,
#: which is what removed the translation-rotation coupling from the attitude equation.
_sin_a = float(np.sin(SEGMENT_HALF_ANGLE_RAD))
CM_OFFSET_M = (
    4.0
    * _R
    * _sin_a**3
    / (3.0 * (2.0 * SEGMENT_HALF_ANGLE_RAD - np.sin(2.0 * SEGMENT_HALF_ANGLE_RAD)))
)

#: Polar inertia of the segment about the arc centre ``O_p``, by quadrature over the true
#: shape (1.4026e-7 kg m^2, against the disc formula's 1.1658e-7).
_xs = np.linspace(_R - _H, _R, 4001)
_ys = np.sqrt(np.maximum(_R * _R - _xs * _xs, 0.0))
I_B = float(7850.0 * REF.axial_length_m * 2.0 * np.trapezoid(_xs**2 * _ys + _ys**3 / 3.0, _xs))
#: ...and about the centre of mass, which is the axis a body-fixed attitude equation needs
#: once the CM offset is carried.
I_B_CM = I_B - M_B * CM_OFFSET_M**2
# Roller: annulus, outer R_o, bore taken as the crank eccentric radius, axial 25 mm.
#: **Invented parameter.** No source gives the roller bore; the journal's load capacity goes
#: as its cube. ``docs/reference_bush_validation.md`` section 4 item 6 flags it.
R_BORE = 0.45 * REF.roller_radius_m
M_R = 7850.0 * np.pi * (REF.roller_radius_m**2 - R_BORE**2) * REF.axial_length_m
J_LEN = REF.axial_length_m


@dataclass(frozen=True, slots=True)
class HarnessConfig:
    """The four quantities neither paper publishes, plus the integration controls.

    ``flat_clearance_m``/``seat_clearance_m``/``pad_length_m`` are the three swept in the
    section 3.1 fit; ``journal_clearance_m`` is the fourth the blade freedom introduced.
    """

    flat_clearance_m: float
    seat_clearance_m: float
    pad_length_m: float
    journal_clearance_m: float
    revolutions: int = 5
    samples: int = 144

    # --- the six defects, each switchable so its A-B is attributable -------------------
    #: Sample the final revolution with ``np.linspace``'s duplicated endpoint, as the
    #: 2026-08-14 harness did. Only :data:`LEGACY_2026_08_14` sets it, and only so the
    #: frozen baseline stays exactly reproducible while the model moves on -- the same role
    #: ``cm_coupling=False`` plays in :mod:`mochi.film9.dynamics`.
    duplicate_endpoint: bool = False
    #: Segment inertia about ``O_p`` and the 70.53 deg curved face, instead of a full disc's
    #: ``M R^2 / 2`` and a flat +-90 deg arc.
    segment_geometry: bool = True
    #: Open the film along the pad normal ``t_hat = (-sin psi, cos psi)`` rather than along
    #: ``rho_hat = (cos psi, sin psi)``, which is the blade's **sliding** axis. Also
    #: orients the seat arc and the gas load, which sit on the same two directions.
    gap_normal_axis: bool = True
    #: Cavitate at 0.0 **absolute** on both films, rather than at the suction pressure on
    #: the pad and at the immersion pressure (i.e. never) on the seat.
    absolute_cavitation_floor: bool = True
    #: Carry the gas load on the roller's outer diameter, which is 3.4x the blade's and was
    #: absent entirely.
    roller_gas_load: bool = True
    #: Greenwood-Tripp contact on both films, at **this project's** asperity parameters.
    #: T02 defines ``sigma`` (composite RMS roughness) and ``E`` in its nomenclature but
    #: publishes neither value, so there is nothing rig-specific to use; this is the
    #: production default (sigma = 0.53 um, E' = 115 GPa) carried over deliberately.
    asperity_contact: bool = True
    #: Solve the bush attitude instead of reading it off the tilt limiter.
    solve_tilt: bool = True


#: The parameters recovered 2026-09-28 by re-running the sweep and matching
#: ``refs/fit_roller.npy`` (max difference 0.0 um). The script that produced that file
#: printed them to stdout and saved only the waveform, so they were not written down.
#: Here they carry **all six fixes**; the frozen baseline is :data:`LEGACY_2026_08_14`.
BEST_FIT = HarnessConfig(
    flat_clearance_m=20e-6,
    seat_clearance_m=40e-6,
    pad_length_m=8.0e-3,
    journal_clearance_m=20e-6,
)

#: The same parameters under the 2026-08-14 model, which reproduce ``refs/fit_roller.npy``.
#: This is the **A** of every A-B: the comparison is only attributable if the baseline stays
#: reproducible while the model changes underneath it.
LEGACY_2026_08_14 = HarnessConfig(
    flat_clearance_m=20e-6,
    seat_clearance_m=40e-6,
    pad_length_m=8.0e-3,
    journal_clearance_m=20e-6,
    duplicate_endpoint=True,
    segment_geometry=False,
    gap_normal_axis=False,
    absolute_cavitation_floor=False,
    roller_gas_load=False,
    asperity_contact=False,
    solve_tilt=False,
)

#: The ladder: each rung adds one fix to the one before, so every step is attributable to a
#: single change. Ordered the way the defects depend on each other -- geometry first (it
#: changes nothing else), then the axis (which is what restores the bush's load path), then
#: the floors, then the missing load, and the attitude last, because removing the limiter
#: before there is anything to restore the tilt simply diverges.
FIX_LADDER: tuple[tuple[str, dict[str, bool]], ...] = (
    ("2026-08-14 baseline", {}),
    ("+ sampling", {"duplicate_endpoint": False}),
    ("+ segment geometry", {"segment_geometry": True}),
    ("+ pad-normal axis", {"gap_normal_axis": True}),
    ("+ cavitation floor", {"absolute_cavitation_floor": True}),
    ("+ roller gas load", {"roller_gas_load": True}),
    ("+ GT contact", {"asperity_contact": True}),
    ("+ solved attitude", {"solve_tilt": True}),
)


def ladder_configs(base: HarnessConfig = LEGACY_2026_08_14):
    """``(label, config)`` for each rung, accumulating the fixes onto ``base``."""

    import dataclasses

    enabled: dict[str, bool] = {}
    out = []
    for label, step in FIX_LADDER:
        enabled.update(step)
        out.append((label, dataclasses.replace(base, **enabled)))
    return out


#: The 3x3x... grid the fit was run over: flat clearance, seat clearance, pad length,
#: journal clearance. 16 combinations, ~23 s in total.
SWEEP_GRID: tuple[tuple[float, ...], ...] = (
    (20e-6, 30e-6),
    (20e-6, 40e-6),
    (6.0e-3, 8.0e-3),
    (10e-6, 20e-6),
)


def load_measurement(path: pathlib.Path | None = None) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """``(angle_deg, h_upper_um, h_lower_um)`` from the digitised J08 Fig.8 grid."""

    grid = np.load(path if path is not None else MEASUREMENT_PATH)
    return grid[0], grid[1], grid[2]


def journal_force(ex, ey, vx, vy, c_j, omega_ent):
    """Ocvirk reaction on the roller, from the mapping ``rotor_dynamics`` owns.

    This used to be a line-for-line copy of
    :func:`mochi.common.journal._film_force_on_rotor`
    whose docstring *claimed* it was the same mapping -- including the eccentricity cap
    written out as a literal ``0.995`` rather than read from
    :data:`mochi.common.journal._MAX_ECCENTRICITY_RATIO`. Now it is a call, so the claim is
    enforced by the import rather than by a comment. The roller's journal is not this
    machine's, so the three bearing dimensions are passed explicitly.
    """

    return _film_force_on_rotor(
        ex,
        ey,
        vx,
        vy,
        omega_ent,
        c_j,
        viscosity_pa_s=ETA,
        radius_m=R_BORE,
        length_m=J_LEN,
    )


def _pad_moment(gap_m, tilt_rad, c_flat, pad, slide_speed_m_s, cavitation_pa):
    """Pad moment about its centre at a static gap and tilt -- the warm start's residual."""

    return flat_slider_film(
        c_flat - gap_m,
        tilt_rad,
        0.0,
        0.0,
        slide_speed_m_s,
        length_m=pad,
        height_m=REF.axial_length_m,
        clearance_m=c_flat,
        viscosity_pa_s=ETA,
        n_s=161,
        pressure_start_pa=GAUGE,
        pressure_end_pa=0.0,
        cavitation_pressure_pa=cavitation_pa,
        min_film_m=0.05e-6,
    ).moment_nm


def _attitude_warm_start(c_flat, pad, *, gaps_um=(9.0, 7.0, 5.5, 4.0, 3.0, 2.0)):
    """``(x_b, gamma)`` near the attitude equilibrium, for the integrator to start from.

    Walks the gap inward and, at each one, looks for a tilt where the pad moment changes
    sign. The first gap that brackets a root is taken, because the equilibrium film is the
    thickest one that can carry the gas ramp. Falls back to the mid-clearance cold state if
    nothing brackets, so a configuration that has no equilibrium still runs (and fails
    visibly) rather than being silently given a fabricated one.
    """

    from scipy.optimize import brentq

    slide = -REF.slide_speed_m_s(0.5 * np.pi)
    for gap_um in gaps_um:
        gap = gap_um * 1e-6
        limit = 0.9 * min(gap, c_flat - gap) / (0.5 * pad)
        tilts = np.linspace(-limit, limit, 21)
        moments = [
            _pad_moment(gap, float(t), c_flat, pad, slide, -REF.discharge_pressure_pa)
            for t in tilts
        ]
        for left, right, m_left, m_right in zip(
            tilts[:-1], tilts[1:], moments[:-1], moments[1:], strict=True
        ):
            if m_left == 0.0 or m_left * m_right < 0.0:
                tilt = brentq(
                    lambda t, gap=gap: _pad_moment(
                        gap, t, c_flat, pad, slide, -REF.discharge_pressure_pa
                    ),
                    left,
                    right,
                    xtol=1e-12,
                )
                return gap - 0.5 * c_flat, tilt
    return 0.0, 0.0


@dataclass(frozen=True, slots=True)
class ClampDiagnostics:
    """How much of the reported waveform is the clamps rather than the dynamics.

    The harness limits the tilt to ``gmax`` and the gap to ``[0.03, 0.97] C_flat`` so the
    film solvers never see a closed film. A limiter that binds *occasionally* is a guard; one
    that binds *always* has replaced the equation it was guarding. Where the tilt limiter
    binds, ``g`` no longer depends on the tilt state, so the flat film's moment has no
    restoring stiffness and the reported edge split ``h_u - h_l = L g`` is an algebraic
    function of the gap alone -- not a solved attitude, which is what J08 measures.
    """

    tilt_clamped_fraction: float
    gap_clamped_fraction: float
    peak_tilt_state_rad: float
    peak_tilt_limit_rad: float


def run(
    c_flat,
    c_seat,
    pad,
    c_j,
    revs=5,
    samples=144,
    angles_deg=None,
    duplicate_endpoint=False,
    segment_geometry=True,
    gap_normal_axis=True,
    absolute_cavitation_floor=True,
    roller_gas_load=True,
    asperity_contact=True,
    solve_tilt=True,
    return_diagnostics=False,
):
    """Integrate to the periodic orbit and return ``(h_upper_um, h_lower_um, e_j_ptp_um)``.

    ``angles_deg`` is where the waveform is reported; it defaults to the measured 5 deg
    grid so the result lines up with ``refs/fig8_grid.npy`` point for point. Returns
    ``None`` when the integration fails, which is how the sweep skips closed-film states.
    """

    if angles_deg is None:
        angles_deg = load_measurement()[0]

    inertia = I_B if segment_geometry else I_B_DISC
    seat_half_span = SEGMENT_HALF_ANGLE_RAD if segment_geometry else 0.5 * np.pi
    # Both films are referenced to the bush's immersion pressure (= the back pressure =
    # the discharge pressure, J08 section 2), so "0.0 absolute" is -p_discharge here.
    flat_cav = -REF.discharge_pressure_pa if absolute_cavitation_floor else GAUGE
    seat_cav = -REF.discharge_pressure_pa if absolute_cavitation_floor else 0.0
    # The gas pushes the blade onto the bush and the film pushes back. Which of those is
    # "+n" flips with the axis, because the legacy frame's +x pointed from the bush toward
    # the blade while the pad normal points the other way.
    gas_sign = 1.0 if gap_normal_axis else -1.0

    def rhs(t, y):
        xb, gam, ex, ey, vxb, vgam, vex, vey = y
        th = W * t
        psi = REF.swing_angle_rad(th)
        if gap_normal_axis:
            # The blade slides along rho_hat = (cos psi, sin psi); its faces contain that
            # direction, so the film gap opens ACROSS it, along t_hat. n_hat runs from the
            # blade toward the bush, so a positive x_b opens the pad gap and closes the seat.
            nx, ny = -np.sin(psi), np.cos(psi)
        else:
            nx, ny = np.cos(psi), np.sin(psi)
        blade = ex * nx + ey * ny
        vblade = vex * nx + vey * ny
        gap = 0.5 * c_flat + xb - blade
        if solve_tilt:
            # No limiter: the attitude is whatever the moment balance makes it, and the
            # film is held open point-wise the way production does it (_MIN_FILM_M).
            h0 = float(gap)
            g = float(gam)
            flat_floor = 0.05e-6
            seat_ecc = xb
        else:
            h0 = float(np.clip(gap, 0.03 * c_flat, 0.97 * c_flat))
            gmax = 0.9 * min(h0, c_flat - h0) / (0.5 * pad)
            g = float(np.clip(gam, -gmax, gmax))
            flat_floor = 0.0
            seat_ecc = float(np.clip(xb, -0.97 * c_seat, 0.97 * c_seat))
        flat = flat_slider_film(
            c_flat - h0,
            g,
            -(vxb - vblade),
            vgam,
            -REF.slide_speed_m_s(th),
            length_m=pad,
            height_m=REF.axial_length_m,
            clearance_m=c_flat,
            viscosity_pa_s=ETA,
            n_s=161,
            pressure_start_pa=GAUGE,
            pressure_end_pa=0.0,
            cavitation_pressure_pa=flat_cav,
            min_film_m=flat_floor,
        )
        if gap_normal_axis:
            # The curved face is the side away from the blade, so the arc is centred on
            # n_hat and travels with the swing; the eccentricity is the bush's own offset.
            centre = float(np.arctan2(ny, nx))
            ecc_x, ecc_y = seat_ecc * nx, seat_ecc * ny
            ecc_dot_x, ecc_dot_y = vxb * nx, vxb * ny
        else:
            centre = 0.0
            ecc_x, ecc_y = -seat_ecc, 0.0
            ecc_dot_x, ecc_dot_y = -vxb, 0.0
        seat = arc_film_force(
            ecc_x,
            ecc_y,
            ecc_dot_x,
            ecc_dot_y,
            abs(REF.swing_rate_rad_s(th)),
            beta_start_rad=centre - seat_half_span,
            beta_end_rad=centre + seat_half_span,
            radius_m=_R,
            length_m=REF.axial_length_m,
            clearance_m=c_seat,
            viscosity_pa_s=ETA,
            n_beta=101,
            cavitation_pressure_pa=seat_cav,
            min_film_m=flat_floor,
        )
        contact_n, contact_m = 0.0, 0.0
        if asperity_contact:
            # The physical replacement for the tilt limiter. Distributed over the pad, so it
            # resists the ATTITUDE and not just the approach -- which is the whole point
            # here, since the limiter it replaces was an attitude law.
            contact_n, contact_m = _flat_asperity_contact(
                c_flat - h0, g, c_flat, DEFAULT_ASPERITY, pad, REF.axial_length_m, 161
            )
        seat_on_bush = (
            -(seat.force_x_n * nx + seat.force_y_n * ny) if gap_normal_axis else -seat.force_x_n
        )
        if asperity_contact:
            # The seat film has no static load capacity worth the name -- the bush barely
            # rotates in its seat (0.06 m/s entrainment), so 30 um of interference buys
            # 0.066 N against a 120 N gas ramp. Production found the same thing on its OUT
            # piece and reached the same conclusion (docs/bush_contact_necessity_2026-09.md):
            # a film with neither stiffness nor damping to offer needs the contact model, or
            # the piece has nothing holding it at all.
            seat_cx, seat_cy, _ = _curved_asperity_contact(
                ecc_x,
                ecc_y,
                centre - seat_half_span,
                centre + seat_half_span,
                _R,
                REF.axial_length_m,
                c_seat,
                DEFAULT_ASPERITY,
                101,
            )
            seat_on_bush += seat_cx * nx + seat_cy * ny
        fgas, _ = REF.blade_gas_load(th)
        jx, jy = journal_force(ex, ey, vex, vey, c_j, 0.5 * W)
        pin = REF.eccentricity_m
        drive = gas_sign * (fgas - flat.normal_force_n - contact_n)
        fx = drive * nx + jx + M_R * W * W * pin * np.sin(th)
        fy = drive * ny + jy + M_R * W * W * pin * np.cos(th)
        if roller_gas_load:
            roller_x, roller_y = REF.roller_gas_load(th)
            fx += roller_x
            fy += roller_y
        return [
            vxb,
            vgam,
            vex,
            vey,
            (flat.normal_force_n + contact_n + seat_on_bush) / M_B,
            (flat.moment_nm + contact_m) / inertia,
            fx / M_R,
            fy / M_R,
        ]

    period = 1.0 / REF.frequency_hz
    t_end = revs * period
    # ``np.linspace(t_end - period, t_end, samples)`` would report the same crank phase at
    # both ends. It barely moves the interpolated waveform, but every CYCLE MEAN taken off
    # this run -- which is what the operating-sweep comparison in
    # docs/reference_bush_validation.md section 3.3 quotes -- would weight that phase twice.
    # Production hit the same bug and fixed it in 293d93c; this is the same fix, same helper.
    if duplicate_endpoint:
        t_eval = np.linspace(t_end - period, t_end, samples)
    else:
        t_eval = cycle_sample_times(t_end, period, samples, 0.0)
    state0 = np.zeros(8)
    if solve_tilt:
        # Warm start, for the same reason production warm-starts its pieces (:1565-1585):
        # from a cold state the pad's gas ramp accelerates the attitude at ~1e6 rad/s^2 and
        # the run overshoots its equilibrium before the film can catch it.
        #
        # The equilibrium is real. The ramp applies a constant +0.160 N.m about the pad
        # centre -- analytically |GAUGE| L_f^2 H / 12, since the Poiseuille bias is linear
        # in s -- and the hydrodynamic wedge moment reaches that magnitude at h_0 ~ 5.5 um,
        # inside J08's measured 2.1-14.5 um band. What it cannot do is reach it from
        # h_0 = 10 um, where the wedge moment is eighteen times too small.
        state0[0], state0[1] = _attitude_warm_start(c_flat, pad)
    try:
        sol = solve_ivp(
            rhs,
            (0.0, t_end),
            state0,
            method="BDF",
            t_eval=t_eval,
            rtol=1e-6,
            atol=[1e-11, 1e-9, 1e-11, 1e-11, 1e-6, 1e-4, 1e-6, 1e-6],
        )
    except Exception:
        return None
    if not sol.success or not np.all(np.isfinite(sol.y)):
        return None
    xb, gam, ex, ey = sol.y[0], sol.y[1], sol.y[2], sol.y[3]
    psi = np.array([REF.swing_angle_rad(float(W * t)) for t in t_eval])
    if gap_normal_axis:
        blade = ex * -np.sin(psi) + ey * np.cos(psi)
    else:
        blade = ex * np.cos(psi) + ey * np.sin(psi)
    gap = 0.5 * c_flat + xb - blade
    # The limits are recomputed here whatever the configuration, because the diagnostics
    # have to be able to say "the limiter would have bound" for a run that no longer uses it.
    gmax = 0.9 * np.minimum(gap, c_flat - gap) / (0.5 * pad)
    if solve_tilt:
        h0, g = gap, gam
    else:
        h0 = np.clip(gap, 0.03 * c_flat, 0.97 * c_flat)
        gmax = 0.9 * np.minimum(h0, c_flat - h0) / (0.5 * pad)
        g = np.clip(gam, -gmax, gmax)
    s = 0.5 * REF.sensor_spacing_m
    ang = np.degrees(W * t_eval) % 360.0
    o = np.argsort(ang)
    hu = np.interp(angles_deg, ang[o], ((h0 + s * g) * 1e6)[o], period=360.0)
    hl = np.interp(angles_deg, ang[o], ((h0 - s * g) * 1e6)[o], period=360.0)
    excursion = np.ptp(np.hypot(ex, ey)) * 1e6
    if not return_diagnostics:
        return hu, hl, excursion
    return (
        hu,
        hl,
        excursion,
        ClampDiagnostics(
            tilt_clamped_fraction=float(np.mean(np.abs(gam) > gmax)),
            gap_clamped_fraction=float(np.mean((gap <= 0.03 * c_flat) | (gap >= 0.97 * c_flat))),
            peak_tilt_state_rad=float(np.max(np.abs(gam))),
            peak_tilt_limit_rad=float(np.max(gmax)),
        ),
    )


def run_config(config: HarnessConfig, angles_deg=None, return_diagnostics=False):
    """:func:`run` from a :class:`HarnessConfig`."""

    return run(
        config.flat_clearance_m,
        config.seat_clearance_m,
        config.pad_length_m,
        config.journal_clearance_m,
        revs=config.revolutions,
        samples=config.samples,
        angles_deg=angles_deg,
        duplicate_endpoint=config.duplicate_endpoint,
        segment_geometry=config.segment_geometry,
        gap_normal_axis=config.gap_normal_axis,
        absolute_cavitation_floor=config.absolute_cavitation_floor,
        roller_gas_load=config.roller_gas_load,
        asperity_contact=config.asperity_contact,
        solve_tilt=config.solve_tilt,
        return_diagnostics=return_diagnostics,
    )


@dataclass(frozen=True, slots=True)
class WaveformMetrics:
    """How a modelled waveform scores against the measured one.

    ``rms_combined`` is the quadratic mean of the two edges, which is what the section 3.1
    sweep ranked on. ``upper_residual_negative_fraction`` is the one-signed-bias check: the
    2026-08-14 model sits thick on the upper edge at **every** one of the 72 angles, which
    is a systematic error rather than scatter, and a fit that merely moves will not fix it.
    """

    rms_upper_um: float
    rms_lower_um: float
    rms_combined_um: float
    correlation_upper: float
    correlation_lower: float
    peak_to_peak_upper_um: float
    peak_to_peak_lower_um: float
    mean_residual_upper_um: float
    mean_residual_lower_um: float
    upper_residual_negative_fraction: float


def waveform_metrics(hu, hl, hu_measured, hl_measured) -> WaveformMetrics:
    """Score a modelled waveform against the measurement, on its own angle grid."""

    hu, hl = np.asarray(hu, dtype=float), np.asarray(hl, dtype=float)
    hu_m, hl_m = np.asarray(hu_measured, dtype=float), np.asarray(hl_measured, dtype=float)
    residual_upper, residual_lower = hu_m - hu, hl_m - hl
    rms_upper = float(np.sqrt(np.mean(residual_upper**2)))
    rms_lower = float(np.sqrt(np.mean(residual_lower**2)))
    return WaveformMetrics(
        rms_upper_um=rms_upper,
        rms_lower_um=rms_lower,
        rms_combined_um=float(np.sqrt(0.5 * (rms_upper**2 + rms_lower**2))),
        # A frozen waveform correlates with nothing; report 0 rather than a NaN that would
        # sort as "best" in a sweep.
        correlation_upper=float(np.corrcoef(hu, hu_m)[0, 1]) if np.ptp(hu) > 1e-6 else 0.0,
        correlation_lower=float(np.corrcoef(hl, hl_m)[0, 1]) if np.ptp(hl) > 1e-6 else 0.0,
        peak_to_peak_upper_um=float(np.ptp(hu)),
        peak_to_peak_lower_um=float(np.ptp(hl)),
        mean_residual_upper_um=float(np.mean(hu - hu_m)),
        mean_residual_lower_um=float(np.mean(hl - hl_m)),
        upper_residual_negative_fraction=float(np.mean(residual_upper < 0.0)),
    )


def sweep(grid=SWEEP_GRID, angles_deg=None):
    """Every combination of ``grid``, scored. Returns rows sorted by combined RMS.

    Each row is ``(metrics, config, h_upper_um, h_lower_um, journal_excursion_um)``.
    Configurations whose integration fails are dropped, as the original sweep did.
    """

    angles, hu_m, hl_m = load_measurement()
    if angles_deg is None:
        angles_deg = angles
    flats, seats, pads, journals = grid
    rows = []
    for c_flat in flats:
        for c_seat in seats:
            for pad in pads:
                for c_j in journals:
                    config = HarnessConfig(c_flat, c_seat, pad, c_j)
                    out = run_config(config, angles_deg=angles_deg)
                    if out is None:
                        continue
                    hu, hl, excursion = out
                    rows.append((waveform_metrics(hu, hl, hu_m, hl_m), config, hu, hl, excursion))
    rows.sort(key=lambda row: row[0].rms_combined_um)
    return rows
