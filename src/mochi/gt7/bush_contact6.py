"""Film-less 6-DOF bush contact model (docs/BUSH_6DOF_CONTACT_MODEL_SPEC.md, 2026-11-22).

The two bush pieces are rigid bodies held between the rotor groove and the fixed vane by
**point contacts only** -- no 1D Reynolds film on either face, no squeeze damping. Each face is
a row of contact nodes with a normal pressure law (Greenwood-Tripp by default, so the contact
law is the one the 9-DOF model already uses) and regularised Coulomb friction; the gas load on
the piece is the closed seven-segment contour of :func:`mochi.common.rigid_body.piece_contour_points`
with the two former film segments carrying a LINEAR pressure between their end gases.

Unknowns (2.1): ``q = (x_IN, y_IN, phi_IN, x_OUT, y_OUT, phi_OUT, dphi_r)``, world frame, SI.
Roller models (4):

* ``M0`` -- rotor position and attitude prescribed (``dphi_r = 0``): six unknowns.
* ``M1`` -- rotor position prescribed (``O_b = O_c``), attitude deviation from the rotor
  moment balance (the 7th equation, 2.6).
* ``M2`` -- rotor bore eccentricity ``e_c(theta)`` and ``dphi_r(theta)`` replayed from a 9-DOF
  orbit (:class:`RollerReplay`); only the pieces are solved.

Every geometric expression -- the true separations, the land interval, the flat tilt
``-side*phi_k``, the wetted-pad shift, the piece normals -- is copied from the ``evaluate``
closure of :func:`mochi.film9.dynamics.integrate_rotor_bush_orbit`, not re-derived (spec 0.2).

Sign conventions: world x across the vane (+ toward the IN / suction piece), y along it (+ toward
the chamber, i.e. the chamber-side opening), angles counter-clockwise positive. ``side = +1`` IN,
``-1`` OUT.
Forces are "on the piece" unless named otherwise; ``F_B`` / ``M_B`` are the bush's forces on the
rotor (moment about ``O_b``).
"""

from __future__ import annotations

from dataclasses import dataclass
from math import atan2, cos, hypot, pi, sin

import numpy as np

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
    AsperityParams,
    contact_sliding_speed_m_s,
    greenwood_tripp_pressure,
)
from mochi.common.films import (
    AXIAL_CLEARANCE_M,
    film_thicknesses_m,
    flat_contact_length_m,
    full_flat_contact_length_m,
)
from mochi.common.geometry import RotaryGeometry, SwingBush
from mochi.common.journal import JOURNAL_RADIUS_M, ROTOR_MASS_KG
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
    piece_contour_points,
    rigid_body_accelerations,
    rotor_land_interval,
    uniform_pressure_segment,
)

#: Face names in output order (suction/IN and discharge/OUT x curved/flat).
FACES = ("in_curved", "in_flat", "out_curved", "out_flat")
#: Inputs: inputs/contact.toml ([asperity], [friction], [gt7]) and inputs/numerics.toml [gt7].
_IN = inputs.current()
_GT7, _GRID, _FRICTION = _IN.contact.gt7, _IN.numerics.gt7, _IN.contact.friction
#: G-T plastic cap (mochi.common.contact._MAX_ASPERITY_PRESSURE_PA); a node at it has zero stiffness.
GT_CAP_PA = _IN.contact.asperity.pressure_cap_pa
#: Regularisation of the seal-friction sign (same 1 mm/s as the flat pad, spec 2.4).
_SEAL_SLIDE_REF_M_S = 1.0e-3
#: Load threshold that separates "off" from "loaded" (6.1) and floating frames (3.1).
LOAD_THRESHOLD_N = _GT7.load_threshold_n


# ---------------------------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------------------------


@dataclass(frozen=True)
class Bush6Config:
    """Every model choice of the film-less contact model (defaults = spec 2.4, 2.6, 4)."""

    roller: str = "M1"  # "M0" | "M1" | "M2"
    law: str = "gt"  # "gt" | "winkler"
    winkler_length_m: float = _GT7.winkler_length_m  # l_w
    winkler_modulus_pa: float = _GT7.winkler_modulus_pa  # E'
    n_beta: int = _GRID.n_beta
    n_s: int = _GRID.n_s
    three_two_points: bool = False  # "3+2 points" sensitivity case
    chi_s_per_m: float = _GT7.hunt_crossley_chi_s_per_m  # Hunt-Crossley chi (dynamics only)
    mu_b: float = FLAT_BOUNDARY_COEFF  # bush boundary friction, both faces
    mu_j: float = _FRICTION.journal_equivalent  # equivalent journal friction coefficient
    mu_s: float = _FRICTION.seal  # seal (rotor-cylinder) friction coefficient
    recess_pressure_pa: float = RECESS_PRESSURE_PA
    suction_port_pressure_pa: float = SUCTION_PORT_PRESSURE_PA
    discharge_port_pressure_pa: float = DISCHARGE_PORT_PRESSURE_PA
    polytropic_exponent: float = DEFAULT_POLYTROPIC_EXPONENT
    grid_samples: int = _GRID.grid_samples  # gas grid, same as the 9-DOF production runs
    # G-T parameters per face: E' of the contact pair (curved SKH51-SKD11, flat SKH51-STS 440C).
    asperity_curved: AsperityParams = BUSH_CURVED_ASPERITY
    asperity_flat: AsperityParams = BUSH_FLAT_ASPERITY
    # Seal (rotor-cylinder) normal force N_c, the slide symbol F_seal. 0 in production
    # (2026-11-26, user): with O_b = O_c prescribed, N_c is statically indeterminate and
    # the centrifugal m_r omega^2 e is taken by the crank pin (journal reaction), the
    # standard rolling-piston assumption (Yanagisawa et al., Purdue ICEC 1982; Kim et al.,
    # Int. J. Refrig. 2025). Only the sensitivity case M1-A_Nc_upper passes m_r omega^2 e.
    seal_normal_n: float = _GT7.seal_normal_n

    def validate(self) -> None:
        if self.roller not in ("M0", "M1", "M2"):
            raise ValueError(f"roller must be M0, M1 or M2, not {self.roller!r}")
        if self.law not in ("gt", "winkler"):
            raise ValueError(f"law must be 'gt' or 'winkler', not {self.law!r}")
        if self.n_beta < 3 or self.n_s < 2:
            raise ValueError("Need n_beta >= 3 and n_s >= 2.")
        for name in ("winkler_length_m", "winkler_modulus_pa"):
            if not getattr(self, name) > 0.0:
                raise ValueError(f"{name} must be positive.")
        for name in ("chi_s_per_m", "mu_b", "mu_j", "mu_s"):
            if not getattr(self, name) >= 0.0:
                raise ValueError(f"{name} must be non-negative.")
        require_recess_pressure(self.recess_pressure_pa)
        self.asperity_curved.validate()
        self.asperity_flat.validate()
        if not self.seal_normal_n >= 0.0:
            raise ValueError("seal_normal_n must be non-negative.")


# ---------------------------------------------------------------------------------------------
# Rotor replay (M2)
# ---------------------------------------------------------------------------------------------


class RollerReplay:
    """Periodic trigonometric interpolation of a 9-DOF rotor motion ``(e_cx, e_cy, dphi_r)``.

    The samples are the 9-DOF orbit's final revolution (any phase, uniformly spaced over one
    turn). Derivatives come from the same trigonometric series, so ``e_c``, its rate and its
    acceleration are mutually consistent (needed for the M2 moment residual and the groove
    velocity the contact friction and damping see).
    """

    def __init__(self, theta_rad, ecc_x_m, ecc_y_m, dphi_r_rad, omega_rad_s: float) -> None:
        theta = np.asarray(theta_rad, dtype=float) % FULL_TURN_RAD
        order = np.argsort(theta)
        self.theta0 = float(theta[order][0])
        n = theta.size
        step = FULL_TURN_RAD / n
        if np.max(np.abs(np.diff(theta[order]) - step)) > 1e-6:
            raise ValueError("RollerReplay needs uniformly spaced samples over one turn.")
        self.n = n
        self.omega = omega_rad_s
        self.coeffs = [
            np.fft.rfft(np.asarray(v, dtype=float)[order]) / n for v in (ecc_x_m, ecc_y_m, dphi_r_rad)
        ]
        k = np.arange(self.coeffs[0].size)
        self.k = k
        # Nyquist term: halve so the real interpolant is symmetric.
        self.weight = np.where((k == 0) | ((n % 2 == 0) & (k == n // 2)), 1.0, 2.0)

    def __call__(self, theta: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Return values, d/dt and d2/dt2 of (e_cx, e_cy, dphi_r) at crank angle theta."""

        arg = 1j * self.k * (theta - self.theta0)
        phase = np.exp(arg)
        val = np.empty(3)
        rate = np.empty(3)
        acc = np.empty(3)
        for i, c in enumerate(self.coeffs):
            term = self.weight * c * phase
            val[i] = float(np.real(np.sum(term)))
            rate[i] = float(np.real(np.sum(term * 1j * self.k))) * self.omega
            acc[i] = float(np.real(np.sum(term * -(self.k**2)))) * self.omega**2
        return val, rate, acc


# ---------------------------------------------------------------------------------------------
# Kinematic and load records
# ---------------------------------------------------------------------------------------------


@dataclass(frozen=True)
class RollerPose:
    """Rotor bore centre O_b, attitude and their rates at one crank angle (world, SI)."""

    pin: tuple[float, float]  # O_c
    bore: tuple[float, float]  # O_b
    bore_dot: tuple[float, float]
    bore_ddot: tuple[float, float]
    phi: float
    phi_dot: float
    phi_ddot_ref: float
    dphi_ddot: float  # replayed (M2) attitude deviation acceleration, else 0
    groove: tuple[float, float]  # O_h
    groove_dot: tuple[float, float]


@dataclass
class FaceResult:
    """One face's contact nodes and their sums (forces on the piece, world frame)."""

    coord: np.ndarray  # beta (curved, world rad) or s (flat, m from the flat centre, + chamber)
    h: np.ndarray  # true separation (m), negative = overlap
    p: np.ndarray  # normal pressure (Pa) after damping
    normal_n: np.ndarray  # N_i
    friction_n: np.ndarray  # signed f_t,i along the face tangent
    slip_m_s: np.ndarray  # v_rel,i
    load_n: float  # sum N_i (distributed normal load)
    xi: float  # pressure centre on the loaded pad/land in [-1, 1], + chamber (nan unloaded)
    power_w: float  # friction dissipation
    capped: bool  # a node reached the G-T plastic cap
    hdot: np.ndarray | None = None  # node closing rate dh/dt at fixed node position (m/s)


@dataclass
class PieceLoads:
    side: float
    force: tuple[float, float]  # total on the piece (gas + contact)
    moment: float  # about O_p
    gas_force: tuple[float, float]
    gas_moment: float # about O_p
    curved: FaceResult
    flat: FaceResult
    rotor_force: tuple[float, float]  # curved-node reactions on the rotor
    rotor_moment: float  # about O_b
    arc_center: float
    land: tuple[float, float]  # beta_s, beta_e (world)
    flat_length: float
    wet_offset: float


# ---------------------------------------------------------------------------------------------
# The model
# ---------------------------------------------------------------------------------------------


class Bush6Model:
    """Film-less contact model: loads, quasi-static residual and dynamic right-hand side."""

    def __init__(
        self,
        geometry: RotaryGeometry,
        config: Bush6Config | None = None,
        *,
        bush: SwingBush | None = None,
        replay: RollerReplay | None = None,
        trace=None,
        gas_grid: tuple | None = None,
        inputs_declared: inputs.Resolved | None = None,
        declare_reason: str | None = None,
        allow_stale: bool = False,
        label: str = "Bush6Model",
    ) -> None:
        geometry.validate()
        self.geometry = geometry
        self.config = config = Bush6Config() if config is None else config
        config.validate()
        self.bush = bush = SwingBush() if bush is None else bush
        bush.validate(geometry)
        # Preflight (docs/INPUT_REGISTRY_SPEC.md 6) before anything is solved; the stamp goes
        # into every meta.json written from this model.
        self.inputs_stamp = preflight.check(
            "gt7",
            preflight.gt7_used(geometry, bush, config),
            declared=inputs_declared,
            declare_reason=declare_reason,
            allow_stale=allow_stale,
            label=label,
            recorded={
                "rpm": geometry.frequency_hz * 60.0,
                "roller": config.roller,
                "law": config.law,
                "n_beta": config.n_beta,
                "n_s": config.n_s,
                "grid_samples": config.grid_samples,
                "three_two_points": config.three_two_points,
            },
        )
        if config.roller == "M2" and replay is None:
            raise ValueError("Roller model M2 needs a RollerReplay.")
        self.replay = replay

        # ---- constants, exactly as integrate_rotor_bush_orbit sets them up ----
        self.omega = geometry.angular_speed_rad_s # 크랭크 핀 각속도
        self.throw = geometry.eccentricity_m
        self.lever = geometry.cutout_offset_m  # l_g
        self.radius = bush.piece_outer_radius_m  # R_p
        self.half_arc = bush.half_arc_rad()
        self.height = geometry.cylinder_height_m - 2.0 * AXIAL_CLEARANCE_M  # H
        self.flat_gap, _ = film_thicknesses_m(geometry, bush)  # c_f^nom
        self.curved_gap = geometry.cutout_radius_m - self.radius  # c_c
        self.shift = bush.piece_shift_m
        self.full_flat = full_flat_contact_length_m(bush)
        self.flat_half = 0.5 * self.full_flat
        self.flat_offset = bush.flat_offset_m  # d_f
        self.rotor_radius = geometry.rotor_radius_m  # R_r
        self.m_r = ROTOR_MASS_KG
        self.i_r = ROTOR_POLAR_INERTIA_KG_M2
        self.m_p = BUSH_PIECE_MASS_KG
        self.i_p = _piece_inertia_about_centre(geometry, bush, self.m_p)
        self.rotor_cm_n, self.rotor_cm_tau = ROTOR_CM_OFFSET_N_M, ROTOR_CM_OFFSET_TAU_M
        self.piece_cm_out = (
            hypot(*bush_piece_mass_properties(geometry, 1.0, bush=bush).cg_offset_m) - self.shift
        )
        self.journal_radius = JOURNAL_RADIUS_M  # R_j
        # N_c (= slide F_seal): 0 in production, see Bush6Config.seal_normal_n. The seal
        # friction then vanishes too and the centrifugal load goes to the journal reaction
        # F_j = m_r a - F_gas - F_B - F_seal (rotor_terms).
        self.seal_normal = config.seal_normal_n

        if gas_grid is not None:
            # (grid, gx, gy, gm, suction, compression) from an earlier Bush6Model.gas_grid at
            # the same geometry and port conditions; building it takes about a minute.
            self._gas_grid = tuple(np.asarray(a, dtype=float) for a in gas_grid)
            return
        trace = build_cycle_trace(geometry, bush=bush) if trace is None else trace
        grid, gx, gy, gm, _speed, suc, comp = _prescribe_gas(
            geometry,
            config.grid_samples,
            trace,
            bush,
            {
                "suction_port_pressure_pa": config.suction_port_pressure_pa,
                "discharge_port_pressure_pa": config.discharge_port_pressure_pa,
                "polytropic_exponent": config.polytropic_exponent,
            },
            recess_pressure_pa=config.recess_pressure_pa,
            land_mode="linear",  # no film: the land carries the pieces' linear gas profile
        )
        self._gas_grid = (grid, gx, gy, gm, suc, comp)

    @property
    def gas_grid(self) -> tuple:
        return self._gas_grid

    # ---- prescribed inputs (same interpolation as the 9-DOF closure) ----

    def gas_at(self, theta: float) -> tuple[float, float, float]:
        grid, gx, gy, gm, _, _ = self._gas_grid
        w = theta % FULL_TURN_RAD
        return float(np.interp(w, grid, gx)), float(np.interp(w, grid, gy)), float(np.interp(w, grid, gm))

    def chamber_pressures_at(self, theta: float) -> tuple[float, float]:
        grid, _, _, _, suc, comp = self._gas_grid
        w = theta % FULL_TURN_RAD
        return float(np.interp(w, grid, suc)), float(np.interp(w, grid, comp))

    # ---- kinematics ----

    def roller_pose(self, theta: float, dphi_r: float = 0.0, dphi_r_dot: float = 0.0) -> RollerPose:
        """Rotor pose. M0/M1: O_b = O_c; M2: e_c and dphi_r replayed (arguments ignored)."""

        omega, throw, lever = self.omega, self.throw, self.lever
        phi_ref, phi_dot_ref, phi_ddot_ref = _reference_attitude(self.geometry, theta)
        pin, pin_dot, pin_ddot = frames.crank_pin(throw, theta, omega)
        dphi_ddot = 0.0
        if self.config.roller == "M2":
            assert self.replay is not None
            val, rate, acc = self.replay(theta)
            bore = (pin[0] + val[0], pin[1] + val[1])
            bore_dot = (pin_dot[0] + rate[0], pin_dot[1] + rate[1])
            bore_ddot = (pin_ddot[0] + acc[0], pin_ddot[1] + acc[1])
            dphi_r, dphi_r_dot, dphi_ddot = val[2], rate[2], acc[2]
        else:
            if self.config.roller == "M0":
                dphi_r = dphi_r_dot = 0.0
            bore, bore_dot, bore_ddot = pin, pin_dot, pin_ddot
        phi = phi_ref + dphi_r
        phi_dot = phi_dot_ref + dphi_r_dot
        groove, groove_dot = frames.groove_centre(
            frames.BodyState(bore[0], bore[1], phi, bore_dot[0], bore_dot[1], phi_dot), lever
        )
        return RollerPose(
            pin, bore, bore_dot, bore_ddot, phi, phi_dot, phi_ddot_ref, dphi_ddot, groove, groove_dot
        )

    def piece_reference(self, theta: float, side: float):
        """Prescribed-motion datum O_p,ref,k(theta) (2.1): position, velocity, acceleration.

        ``O_p,ref = O_c + l_g n(phi_ref) + side * shift * x_hat``, ``phi_k,ref = 0``.
        """

        return frames.piece_reference(
            self.throw,
            self.lever,
            self.shift,
            theta,
            self.omega,
            side,
            _reference_attitude(self.geometry, theta),
        )

    def reference_state(self, theta: float) -> tuple[np.ndarray, np.ndarray]:
        """Datum positions q_ref (7) and velocities (7) at theta (all deviations zero)."""

        q = np.zeros(7)
        v = np.zeros(7)
        for k, side in enumerate((1.0, -1.0)):
            pos, vel, _ = self.piece_reference(theta, side)
            q[3 * k : 3 * k + 2] = pos
            v[3 * k : 3 * k + 2] = vel
        return q, v

    def environment(self, theta: float) -> frames.LoadEnvironment:
        """The prescribed, non-kinematic inputs at ``theta`` (:class:`frames.LoadEnvironment`)."""

        suction_pa, compression_pa = self.chamber_pressures_at(theta)
        return frames.LoadEnvironment(
            rotor_gas=self.gas_at(theta),
            suction_pa=suction_pa,
            compression_pa=compression_pa,
            flat_length_m=flat_contact_length_m(self.geometry, theta, self.bush),
            seal_slide_speed_m_s=contact_sliding_speed_m_s(self.geometry, theta),
        )

    def kinematic_state(self, theta: float, q, qdot) -> frames.KinematicState:
        """The model state at ``theta`` as bodies (:class:`frames.KinematicState`).

        The rotor body carries the pose's accelerations (``ax, ay`` = ``O_b''``, ``alpha`` =
        the known attitude acceleration), which the journal reaction reads.
        """

        q = np.asarray(q, dtype=float)
        qdot = np.asarray(qdot, dtype=float)
        pose = self.roller_pose(theta, float(q[6]), float(qdot[6]))
        rotor = frames.BodyState(
            pose.bore[0], pose.bore[1], pose.phi, pose.bore_dot[0], pose.bore_dot[1], pose.phi_dot,
            pose.bore_ddot[0], pose.bore_ddot[1], pose.phi_ddot_ref + pose.dphi_ddot,
        )  # fmt: skip
        pieces = {
            side: frames.BodyState(*(float(v) for v in q[3 * k : 3 * k + 3]),
                                   *(float(v) for v in qdot[3 * k : 3 * k + 3]))
            for k, side in enumerate((1.0, -1.0))
        }  # fmt: skip
        pin = frames.pin_body(self.throw, theta, self.omega)
        return frames.KinematicState(theta=theta, rotor=rotor, pieces=pieces, pin=pin)

    def pose_of(self, ks: frames.KinematicState) -> RollerPose:
        """:class:`RollerPose` of an arbitrary :class:`frames.KinematicState`."""

        rotor = ks.rotor
        groove, groove_dot = frames.groove_centre(rotor, self.lever)
        return RollerPose(
            ks.pin.position, rotor.position, rotor.velocity, (rotor.ax, rotor.ay), rotor.phi,
            rotor.omega, rotor.alpha, 0.0, groove, groove_dot,
        )  # fmt: skip

    # ---- contact law ----

    def pressure_law(self, h: np.ndarray, face: str) -> np.ndarray:
        """Contact pressure on ``face`` (``"curved"`` or ``"flat"``) at separation ``h``."""

        if self.config.law == "gt":
            params = {"curved": self.config.asperity_curved, "flat": self.config.asperity_flat}[face]
            return greenwood_tripp_pressure(h, params)
        return self.config.winkler_modulus_pa * np.maximum(-h, 0.0) / self.config.winkler_length_m

    # ---- one piece ----

    def piece_loads(
        self,
        theta: float,
        side: float,
        pos: tuple[float, float, float],
        vel: tuple[float, float, float],
        pose: RollerPose,
        *,
        damping: bool,
        chamber: tuple[float, float] | None = None,
        flat_length: float | None = None,
        vane: frames.BodyState | None = None,
        ledger: list | None = None,
    ) -> PieceLoads:
        """Loads on the piece on ``side`` at ``pos``/``vel`` against the groove of ``pose``.

        ``chamber`` and ``flat_length`` default to their prescribed values at ``theta``; the
        vane defaults to fixed. ``ledger`` (a list) receives every load as a
        :class:`frames.LoadTerm`.
        """

        cfg = self.config
        piece = frames.BodyState(pos[0], pos[1], pos[2], vel[0], vel[1], vel[2])
        rotor = frames.BodyState(
            pose.bore[0], pose.bore[1], pose.phi, pose.bore_dot[0], pose.bore_dot[1], pose.phi_dot
        )
        vane = frames.BodyState.fixed() if vane is None else vane
        name = frames.body_name(side)
        x_k, y_k, phi_k = pos
        vx_k, vy_k, vphi_k = vel
        recess = cfg.recess_pressure_pa
        suction_pa, compression_pa = self.chamber_pressures_at(theta) if chamber is None else chamber
        chamber_c = suction_pa if side > 0.0 else compression_pa
        radius, height = self.radius, self.height
        chi = cfg.chi_s_per_m if damping else 0.0

        # ---- curved face (the same definitions as the 9-DOF, from mochi.common.frames) ----
        groove, groove_dot = pose.groove, pose.groove_dot
        ecc_x, ecc_y = x_k - groove[0], y_k - groove[1]
        ecc_dot_x, ecc_dot_y = vx_k - groove_dot[0], vy_k - groove_dot[1]
        arc_center = frames.face_centre_angle(side, phi_k)
        face_start_c, face_end_c = arc_center - self.half_arc, arc_center + self.half_arc
        channel_first = side > 0.0
        land_start_c, land_end_c = rotor_land_interval(pose.phi, side)
        beta_start_c = max(land_start_c, face_start_c)
        beta_end_c = min(land_end_c, face_end_c)
        if beta_end_c <= beta_start_c:
            # The piece has left the land. No converged state does this (the 9-DOF code raises
            # here), but an implicit integrator's Newton trial can; a vanishing land (no curved
            # contact, the face strips close the contour) keeps the residual finite so the trial
            # is rejected and the step cut instead of aborting the run.
            mid = 0.5 * (beta_start_c + beta_end_c)
            beta_start_c, beta_end_c = mid - 0.5e-9, mid + 0.5e-9
        gas_start_c = recess if channel_first else chamber_c
        gas_end_c = chamber_c if channel_first else recess

        if cfg.three_two_points:
            beta_e = atan2(ecc_y, ecc_x)
            centre = 0.5 * (beta_start_c + beta_end_c)
            beta_e += 2.0 * pi * round((centre - beta_e) / (2.0 * pi))
            beta_min = min(max(beta_e, beta_start_c), beta_end_c)
            beta = np.array([beta_start_c, beta_min, beta_end_c])
            w_c = np.full(3, (beta_end_c - beta_start_c) * radius * height / 3.0)
        else:
            beta = np.linspace(beta_start_c, beta_end_c, cfg.n_beta)
            d_beta = (beta_end_c - beta_start_c) / (cfg.n_beta - 1)
            w_c = np.full(cfg.n_beta, d_beta * radius * height)
            w_c[0] *= 0.5
            w_c[-1] *= 0.5
        cos_b, sin_b = np.cos(beta), np.sin(beta)
        h_c = frames.curved_gap(beta, ecc_x, ecc_y, self.curved_gap)
        p_c = p_c_elastic = self.pressure_law(h_c, "curved")
        capped_c = bool(np.any(p_c >= GT_CAP_PA)) if cfg.law == "gt" else False
        hdot_c = -(ecc_dot_x * cos_b + ecc_dot_y * sin_b)
        if chi > 0.0:
            p_c = p_c * np.maximum(1.0 - chi * hdot_c, 0.0)
        n_c = p_c * w_c
        # Node slip: piece surface point relative to the groove surface point, along
        # t = (-sin, cos) (frames.curved_node_slip, of = piece, relative_to = rotor).
        slip_c, rx_b, ry_b = frames.curved_node_slip(piece, rotor, cos_b, sin_b, radius)
        v_ref_c = radius * _FRICTION_SPIN_REF_RAD_S
        f_c = -cfg.mu_b * n_c * slip_c / np.sqrt(slip_c * slip_c + v_ref_c * v_ref_c)
        # On the piece: normal inward (-cos, -sin), friction along t.
        fcx = float(np.sum(-n_c * cos_b - f_c * sin_b))
        fcy = float(np.sum(-n_c * sin_b + f_c * cos_b))
        mc = float(np.sum(f_c)) * radius  # normals are radial through O_p
        # Reaction on the rotor at the node, moment about O_b.
        rfx = -(-n_c * cos_b - f_c * sin_b)
        rfy = -(-n_c * sin_b + f_c * cos_b)
        rotor_fx = float(np.sum(rfx))
        rotor_fy = float(np.sum(rfy))
        rotor_m = float(np.sum(rx_b * rfy - ry_b * rfx))
        load_c = float(np.sum(n_c))
        beta_mp = side * (beta - arc_center)
        if load_c > 1e-9:
            bcp = atan2(float(np.sum(n_c * sin_b)), float(np.sum(n_c * cos_b)))
            bcp += 2.0 * pi * round((0.5 * (beta_start_c + beta_end_c) - bcp) / (2.0 * pi))
            bmp_cp = side * (bcp - arc_center)
            lo, hi = min(beta_mp[0], beta_mp[-1]), max(beta_mp[0], beta_mp[-1])
            xi_c = (bmp_cp - 0.5 * (lo + hi)) / (0.5 * (hi - lo))
        else:
            xi_c = float("nan")
        curved = FaceResult(
            beta, h_c, p_c, n_c, f_c, slip_c, load_c, xi_c, float(-np.sum(f_c * slip_c)), capped_c,
            hdot_c,
        )

        # ---- flat face (frames: approach, tilt, wetted pad, slip; vane axes) ----
        flat_length = (
            flat_contact_length_m(self.geometry, theta, self.bush)
            if flat_length is None
            else flat_length
        )
        dry_flat = frames.dry_flat_length(self.full_flat, flat_length)
        wet_offset = frames.wet_offset(self.full_flat, flat_length)
        x_across, vx_across = frames.across_vane(piece, vane)
        approach = frames.flat_approach(side, x_across, self.shift)  # delta_k
        approach_rate = frames.flat_approach_rate(side, vx_across)
        flat_tilt = frames.flat_tilt(side, phi_k - vane.phi)  # gamma_k
        flat_tilt_rate = frames.flat_tilt(side, vphi_k - vane.omega)
        # s from the flat centre (+ chamber); the wetted pad is wet_offset -+ L_f(theta)/2
        if cfg.three_two_points:
            s = wet_offset + np.array([-0.5 * flat_length, 0.5 * flat_length])
            w_f = np.full(2, 0.5 * flat_length * height)
        else:
            s = wet_offset + np.linspace(-0.5 * flat_length, 0.5 * flat_length, cfg.n_s)
            d_s = flat_length / (cfg.n_s - 1)
            w_f = np.full(cfg.n_s, d_s * height)
            w_f[0] *= 0.5
            w_f[-1] *= 0.5
        # h = (c_f - approach) + s*tilt, the 9-DOF's pad argument.
        h_f = frames.flat_gap(s, self.flat_gap, approach, flat_tilt)
        p_f = p_f_elastic = self.pressure_law(h_f, "flat")
        capped_f = bool(np.any(p_f >= GT_CAP_PA)) if cfg.law == "gt" else False
        hdot_f = -approach_rate + s * flat_tilt_rate
        if chi > 0.0:
            p_f = p_f * np.maximum(1.0 - chi * hdot_f, 0.0)
        n_f = p_f * w_f
        # flat outward normal u (away from the vane), and v = z x u
        (ux, uy), (vx_, vy_) = frames.face_axes(arc_center)
        along = side * s  # node position from the flat centre, along v
        # Slip along t = side*v (world +y on both pieces), relative to the vane
        # (frames.flat_node_slip): side (v_k . v) + side phi_k' d_f, the same at every node,
        # kept as a per-node array like the curved face.
        slip_f = np.full(
            s.size, frames.flat_node_slip(piece, vane, side, arc_center, self.flat_offset)
        )
        f_f = -cfg.mu_b * n_f * slip_f / np.sqrt(slip_f * slip_f + _FRICTION_SLIDE_REF_M_S**2)
        n_sum = float(np.sum(n_f))
        t_sum = float(np.sum(f_f))
        ffx = n_sum * ux + t_sum * side * vx_
        ffy = n_sum * uy + t_sum * side * vy_
        # r x N u = -along * N;  r x (f side v) = d_f * side * f.
        mf = float(np.sum(-along * n_f)) + self.flat_offset * side * t_sum
        if n_sum > 1e-9:
            xi_f = (float(np.sum(n_f * s)) / n_sum - wet_offset) / (0.5 * flat_length)
        else:
            xi_f = float("nan")
        flat = FaceResult(
            s, h_f, p_f, n_f, f_f, slip_f, n_sum, xi_f, float(-np.sum(f_f * slip_f)), capped_f,
            hdot_f,
        )

        # ---- gas: five uniform strips (as evaluate) + the two linear segments ----
        corners = piece_contour_points(
            (x_k, y_k),
            arc_center,
            side,
            radius,
            self.half_arc,
            beta_start_c,
            beta_end_c,
            self.flat_offset,
            self.flat_half,
            dry_flat,
        )
        gas_fx = gas_fy = gas_m = 0.0
        wet_first = channel_first
        flat_half = self.flat_half
        for pressure_pa, start_key, end_key, segment in (
            (gas_start_c, "face_start", "land_start",
             (f"{name}:curved", face_start_c, beta_start_c)),
            (gas_end_c, "land_end", "face_end", (f"{name}:curved", beta_end_c, face_end_c)),
            (gas_end_c, "face_end", "flat_end", (f"{name}:fillet_end", 0.0, 1.0)),
            (gas_start_c, "flat_start", "face_start", (f"{name}:fillet_start", 0.0, 1.0)),
            (
                recess,
                "flat_dry" if wet_first else "flat_end",
                "flat_start" if wet_first else "flat_dry",
                (f"{name}:flat", -flat_half, -flat_half + dry_flat),
            ),
        ):  # fmt: skip
            seg = uniform_pressure_segment(
                pressure_pa, height, corners[start_key], corners[end_key], (x_k, y_k)
            )
            gas_fx += seg[0]
            gas_fy += seg[1]
            gas_m += seg[2]
            if ledger is not None:
                ledger.append(frames.LoadTerm(
                    f"piece_gas_{start_key}_{end_key}", "gas", name, None,
                    (float(seg[0]), float(seg[1])), float(seg[2]), segment,
                ))  # fmt: skip
        lin = linear_land_gas(gas_start_c, gas_end_c, beta_start_c, beta_end_c, radius, height)
        gas_fx += lin[0]
        gas_fy += lin[1]
        gas_m += lin[2]
        lf = linear_flat_gas(recess, chamber_c, flat_length, wet_offset, side, arc_center, height)
        gas_fx += lf[0]
        gas_fy += lf[1]
        gas_m += lf[2]

        if ledger is not None:
            self._piece_ledger(
                ledger, name, side, piece, rotor, vane, (rx_b, ry_b), cos_b, sin_b,
                n_c, p_c_elastic * w_c, f_c, n_f, p_f_elastic * w_f, f_f, along, (ux, uy),
                (vx_, vy_), lin, lf, (beta_start_c, beta_end_c), wet_offset, flat_length,
            )  # fmt: skip

        return PieceLoads(
            side=side,
            force=(gas_fx + fcx + ffx, gas_fy + fcy + ffy),
            moment=gas_m + mc + mf,
            gas_force=(gas_fx, gas_fy),
            gas_moment=gas_m,
            curved=curved,
            flat=flat,
            rotor_force=(rotor_fx, rotor_fy),
            rotor_moment=rotor_m,
            arc_center=arc_center,
            land=(beta_start_c, beta_end_c),
            flat_length=flat_length,
            wet_offset=wet_offset,
        )

    def _piece_ledger(
        self, ledger, name, side, piece, rotor, vane, r_b, cos_b, sin_b, n_c, n_c_elastic, f_c,
        n_f, n_f_elastic, f_f, along, u, v, lin, lf, land, wet_offset, flat_length,
    ) -> None:  # fmt: skip
        """Ledger entries of one piece by source; they sum to what ``piece_loads`` applies."""

        radius = self.radius
        rx_b, ry_b = r_b
        op, vp = piece.position, vane.position
        curved_seg = (f"{name}:curved", land[0], land[1])
        groove_seg = ("rotor:groove", land[0], land[1])
        flat_seg = (f"{name}:flat", wet_offset - 0.5 * flat_length, wet_offset + 0.5 * flat_length)

        def add(term_name, source, on, partner, fx, fy, m, segment):
            ledger.append(frames.LoadTerm(
                term_name, source, on, partner, (float(fx), float(fy)), float(m), segment
            ))  # fmt: skip

        # curved nodes: elastic normal, its damping increment, friction (node-wise reactions)
        n_c_damp = n_c - n_c_elastic
        for term_name, source, n_node, f_node in (
            ("curved_asperity", "asperity", n_c_elastic, 0.0 * f_c),
            ("curved_damping", "damping", n_c_damp, 0.0 * f_c),
            ("curved_boundary_friction", "friction", 0.0 * n_c, f_c),
        ):
            px = -n_node * cos_b - f_node * sin_b
            py = -n_node * sin_b + f_node * cos_b
            add(term_name, source, name, "rotor", np.sum(px), np.sum(py),
                np.sum(f_node) * radius, curved_seg)
            add(term_name, source, "rotor", name, np.sum(-px), np.sum(-py),
                np.sum(rx_b * -py - ry_b * -px), groove_seg)
        # flat nodes
        (ux, uy), (vx_, vy_) = u, v
        n_f_damp = n_f - n_f_elastic
        t_sum = float(np.sum(f_f))
        for term_name, source, fx, fy, m in (
            ("flat_asperity", "asperity", np.sum(n_f_elastic) * ux, np.sum(n_f_elastic) * uy,
             np.sum(-along * n_f_elastic)),
            ("flat_damping", "damping", np.sum(n_f_damp) * ux, np.sum(n_f_damp) * uy,
             np.sum(-along * n_f_damp)),
            ("flat_boundary_friction", "friction", t_sum * side * vx_, t_sum * side * vy_,
             self.flat_offset * side * t_sum),
        ):
            add(term_name, source, name, "vane", fx, fy, m, flat_seg)
            term = frames.LoadTerm(
                term_name, source, name, "vane", (float(fx), float(fy)), float(m)
            )
            ledger.append(frames.reaction(term, vp, op))
        # linear gas on the land and the wetted flat (no film in this model)
        add("piece_gas_land_linear", "gas", name, None, lin[0], lin[1], lin[2], curved_seg)
        add("piece_gas_flat_linear", "gas", name, None, lf[0], lf[1], lf[2], flat_seg)

    # ---- rotor ----

    def rotor_terms(
        self,
        theta: float,
        pose: RollerPose,
        bush_force,
        bush_moment,
        *,
        env: frames.LoadEnvironment | None = None,
        cylinder: frames.BodyState | None = None,
        pin: frames.BodyState | None = None,
        ledger: list | None = None,
    ) -> dict:
        """Gas, seal, journal reaction and friction on the rotor (2.6)."""

        cfg = self.config
        cylinder = frames.BodyState.fixed() if cylinder is None else cylinder
        pin = frames.pin_body(self.throw, theta, self.omega) if pin is None else pin
        if env is None:
            gx, gy, gm = self.gas_at(theta)
            v_slide = contact_sliding_speed_m_s(self.geometry, theta)
        else:
            gx, gy = frames.vector_to_world(cylinder, env.rotor_gas[:2])
            gm = env.rotor_gas[2]
            v_slide = env.seal_slide_speed_m_s
        rel_b = (pose.bore[0] - cylinder.x, pose.bore[1] - cylinder.y)
        bore_r = hypot(*rel_b)
        ux, uy = rel_b[0] / bore_r, rel_b[1] / bore_r
        tx, ty = -uy, ux
        sgn = v_slide / hypot(v_slide, _SEAL_SLIDE_REF_M_S)
        nc = self.seal_normal
        seal_fx = -nc * ux - cfg.mu_s * nc * sgn * tx
        seal_fy = -nc * uy - cfg.mu_s * nc * sgn * ty
        seal_m = -self.rotor_radius * cfg.mu_s * nc * sgn
        # CM offset r_G/B and the CM acceleration from the prescribed/replayed motion, the
        # deviation's own angular acceleration left out (spec 2.6).
        n_hat, tau_hat = frames.roller_axes(pose.phi)
        rgx = self.rotor_cm_n * n_hat[0] + self.rotor_cm_tau * tau_hat[0]
        rgy = self.rotor_cm_n * n_hat[1] + self.rotor_cm_tau * tau_hat[1]
        alpha_known = pose.phi_ddot_ref + pose.dphi_ddot
        agx = pose.bore_ddot[0] - alpha_known * rgy - pose.phi_dot**2 * rgx
        agy = pose.bore_ddot[1] + alpha_known * rgx - pose.phi_dot**2 * rgy
        fjx = self.m_r * agx - gx - seal_fx - bush_force[0]
        fjy = self.m_r * agy - gy - seal_fy - bush_force[1]
        # rotor spin relative to the pin, ccw (pin at -omega)
        rotor_spin = frames.BodyState(0.0, 0.0, pose.phi, 0.0, 0.0, pose.phi_dot)
        rel = frames.relative_spin(of=rotor_spin, relative_to=pin)
        mj = -cfg.mu_j * self.journal_radius * hypot(fjx, fjy) * np.sign(rel)
        cm_term = self.m_r * (rgx * pose.bore_ddot[1] - rgy * pose.bore_ddot[0])
        if ledger is not None:
            bore, pin_p, cyl_p = pose.bore, pin.position, cylinder.position

            def add(term_name, source, on, partner, fx, fy, m, on_point=None, partner_point=None):
                term = frames.LoadTerm(
                    term_name, source, on, partner, (float(fx), float(fy)), float(m)
                )
                ledger.append(term)
                if partner is not None:
                    ledger.append(frames.reaction(term, partner_point, on_point))

            add("rotor_gas", "gas", "rotor", None, gx, gy, gm)
            add("seal_normal", "seal", "rotor", "cylinder", -nc * ux, -nc * uy, 0.0, bore, cyl_p)
            add("seal_friction", "friction", "rotor", "cylinder",
                -cfg.mu_s * nc * sgn * tx, -cfg.mu_s * nc * sgn * ty, seal_m, bore, cyl_p)
            # the journal force is the reaction that closes the rotor's force balance (G-T)
            add("journal_reaction", "journal", "rotor", "pin", fjx, fjy, 0.0, bore, pin_p)
            add("journal_friction", "friction", "rotor", "pin", 0.0, 0.0, mj, bore, pin_p)
        # fmt: skip
        return {
            "gas": (gx, gy, gm),
            "seal": (seal_fx, seal_fy, seal_m),
            "journal": (fjx, fjy, mj),
            "cm": (rgx, rgy),
            "cm_term": cm_term,
            "moment_sum": gm + bush_moment + seal_m + mj,
            "v_slide": v_slide,
        }

    # ---- whole system ----

    def evaluate(self, theta: float, q, qdot, *, damping: bool, ledger: list | None = None) -> dict:
        """All loads at one state. ``q``/``qdot`` are the 7 positions / velocities."""

        q = np.asarray(q, dtype=float)
        qdot = np.asarray(qdot, dtype=float)
        pose = self.roller_pose(theta, float(q[6]), float(qdot[6]))
        chamber = self.chamber_pressures_at(theta)
        pieces = []
        for k, side in enumerate((1.0, -1.0)):
            pieces.append(
                self.piece_loads(
                    theta,
                    side,
                    tuple(q[3 * k : 3 * k + 3]),
                    tuple(qdot[3 * k : 3 * k + 3]),
                    pose,
                    damping=damping,
                    chamber=chamber,
                    ledger=ledger,
                )
            )
        fb = (pieces[0].rotor_force[0] + pieces[1].rotor_force[0],
              pieces[0].rotor_force[1] + pieces[1].rotor_force[1])
        mb = pieces[0].rotor_moment + pieces[1].rotor_moment
        rotor = self.rotor_terms(theta, pose, fb, mb, ledger=ledger)
        return {"pose": pose, "pieces": pieces, "FB": fb, "MB": mb, "rotor": rotor}

    def loads(
        self,
        ks: frames.KinematicState,
        env: frames.LoadEnvironment,
        *,
        damping: bool,
        ledger: list | None = None,
    ) -> dict:
        """:meth:`evaluate` at any :class:`frames.KinematicState` (spec §3.2).

        ``ks.rotor`` must carry ``ax, ay, alpha`` (the journal reaction reads them); the vane
        and cylinder may move (invariance tests). Same return as :meth:`evaluate`.
        """

        pose = self.pose_of(ks)
        chamber = (env.suction_pa, env.compression_pa)
        pieces = []
        for side in (1.0, -1.0):
            b = ks.pieces[side]
            pieces.append(
                self.piece_loads(
                    ks.theta, side, (b.x, b.y, b.phi), (b.vx, b.vy, b.omega), pose,
                    damping=damping, chamber=chamber, flat_length=env.flat_length_m,
                    vane=ks.vane, ledger=ledger,
                )
            )  # fmt: skip
        fb = (pieces[0].rotor_force[0] + pieces[1].rotor_force[0],
              pieces[0].rotor_force[1] + pieces[1].rotor_force[1])
        mb = pieces[0].rotor_moment + pieces[1].rotor_moment
        rotor = self.rotor_terms(
            ks.theta, pose, fb, mb, env=env, cylinder=ks.cylinder, pin=ks.pin, ledger=ledger
        )
        return {"pose": pose, "pieces": pieces, "FB": fb, "MB": mb, "rotor": rotor}

    def ledger(self, theta: float, q, qdot, *, damping: bool = True) -> tuple[list, dict]:
        """Load ledger at one state (spec §4): ``(terms, totals)``.

        ``terms`` is every load as a :class:`frames.LoadTerm`; ``totals`` is what the model
        applies, per body: each piece's force and moment, and the rotor's force (gas + bush
        + seal + journal reaction, = m_r a_G by construction) and moment (``moment_sum``).
        """

        terms: list = []
        ev = self.evaluate(theta, q, qdot, damping=damping, ledger=terms)
        totals = {}
        for side, piece in zip((1.0, -1.0), ev["pieces"], strict=True):
            totals[frames.body_name(side)] = (piece.force[0], piece.force[1], piece.moment)
        r = ev["rotor"]
        totals["rotor"] = (
            r["gas"][0] + ev["FB"][0] + r["seal"][0] + r["journal"][0],
            r["gas"][1] + ev["FB"][1] + r["seal"][1] + r["journal"][1],
            r["moment_sum"],
        )
        return terms, totals

    def static_residual(self, theta: float, q, qdot) -> np.ndarray:
        """Quasi-static residual (3.1): deviation inertia dropped, datum inertia kept (SI).

        Returns 7 entries: per piece (Fx, Fy [N], M [N m]) then the rotor moment [N m].
        The rotor entry is identically zero for M0 and M2 (dphi_r is not an unknown there).
        """

        ev = self.evaluate(theta, q, qdot, damping=False)
        res = np.zeros(7)
        for k, (side, piece) in enumerate(zip((1.0, -1.0), ev["pieces"], strict=True)):
            _, _, acc = self.piece_reference(theta, side)
            rx = self.piece_cm_out * cos(piece.arc_center)
            ry = self.piece_cm_out * sin(piece.arc_center)
            res[3 * k] = piece.force[0] - self.m_p * acc[0]
            res[3 * k + 1] = piece.force[1] - self.m_p * acc[1]
            res[3 * k + 2] = piece.moment - self.m_p * (rx * acc[1] - ry * acc[0])
        if self.config.roller == "M1":
            pose = ev["pose"]
            res[6] = ev["rotor"]["moment_sum"] - (self.i_r * pose.phi_ddot_ref + ev["rotor"]["cm_term"])
        return res

    def accelerations(self, theta: float, q, qdot) -> np.ndarray:
        """Dynamic (3.2) accelerations of the 7 positions (dphi_r'' = 0 unless M1)."""

        ev = self.evaluate(theta, q, qdot, damping=True)
        out = np.zeros(7)
        for k, piece in enumerate(ev["pieces"]):
            rx = self.piece_cm_out * cos(piece.arc_center)
            ry = self.piece_cm_out * sin(piece.arc_center)
            ax, ay, alpha = rigid_body_accelerations(
                self.m_p, self.i_p, piece.force[0], piece.force[1], piece.moment, rx, ry, qdot[3 * k + 2]
            )
            out[3 * k : 3 * k + 3] = (ax, ay, alpha)
        if self.config.roller == "M1":
            pose = ev["pose"]
            phi_ddot = (ev["rotor"]["moment_sum"] - ev["rotor"]["cm_term"]) / self.i_r
            out[6] = phi_ddot - pose.phi_ddot_ref
        return out


# ---------------------------------------------------------------------------------------------
# Linear gas segments (exact integrals, so a closed contour sums to zero to round-off)
# ---------------------------------------------------------------------------------------------


def linear_land_gas(
    p_start: float, p_end: float, beta_a: float, beta_b: float, radius: float, height: float
) -> tuple[float, float, float]:
    """Force and moment (about O_p) on a piece from ``p(beta)`` linear over its land.

    ``dF = -p n dA``, ``n = (cos, sin) beta`` outward, ``dA = R H dbeta``; radial, so no moment
    about the arc centre. Exact closed-form integral of the linear profile.
    """

    span = beta_b - beta_a
    k = (p_end - p_start) / span
    ic = p_start * (sin(beta_b) - sin(beta_a)) + k * (span * sin(beta_b) + cos(beta_b) - cos(beta_a))
    is_ = p_start * (cos(beta_a) - cos(beta_b)) + k * (-span * cos(beta_b) + sin(beta_b) - sin(beta_a))
    return -radius * height * ic, -radius * height * is_, 0.0


def linear_flat_gas(
    p_recess: float,
    p_mouth: float,
    length: float,
    wet_offset: float,
    side: float,
    arc_center: float,
    height: float,
) -> tuple[float, float, float]:
    """Force and moment (about O_p) on a piece from ``p(s)`` linear over the wetted flat.

    The flat's outward normal is ``-u`` (toward the vane), so ``dF = +p u H ds``; a point at
    ``s`` from the flat centre sits ``side*s`` along ``v``, giving ``dM = -side s p H ds`` over
    the wetted pad ``s = w -+ L/2``. Crank side at ``s = w - L/2``, own chamber at ``w + L/2``.
    """

    mean = 0.5 * (p_recess + p_mouth)
    drop = p_mouth - p_recess
    force = height * mean * length
    first = height * (drop * length * length / 12.0 + wet_offset * mean * length)
    moment = frames.flat_moment_to_world(side, first)
    return force * cos(arc_center), force * sin(arc_center), moment




# ---------------------------------------------------------------------------------------------
# Quasi-static solve (A)
# ---------------------------------------------------------------------------------------------
#
# Given the groove pose the two pieces do not interact, so each is a 3-unknown problem. The
# rotor attitude deviation (M1) acts on them only through the wedge squeeze -- 1 um of groove
# travel is ~1 kN of squeeze -- which makes a joint 7-unknown Newton step badly scaled. M1 is
# therefore solved as a bracketed scalar root on dphi_r around the per-piece solves. The
# equations are the 7 of spec 3.1 either way.

#: Unknown / residual scales (3.1): um, mrad; N, N m per 1 mm.
_PIECE_POS_SCALE = np.array([1e-6, 1e-6, 1e-3])
_PIECE_RES_SCALE = np.array([1.0, 1.0, 1e-3])
_ROOT_TOL = 1e-7  # max scaled residual accepted as converged (N, N m/mm)


@dataclass
class StaticFrame:
    theta: float
    q: np.ndarray
    status: str  # ok | floating | fail
    residual_norm: float  # max scaled residual over the active equations
    condition: float
    reason: str = ""
    rotor_residual_nm: float = 0.0


def _piece_residual(model: Bush6Model, theta, side, pos, vel, pose, chamber) -> np.ndarray:
    piece = model.piece_loads(
        theta, side, tuple(pos), tuple(vel), pose, damping=False, chamber=chamber
    )
    _, _, acc = model.piece_reference(theta, side)
    rx = model.piece_cm_out * cos(piece.arc_center)
    ry = model.piece_cm_out * sin(piece.arc_center)
    return np.array(
        [
            piece.force[0] - model.m_p * acc[0],
            piece.force[1] - model.m_p * acc[1],
            piece.moment - model.m_p * (rx * acc[1] - ry * acc[0]),
        ]
    )


def piece_guesses(model: Bush6Model, theta: float, side: float) -> list[np.ndarray]:
    """Datum, and the piece pushed onto the vane / into the groove, +-y."""

    pos, _, _ = model.piece_reference(theta, side)
    base = np.array([pos[0], pos[1], 0.0])
    out = [base.copy()]
    for dx in (-(model.flat_gap - 1.0e-6), model.curved_gap - model.shift - 1.0e-6):
        for dy in (0.0, -10.0e-6, 10.0e-6):
            g = base.copy()
            g[0] += side * dx
            g[1] += dy
            out.append(g)
    return out


def solve_piece(
    model: Bush6Model,
    theta: float,
    side: float,
    pose: RollerPose,
    vel: np.ndarray,
    guesses: list[np.ndarray],
    chamber,
) -> tuple[np.ndarray, float]:
    """One piece's quasi-static equilibrium; returns (pos, max scaled residual)."""

    from scipy.optimize import root

    pos_ref, _, _ = model.piece_reference(theta, side)
    base = np.array([pos_ref[0], pos_ref[1], 0.0])

    def fun(z):
        pos = base + z * _PIECE_POS_SCALE
        return _piece_residual(model, theta, side, pos, vel, pose, chamber) / _PIECE_RES_SCALE

    best = None
    for guess in guesses:
        z0 = (np.asarray(guess) - base) / _PIECE_POS_SCALE
        for method in ("hybr", "lm"):
            opts = {"xtol": 1e-13} if method == "hybr" else {"xtol": 1e-14, "ftol": 1e-14}
            try:
                sol = root(fun, z0, method=method, options=opts)
            except (ValueError, FloatingPointError, np.linalg.LinAlgError):
                continue
            if not np.all(np.isfinite(sol.x)):
                continue
            norm = float(np.max(np.abs(fun(sol.x))))
            if best is None or norm < best[1]:
                best = (sol.x.copy(), norm)
            if norm < _ROOT_TOL:
                return base + sol.x * _PIECE_POS_SCALE, norm
    if best is None:
        return base, float("inf")
    return base + best[0] * _PIECE_POS_SCALE, best[1]


def solve_static_frame(
    model: Bush6Model,
    theta: float,
    qdot: np.ndarray,
    *,
    q_prev_dev: np.ndarray | None = None,
    dphi_guess: float = 0.0,
) -> StaticFrame:
    """Quasi-static frame. ``q_prev_dev``: previous frame's deviation from its datum."""

    chamber = model.chamber_pressures_at(theta)
    q_ref, _ = model.reference_state(theta)
    cache: dict[float, tuple[np.ndarray, float]] = {}

    def pieces_at(dphi: float) -> tuple[np.ndarray, float]:
        if dphi in cache:
            return cache[dphi]
        pose = model.roller_pose(theta, dphi, float(qdot[6]))
        q = q_ref.copy()
        q[6] = dphi
        worst = 0.0
        for k, side in enumerate((1.0, -1.0)):
            guesses = []
            if cache:  # nearest dphi already solved in this frame (bracketing walk)
                near = min(cache, key=lambda d: abs(d - dphi))
                guesses.append(cache[near][0][3 * k : 3 * k + 3])
            if q_prev_dev is not None:
                guesses.append(q_ref[3 * k : 3 * k + 3] + q_prev_dev[3 * k : 3 * k + 3])
            guesses += piece_guesses(model, theta, side)
            pos, norm = solve_piece(
                model, theta, side, pose, qdot[3 * k : 3 * k + 3], guesses, chamber
            )
            q[3 * k : 3 * k + 3] = pos
            worst = max(worst, norm)
        cache[dphi] = (q, worst)
        return q, worst

    def rotor_res(dphi: float) -> float:
        q, _ = pieces_at(dphi)
        return float(model.static_residual(theta, q, qdot)[6])

    rotor_resid = 0.0
    if model.config.roller == "M1":
        from scipy.optimize import brentq

        # Bracket the rotor moment root walking out from the guess. The residual is monotone
        # in dphi_r through the wedge squeeze.
        # Expand on BOTH sides of the guess: on a stretch where neither piece is wedged the
        # residual is flat, and a one-sided walk chosen there can run away from the root.
        # |dphi_r| <= 5 mrad is 125 um of groove travel, far past every clearance.
        step = 2.0e-6  # rad: 0.05 um of groove travel
        centre = dphi_guess
        f_c = rotor_res(centre)
        a = b = None
        lo, f_lo, hi, f_hi = centre, f_c, centre, f_c
        while step < 5.0e-3:
            new_lo, new_hi = centre - step, centre + step
            f_new_lo, f_new_hi = rotor_res(new_lo), rotor_res(new_hi)
            if np.sign(f_new_hi) != np.sign(f_hi):
                a, b = hi, new_hi
                break
            if np.sign(f_new_lo) != np.sign(f_lo):
                a, b = new_lo, lo
                break
            lo, f_lo, hi, f_hi = new_lo, f_new_lo, new_hi, f_new_hi
            step *= 1.6
        if a is None:
            q, worst = pieces_at(centre)
            return StaticFrame(
                theta, q, "fail", worst, float("inf"), "rotor moment not bracketed", f_c
            )
        dphi = brentq(rotor_res, min(a, b), max(a, b), xtol=1e-14, rtol=1e-13, maxiter=200)
        q, worst = pieces_at(dphi)
        rotor_resid = rotor_res(dphi)
    else:
        q, worst = pieces_at(0.0)

    # Condition number of the scaled Jacobian of the active equations at the solution.
    act = [0, 1, 2, 3, 4, 5] + ([6] if model.config.roller == "M1" else [])
    pos_scale = np.r_[_PIECE_POS_SCALE, _PIECE_POS_SCALE, 1e-3][act]
    res_scale = np.r_[_PIECE_RES_SCALE, _PIECE_RES_SCALE, 1e-3][act]

    def fun_full(z):
        qq = q.copy()
        qq[act] = q[act] + z * pos_scale
        return model.static_residual(theta, qq, qdot)[act] / res_scale

    n = len(act)
    jac = np.empty((n, n))
    for i in range(n):
        dz = np.zeros(n)
        dz[i] = 1e-4
        jac[:, i] = (fun_full(dz) - fun_full(-dz)) / 2e-4
    try:
        cond = float(np.linalg.cond(jac))
    except np.linalg.LinAlgError:
        cond = float("inf")
    norm = float(np.max(np.abs(fun_full(np.zeros(n)))))
    ev = model.evaluate(theta, q, qdot, damping=False)
    loads = [p.curved.load_n + p.flat.load_n for p in ev["pieces"]]
    status, reason = "ok", ""
    if not np.isfinite(norm) or norm > 1e-4:
        status, reason = "floating", f"no convergence (|R| = {norm:.2e})"
    elif not np.isfinite(cond) or cond > 1e10:
        status, reason = "floating", f"cond(J) = {cond:.2e}"
    elif min(loads) < LOAD_THRESHOLD_N:
        status, reason = "floating", f"piece contact load {min(loads):.3g} N"
    return StaticFrame(theta, q, status, norm, cond, reason, rotor_resid)


def solve_static_orbit(
    model: Bush6Model, thetas: np.ndarray, *, velocities: np.ndarray | None = None, progress=None
) -> list[StaticFrame]:
    """Continuation over crank angles (3.1). ``velocities``: (n, 7) absolute rates for the
    friction direction (None = datum velocities, the first pass)."""

    frames: list[StaticFrame] = []
    dev = None
    dphi = 0.0
    for j, theta in enumerate(thetas):
        q_ref, v_ref = model.reference_state(float(theta))
        qdot = v_ref if velocities is None else velocities[j]
        frame = solve_static_frame(model, float(theta), qdot, q_prev_dev=dev, dphi_guess=dphi)
        if frame.status == "fail" and dev is not None:
            frame2 = solve_static_frame(model, float(theta), qdot)
            if frame2.residual_norm < frame.residual_norm:
                frame = frame2
        frames.append(frame)
        if frame.status != "fail":
            dev = frame.q - q_ref
            dev[6] = frame.q[6]
            dphi = float(frame.q[6])
        if progress is not None:
            progress(j, frame)
    return frames


@dataclass
class TwoPassOrbit:
    """Result of :func:`solve_static_orbit_two_pass` (spec 3.1)."""

    first: list[StaticFrame]  # pass 1: friction from the datum (prescribed-motion) velocities
    frames: list[StaticFrame]  # pass 2: friction from pass 1's own rates -- the result
    rates: np.ndarray  # (n, 7) absolute rates pass 2 used (SI, per second)
    position_diff_um_max: float | None  # max |pass 2 - pass 1| over frames ok in both
    angle_diff_mrad_max: float | None


def solve_static_orbit_two_pass(
    model: Bush6Model, thetas: np.ndarray, *, progress=None
) -> TwoPassOrbit:
    """Quasi-static orbit with the friction direction updated once (spec 3.1).

    Pass 1 solves every crank angle with the datum velocities. Its positions are then
    differentiated in crank angle to give the rates the regularised Coulomb friction sees, and
    pass 2 re-solves every angle with them. Only one update is made; the pass difference is
    returned so the caller can report how far the friction direction moved the solution.

    * Frames that are not ``ok`` in pass 1 (``floating`` or ``fail``) do not enter the rates:
      their deviation from the datum is replaced by periodic linear interpolation between the
      ``ok`` frames before differencing, so one bad frame cannot put a spurious velocity on its
      two neighbours.
    * The rates are local central differences in crank angle times ``omega``, not a Fourier
      derivative: the gas load steps at the seal-over bridge and a global series rings there
      (spurious m/s slide speeds).

    ``thetas`` must be uniformly spaced over one full turn (the differences wrap around).
    """

    thetas = np.asarray(thetas, dtype=float)
    pass1 = solve_static_orbit(model, thetas, progress=progress)
    q1 = np.array([f.q for f in pass1])
    ok1 = np.array([f.status == "ok" for f in pass1])
    q_ref = np.array([model.reference_state(float(t))[0] for t in thetas])
    dev = q1 - q_ref
    if ok1.sum() >= 2 and not ok1.all():
        good = np.where(ok1)[0]
        for c in range(7):
            dev[~ok1, c] = np.interp(np.where(~ok1)[0], good, dev[good, c], period=len(thetas))
    q_abs = q_ref + dev
    dth = thetas[1] - thetas[0]
    rates = (np.roll(q_abs, -1, axis=0) - np.roll(q_abs, 1, axis=0)) / (2.0 * dth) * model.omega
    pass2 = solve_static_orbit(model, thetas, velocities=rates, progress=progress)
    q2 = np.array([f.q for f in pass2])
    ok2 = np.array([f.status == "ok" for f in pass2])
    both = ok1 & ok2
    d = np.abs(q2 - q1)[both]
    return TwoPassOrbit(
        first=pass1,
        frames=pass2,
        rates=rates,
        position_diff_um_max=float(d[:, [0, 1, 3, 4]].max() * 1e6) if both.any() else None,
        angle_diff_mrad_max=float(d[:, [2, 5, 6]].max() * 1e3) if both.any() else None,
    )


# ---------------------------------------------------------------------------------------------
# Dynamics (B)
# ---------------------------------------------------------------------------------------------


@dataclass
class DynamicOrbit:
    """Final revolution of the dynamic run, on the requested output angles."""

    theta: np.ndarray  # output crank angles (rad, in [0, 2 pi))
    q: np.ndarray  # (n, 7) positions
    qdot: np.ndarray  # (n, 7) velocities
    revolutions: int
    periodic: bool
    period_pos_diff_m: float  # max |q(rev N) - q(rev N-1)|, piece positions
    period_ang_diff_rad: float  # same, angles
    nfev: int
    wall_s: float
    events: list  # contact transitions: dict(theta_deg, face, direction, approach_m_s)
    last_revs: np.ndarray | None = None  # (revs, n, 14) kept when not periodic


def _active_dofs(model: Bush6Model) -> list[int]:
    return [0, 1, 2, 3, 4, 5] + ([6] if model.config.roller == "M1" else [])


def integrate_dynamic(
    model: Bush6Model,
    q0: np.ndarray,
    qdot0: np.ndarray,
    out_thetas: np.ndarray,
    *,
    revolutions: int = 4,
    max_revolutions: int = 8,
    rtol: float = 1.0e-6,
    velocity_atol: float = 1.0e-6,
    max_step_deg: float = 0.1,
    pos_tol_m: float = 0.1e-6,
    ang_tol_rad: float = 0.01e-3,
    method: str = "BDF",
    events: bool = True,
) -> DynamicOrbit:
    """Integrate the contact dynamics from theta = 0 to a periodic orbit (3.2)."""

    import time

    from scipy.integrate import solve_ivp

    act = _active_dofs(model)
    n_act = len(act)
    omega = model.omega
    period = FULL_TURN_RAD / omega
    q_fixed = np.asarray(q0, dtype=float).copy()
    qd_fixed = np.zeros(7)
    counter = {"nfev": 0}

    def unpack(y):
        q = q_fixed.copy()
        qd = qd_fixed.copy()
        q[act] = y[:n_act]
        qd[act] = y[n_act:]
        return q, qd

    def rhs(t, y):
        counter["nfev"] += 1
        q, qd = unpack(y)
        acc = model.accelerations(omega * t, q, qd)
        return np.concatenate((y[n_act:], acc[act]))

    memo: dict = {}

    def loads(t, y):
        key = (t, y.tobytes())
        if key not in memo:
            if len(memo) > 64:
                memo.clear()
            q, qd = unpack(y)
            ev = model.evaluate(omega * t, q, qd, damping=True)
            memo[key] = [
                ev["pieces"][0].curved.load_n,
                ev["pieces"][0].flat.load_n,
                ev["pieces"][1].curved.load_n,
                ev["pieces"][1].flat.load_n,
            ]
        return memo[key]

    event_fns = []
    if events:
        for i in range(4):

            def fn(t, y, i=i):
                return loads(t, y)[i] - LOAD_THRESHOLD_N

            fn.terminal = False
            event_fns.append(fn)

    atol = np.empty(2 * n_act)
    for j, dof in enumerate(act):
        atol[j] = 1.0e-8 if dof in (2, 5, 6) else 1.0e-10
    atol[n_act:] = velocity_atol

    y0 = np.concatenate((np.asarray(q0, float)[act], np.asarray(qdot0, float)[act]))
    out_thetas = np.asarray(out_thetas, dtype=float)
    # One revolution per call, sampled only at the output angles: dense output over every
    # BDF step of 4-8 revolutions held hundreds of MB per run.
    started = time.perf_counter()
    revs: list[np.ndarray] = []
    rev_events: list[list] = []
    y_now = y0
    pos_cols = [j for j, d in enumerate(act) if d not in (2, 5, 6)]
    ang_cols = [j for j, d in enumerate(act) if d in (2, 5, 6)]
    periodic = False
    pos_diff = ang_diff = float("inf")
    while len(revs) < max_revolutions:
        r = len(revs)
        t0 = r * period
        t_eval = np.append(t0 + out_thetas / omega, t0 + period)
        sol = solve_ivp(
            rhs,
            (t0, t0 + period),
            y_now,
            method=method,
            rtol=rtol,
            atol=atol,
            max_step=np.radians(max_step_deg) / omega,
            t_eval=t_eval,
            events=event_fns or None,
        )
        if not sol.success:
            raise RuntimeError(f"Contact dynamics integration failed: {sol.message}")
        revs.append(sol.y[:, :-1].T.copy())
        evs = []
        if events:
            for i, (te, ye) in enumerate(zip(sol.t_events, sol.y_events, strict=True)):
                for t_ev, y_ev in zip(te, ye, strict=True):
                    evs.append((float(t_ev), FACES[i], y_ev.copy()))
        rev_events.append(evs)
        y_now = sol.y[:, -1]
        memo.clear()
        if len(revs) >= max(revolutions, 2):
            diff = np.abs(revs[-1][:, :n_act] - revs[-2][:, :n_act])
            pos_diff = float(diff[:, pos_cols].max())
            ang_diff = float(diff[:, ang_cols].max())
            periodic = pos_diff <= pos_tol_m and ang_diff <= ang_tol_rad
            if periodic:
                break
    revs_done = len(revs)
    wall = time.perf_counter() - started
    last = revs[-1]
    keep = None if periodic else np.array(revs[-4:])
    q_out = np.repeat(q_fixed[None, :], len(out_thetas), axis=0)
    qd_out = np.zeros((len(out_thetas), 7))
    q_out[:, act] = last[:, :n_act]
    qd_out[:, act] = last[:, n_act:]

    # Contact transitions in the final revolution, with the closing speed of the face's
    # closest node at that instant (negative = closing).
    ev_rows = []
    for t_ev, face, y_ev in rev_events[-1]:
        q, qd = unpack(y_ev)
        evv = model.evaluate(omega * t_ev, q, qd, damping=True)
        k = 0 if face.startswith("in") else 1
        piece = evv["pieces"][k]
        res = piece.curved if face.endswith("curved") else piece.flat
        i_min = int(np.argmin(res.h))
        hdot = float(res.hdot[i_min])
        ev_rows.append(
            {
                "theta_deg": float(np.degrees(omega * t_ev) % 360.0),
                "face": face,
                "direction": "on" if hdot < 0.0 else "off",
                "hdot_m_s": hdot,
            }
        )
    ev_rows.sort(key=lambda r: r["theta_deg"])
    return DynamicOrbit(
        theta=np.asarray(out_thetas, dtype=float),
        q=q_out,
        qdot=qd_out,
        revolutions=revs_done,
        periodic=periodic,
        period_pos_diff_m=pos_diff,
        period_ang_diff_rad=ang_diff,
        nfev=counter["nfev"],
        wall_s=wall,
        events=ev_rows,
        last_revs=keep,
    )


def fourier_rate(values: np.ndarray, omega: float) -> np.ndarray:
    """d/dt of a periodic sequence sampled uniformly over one turn (columns = channels)."""

    values = np.asarray(values, dtype=float)
    n = values.shape[0]
    coeffs = np.fft.rfft(values, axis=0)
    k = np.arange(coeffs.shape[0])
    if n % 2 == 0:
        k = k.astype(complex)
        k[-1] = 0.0  # drop the Nyquist term's derivative (it is not real-representable)
    deriv = np.fft.irfft(coeffs * (1j * k)[:, None] if values.ndim > 1 else coeffs * 1j * k, n=n, axis=0)
    return deriv * omega
