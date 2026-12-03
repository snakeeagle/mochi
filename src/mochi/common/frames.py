"""Coordinates, kinematics and slip: the one place they are defined.

docs/DIRECTION_AUDIT_SPEC.md §3.

Conventions (the same as the head of ``docs/notation.md``):

* World frame: origin at the cylinder centre ``O``; ``+x`` toward the suction (IN) side,
  ``+y`` toward the vane and the chamber-side opening.
* Crank angle ``theta``: 0 at top dead centre, **clockwise** positive. Body attitudes
  ``phi`` (rotor), ``phi_k`` (piece) and the groove angle ``beta``: **counter-clockwise**
  positive.
* ``side``: IN = +1, OUT = -1. The two bush pieces are mirror images about the vane, the
  mirror being ``x -> -x``.
* A load is always (receiving body, force on it, moment about that body's reference point).
  Reference points: rotor ``O_b`` (bore centre), piece ``O_p``, crank pin ``O_c``, vane mid-line
  origin, cylinder ``O``.
* Slip is always "surface ``of`` relative to surface ``relative_to``", by argument name.

Every function here keeps the exact floating-point expression its callers used before the
module existed (2026-12-03), so moving a caller onto it is bitwise neutral. Where two models
wrote the same quantity in two arithmetic orders, both forms are kept under names that say
which caller uses them; the docstring of each says so.

This module is below ``geometry`` and ``rigid_body``: it imports no other ``mochi`` module.
"""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass, field, replace
from math import cos, pi, sin

import numpy as np

Vec = tuple[float, float]

IN = 1.0
OUT = -1.0
SIDES = (IN, OUT)


# ---------------------------------------------------------------------------------------------
# State
# ---------------------------------------------------------------------------------------------


@dataclass(frozen=True)
class BodyState:
    """Position, attitude and their rates of one planar body (world frame, SI).

    ``(x, y)`` is the body's reference point (rotor ``O_b``, piece ``O_p``, crank pin ``O_c``,
    vane mid-line origin, cylinder ``O``), ``phi`` its counter-clockwise attitude, ``omega``
    its counter-clockwise spin. ``ax, ay, alpha`` are the reference point's acceleration and
    the angular acceleration; only loads that are reactions of the motion (the G-T journal
    reaction) read them.
    """

    x: float
    y: float
    phi: float
    vx: float
    vy: float
    omega: float
    ax: float = 0.0
    ay: float = 0.0
    alpha: float = 0.0

    @classmethod
    def fixed(cls) -> BodyState:
        return cls(0.0, 0.0, 0.0, 0.0, 0.0, 0.0)

    @property
    def position(self) -> Vec:
        return (self.x, self.y)

    @property
    def velocity(self) -> Vec:
        return (self.vx, self.vy)


@dataclass(frozen=True)
class KinematicState:
    """Every body at one instant.

    ``pieces`` maps ``side`` (+1 IN, -1 OUT) to the piece. ``pin`` is the crank pin (centre
    ``O_c``, spin ``-omega``: the shaft turns clockwise). The vane and the cylinder are fixed
    in every analysis; only the invariance tests (T5) move them.
    """

    theta: float
    rotor: BodyState
    pieces: Mapping[float, BodyState]
    pin: BodyState
    vane: BodyState = field(default_factory=BodyState.fixed)
    cylinder: BodyState = field(default_factory=BodyState.fixed)
    #: ``(e_c, e_c')`` = ``O_b - O_c`` and its rate, when the state was integrated in these
    #: variables (the 9-DOF orbit). Carried exactly because ``(O_c + e) - O_c`` is not ``e`` in
    #: floating point; ``None`` means "compute it from ``rotor`` and ``pin``".
    journal: tuple[Vec, Vec] | None = None

    def journal_offset(self) -> tuple[Vec, Vec]:
        """``e_c = O_b - O_c`` and ``e_c' = O_b' - O_c'``."""

        if self.journal is not None:
            return self.journal
        return (
            (self.rotor.x - self.pin.x, self.rotor.y - self.pin.y),
            relative_velocity(self.rotor, self.pin),
        )

    def bodies(self) -> dict[str, BodyState]:
        """Ledger names (``LoadTerm.on``) to bodies."""

        out = {"rotor": self.rotor, "pin": self.pin, "vane": self.vane, "cylinder": self.cylinder}
        for side, piece in self.pieces.items():
            out[body_name(side)] = piece
        return out


@dataclass(frozen=True)
class LoadEnvironment:
    """The non-kinematic inputs of the load models at one instant (prescribed from ``theta``).

    ``rotor_gas`` is the chamber gas force and moment on the rotor in the cylinder's axes
    (moment about ``O_b``); the chamber pressures bound the vane (suction faces IN, compression
    OUT); ``flat_length_m`` is the wetted flat length; the speeds are the prescribed journal
    entrainment (m/s), the pin-rotor relative spin (rad/s) and the seal sliding speed (m/s).
    Production builds one from ``theta``; the audit tests build their own (mirror swaps the
    two chamber pressures and reverses the speeds and the gas ``x``/moment).
    """

    rotor_gas: tuple[float, float, float]
    suction_pa: float
    compression_pa: float
    flat_length_m: float
    journal_entrainment_m_s: float = 0.0
    journal_relative_speed_rad_s: float = 0.0
    seal_slide_speed_m_s: float = 0.0


def body_name(side: float) -> str:
    """Ledger name of the piece on ``side``: ``"piece+1"`` (IN) or ``"piece-1"`` (OUT)."""

    return "piece+1" if side > 0.0 else "piece-1"


# ---------------------------------------------------------------------------------------------
# Crank pin, rotor axes, groove, piece datum
# ---------------------------------------------------------------------------------------------


def crank_pin_position(throw: float, theta: float) -> Vec:
    """Crank pin centre ``O_c = e (sin theta, cos theta)`` (the rotor centre when prescribed)."""

    return (throw * sin(theta), throw * cos(theta))


def crank_pin(throw: float, theta: float, omega: float) -> tuple[Vec, Vec, Vec]:
    """Crank pin ``O_c = e (sin theta, cos theta)``, its velocity and acceleration.

    ``theta`` clockwise from top dead centre at constant ``omega``. The acceleration is
    ``-omega^2 O_c`` written as ``-omega * omega * O_c`` (the G-T ``roller_pose`` form).
    """

    pos = crank_pin_position(throw, theta)
    vel = (throw * omega * cos(theta), -throw * omega * sin(theta))
    acc = (-omega * omega * pos[0], -omega * omega * pos[1])
    return pos, vel, acc


def pin_body(throw: float, theta: float, omega: float) -> BodyState:
    """The crank pin as a body: centre ``O_c``, spin ``-omega`` (clockwise shaft)."""

    pos, vel, acc = crank_pin(throw, theta, omega)
    return BodyState(pos[0], pos[1], -theta, vel[0], vel[1], -omega, acc[0], acc[1], 0.0)


def roller_axes(phi: float) -> tuple[Vec, Vec]:
    """Rotor axes at attitude ``phi``: ``n = (cos, sin) phi`` toward the groove, ``tau = z x n``."""

    return (cos(phi), sin(phi)), (-sin(phi), cos(phi))


def groove_centre(rotor: BodyState, lever: float) -> tuple[Vec, Vec]:
    """Groove centre ``O_h = O_b + l_g n`` and its velocity ``O_b' + l_g phi' tau``."""

    n_hat, tau_hat = roller_axes(rotor.phi)
    pos = (rotor.x + lever * n_hat[0], rotor.y + lever * n_hat[1])
    vel = (
        rotor.vx + lever * rotor.omega * tau_hat[0],
        rotor.vy + lever * rotor.omega * tau_hat[1],
    )
    return pos, vel


def groove_height_on_vane(throw, lever, theta):
    """Groove-centre height ``y_h = e cos(theta) + sqrt(l_g^2 - e^2 sin^2 theta)`` (slider-crank).

    The y of :func:`groove_centre` on the prescribed motion, where the rotor attitude keeps
    ``O_h`` on the vane line (``x_h = 0``). Accepts arrays (``numpy``); any length unit, as long
    as ``throw`` and ``lever`` share it. For the rig records, which see only the height.
    """

    return throw * np.cos(theta) + np.sqrt(lever**2 - (throw * np.sin(theta)) ** 2)


def piece_reference(
    throw: float,
    lever: float,
    shift: float,
    theta: float,
    omega: float,
    side: float,
    reference_attitude: tuple[float, float, float],
) -> tuple[Vec, Vec, Vec]:
    """Prescribed piece datum ``O_p,ref = O_c + l_g n(phi_ref) + side * shift * x_hat``.

    ``reference_attitude`` is ``(phi_ref, phi_ref', phi_ref'')``
    (``rigid_body._reference_attitude``).
    Returns position, velocity and acceleration; ``phi_k,ref = 0``. The acceleration keeps the
    G-T form ``-omega * omega * throw * sin(theta)`` (not ``crank_pin``'s ``-omega^2 O_c``,
    which rounds differently in the last place).
    """

    phi, phi_dot, phi_ddot = reference_attitude
    n_hat, tau_hat = roller_axes(phi)
    pos = (
        throw * sin(theta) + lever * n_hat[0] + side * shift,
        throw * cos(theta) + lever * n_hat[1],
    )
    vel = (
        throw * omega * cos(theta) + lever * phi_dot * tau_hat[0],
        -throw * omega * sin(theta) + lever * phi_dot * tau_hat[1],
    )
    acc = (
        -omega * omega * throw * sin(theta)
        + lever * (phi_ddot * tau_hat[0] - phi_dot * phi_dot * n_hat[0]),
        -omega * omega * throw * cos(theta)
        + lever * (phi_ddot * tau_hat[1] - phi_dot * phi_dot * n_hat[1]),
    )
    return pos, vel, acc


# ---------------------------------------------------------------------------------------------
# Piece faces
# ---------------------------------------------------------------------------------------------


def face_centre_angle(side: float, phi_k: float) -> float:
    """World angle of the curved-face centre (= the flat's outward normal): ``(0 | pi) + phi_k``."""

    return (0.0 if side > 0.0 else pi) + phi_k


def face_axes(arc_center: float) -> tuple[Vec, Vec]:
    """Flat axes from the face-centre angle: outward normal ``u`` (off the vane) and ``v = z x u``.

    ``u`` is mirrored between the pieces (``+x`` IN, ``-x`` OUT), ``v`` is too (``+y`` IN,
    ``-y`` OUT). "Along the vane toward the chamber" is ``side * v`` (``+y`` on both).
    """

    return (cos(arc_center), sin(arc_center)), (-sin(arc_center), cos(arc_center))


def to_frame(body: BodyState, point: Vec) -> Vec:
    """``point`` (world) in ``body``'s axes about its reference point."""

    dx, dy = point[0] - body.x, point[1] - body.y
    c, s = cos(body.phi), sin(body.phi)
    return (c * dx + s * dy, -s * dx + c * dy)


def vector_to_frame(body: BodyState, vec: Vec) -> Vec:
    """A free vector (world) in ``body``'s axes."""

    c, s = cos(body.phi), sin(body.phi)
    return (c * vec[0] + s * vec[1], -s * vec[0] + c * vec[1])


def vector_to_world(body: BodyState, vec: Vec) -> Vec:
    """A free vector in ``body``'s axes, back to world."""

    c, s = cos(body.phi), sin(body.phi)
    return (c * vec[0] - s * vec[1], s * vec[0] + c * vec[1])


def flat_approach(side: float, x_k: float, shift: float) -> float:
    """Flat approach ``delta_k = shift - side * x_k`` (0 at the datum, + toward the vane).

    ``x_k`` is the piece's position across the vane, in the vane's axes.
    """

    return shift - side * x_k


def flat_approach_rate(side: float, vx_k: float) -> float:
    """``d delta_k / dt = -side * vx_k`` (``vx_k`` across the vane, relative to it)."""

    return -side * vx_k


def flat_tilt(side: float, phi_k: float) -> float:
    """Flat tilt ``gamma_k = -side * phi_k`` (pad-local, mirrored); also its rate from ``phi_k'``.

    A counter-clockwise ``phi_k`` moves the flat point at ``s`` by ``-phi_k s`` in x: toward
    the vane on IN, away on OUT, so ``h = h_c - side phi_k s``. ``phi_k`` is relative to the vane.
    """

    return -side * phi_k


def flat_moment_to_world(side: float, moment_local: float) -> float:
    """Pad-local flat moment (about the tilt ``gamma_k``) to the world piece moment: ``-side M``.

    The conjugate of :func:`flat_tilt`: ``M_world phi_k' = M_local gamma_k'`` with
    ``gamma_k = -side phi_k``. Change one, change both.
    """

    return -side * moment_local


def dry_flat_length(full_length: float, wetted_length: float) -> float:
    """Length of the flat that overhangs the vane tip round and runs dry."""

    return max(full_length - wetted_length, 0.0)


def wet_offset(full_length: float, wetted_length: float) -> float:
    """Shift of the wetted-pad centre from the flat centre, ``w = (L_full - L_wet) / 2``."""

    return 0.5 * dry_flat_length(full_length, wetted_length)


def wetted_pad(full_length: float, wetted_length: float) -> tuple[float, float]:
    """Ends of the wetted pad in ``s`` from the flat centre (+ chamber): ``w -+ L_f(theta)/2``.

    Since 2026-12-03 every flat coordinate ``s`` is measured from the centre of the whole flat
    ``L_f``; the dry strip ``[-L_f/2, -L_f/2 + 2w]`` is at the crank end.
    """

    wet = wet_offset(full_length, wetted_length)
    return wet - 0.5 * wetted_length, wet + 0.5 * wetted_length


def curved_gap(beta, ecc_x: float, ecc_y: float, clearance: float):
    """Curved separation ``h(beta) = c_c - (e_x cos beta + e_y sin beta)``, ``e = O_p - O_h``."""

    return clearance - (ecc_x * np.cos(beta) + ecc_y * np.sin(beta))


def flat_gap(s, clearance: float, approach: float, tilt: float):
    """Flat separation ``h(s) = (c_f - delta) + s gamma``, ``s`` from the flat centre (+ chamber).

    ``delta`` is the approach at the flat centre (:func:`flat_approach`). Before 2026-12-03 the
    solvers measured ``s`` from the wetted-pad centre and shifted the approach to
    ``delta - w gamma`` instead; the two are the same gap.
    """

    return (clearance - approach) + s * tilt


# ---------------------------------------------------------------------------------------------
# Velocities and slip
# ---------------------------------------------------------------------------------------------


def point_velocity(body: BodyState, point: Vec) -> Vec:
    """Velocity of the material point of ``body`` at ``point``: ``v + omega z x r``."""

    return (
        body.vx - body.omega * (point[1] - body.y),
        body.vy + body.omega * (point[0] - body.x),
    )


def slip(of: BodyState, relative_to: BodyState, point: Vec, tangent: Vec) -> float:
    """Slide of surface ``of`` relative to ``relative_to`` at ``point`` along ``tangent``."""

    va = point_velocity(of, point)
    vb = point_velocity(relative_to, point)
    return (va[0] - vb[0]) * tangent[0] + (va[1] - vb[1]) * tangent[1]


def relative_spin(of: BodyState, relative_to: BodyState) -> float:
    """Spin of ``of`` relative to ``relative_to``: ``omega_of - omega_relative_to``."""

    return of.omega - relative_to.omega


def mean_spin(a: BodyState, b: BodyState) -> float:
    """Mean spin ``(omega_a + omega_b) / 2`` (the curved-film entrainment about ``O_h``)."""

    return 0.5 * (a.omega + b.omega)


def relative_velocity(of: BodyState, relative_to: BodyState) -> Vec:
    """Reference-point velocity of ``of`` minus ``relative_to``'s (``ve_c = O_b' - O_c'``)."""

    return (of.vx - relative_to.vx, of.vy - relative_to.vy)


def curved_node_slip(
    of: BodyState, relative_to: BodyState, cos_b, sin_b, radius: float
):
    """Slip of the piece (``of``) relative to the rotor groove (``relative_to``) at curved nodes.

    Nodes at ``O_p + R_p (cos, sin) beta``, tangent ``t = (-sin, cos) beta``. The G-T
    expression: the piece term uses ``omega_k z x (R_p n) . t = omega_k R_p``.
    """

    rx_b = of.x + radius * cos_b - relative_to.x
    ry_b = of.y + radius * sin_b - relative_to.y
    v_piece_t = (of.vx * -sin_b + of.vy * cos_b) + of.omega * radius
    v_groove_x = relative_to.vx - relative_to.omega * ry_b
    v_groove_y = relative_to.vy + relative_to.omega * rx_b
    return v_piece_t - (v_groove_x * -sin_b + v_groove_y * cos_b), rx_b, ry_b


def flat_node_slip(
    of: BodyState, relative_to: BodyState, side: float, arc_center: float, flat_offset: float
) -> float:
    """Slip of the piece flat (``of``) relative to the vane (``relative_to``) along ``side * v``.

    Point on the flat ``O_p + d_f u + a v``; the tangential component of ``omega z x r`` is
    ``omega d_f`` whatever ``a`` is, so one value serves every node. With the vane fixed this
    is the G-T ``side (v_k . v) + side phi_k' d_f``.
    """

    (ux, uy), (vx_, vy_) = face_axes(arc_center)
    vane = point_velocity(relative_to, (of.x + flat_offset * ux, of.y + flat_offset * uy))
    rel_x, rel_y = of.vx - vane[0], of.vy - vane[1]
    spin = of.omega - relative_to.omega
    return side * (rel_x * vx_ + rel_y * vy_) + side * spin * flat_offset


def flat_slide_along_vane(of: BodyState, relative_to: BodyState) -> float:
    """Reference-point slide of the piece (``of``) along the vane (``relative_to``), vane axes.

    The 9-DOF flat film's ``slide_speed``: the velocity of ``O_p`` relative to the vane, along
    the vane's ``+y``. (It leaves out ``phi_k' d_f``, which :func:`flat_node_slip` keeps.)
    """

    vane = point_velocity(relative_to, of.position)
    return vector_to_frame(relative_to, (of.vx - vane[0], of.vy - vane[1]))[1]


def across_vane(of: BodyState, relative_to: BodyState) -> tuple[float, float]:
    """Position and velocity of ``O_p`` across the vane (vane ``x``), relative to the vane."""

    x_local = to_frame(relative_to, of.position)[0]
    vane = point_velocity(relative_to, of.position)
    vx_local = vector_to_frame(relative_to, (of.vx - vane[0], of.vy - vane[1]))[0]
    return x_local, vx_local


# ---------------------------------------------------------------------------------------------
# Transformations of a whole state (T4, T5)
# ---------------------------------------------------------------------------------------------


def _mirror_body(b: BodyState) -> BodyState:
    return BodyState(-b.x, b.y, -b.phi, -b.vx, b.vy, -b.omega, -b.ax, b.ay, -b.alpha)


def mirror(state: KinematicState) -> KinematicState:
    """Mirror about the vane: ``x -> -x``, IN <-> OUT, ``theta -> -theta``, spins reversed.

    Velocities and accelerations transform the same way (``vx -> -vx``, ``omega -> -omega``).
    Attitudes: the rotor's ``phi`` is the world direction of ``n`` (``O_b -> O_h``), so the
    mirrored direction ``(-cos, sin) phi`` is ``phi -> pi - phi``. A piece's ``phi_k`` is its
    deviation from a datum that is itself mirrored (face centre ``0`` on IN, ``pi`` on OUT), so
    ``phi_k -> -phi_k`` with the side swapped. Pin, vane and cylinder: ``phi -> -phi``.
    ``journal`` (``e_c`` and its rate): ``x`` components negated.
    """

    rotor = state.rotor
    mirrored_rotor = BodyState(
        -rotor.x, rotor.y, pi - rotor.phi, -rotor.vx, rotor.vy, -rotor.omega,
        -rotor.ax, rotor.ay, -rotor.alpha,
    )  # fmt: skip
    pieces = {-side: _mirror_body(p) for side, p in state.pieces.items()}
    journal = None
    if state.journal is not None:
        (ex, ey), (vx, vy) = state.journal
        journal = ((-ex, ey), (-vx, vy))
    return KinematicState(
        theta=-state.theta,
        rotor=mirrored_rotor,
        pieces=pieces,
        pin=_mirror_body(state.pin),
        vane=_mirror_body(state.vane),
        cylinder=_mirror_body(state.cylinder),
        journal=journal,
    )


def _rotate_vec(vec: Vec, c: float, s: float) -> Vec:
    return (c * vec[0] - s * vec[1], s * vec[0] + c * vec[1])


def _rotate_body(b: BodyState, alpha: float) -> BodyState:
    c, s = cos(alpha), sin(alpha)
    x, y = _rotate_vec((b.x, b.y), c, s)
    vx, vy = _rotate_vec((b.vx, b.vy), c, s)
    ax, ay = _rotate_vec((b.ax, b.ay), c, s)
    return BodyState(x, y, b.phi + alpha, vx, vy, b.omega, ax, ay, b.alpha)


def rotate(state: KinematicState, alpha: float) -> KinematicState:
    """Rotate every body rigidly by ``alpha`` about the world origin (T5b)."""

    journal = None
    if state.journal is not None:
        c, s = cos(alpha), sin(alpha)
        journal = (_rotate_vec(state.journal[0], c, s), _rotate_vec(state.journal[1], c, s))
    return KinematicState(
        theta=state.theta,
        rotor=_rotate_body(state.rotor, alpha),
        pieces={side: _rotate_body(p, alpha) for side, p in state.pieces.items()},
        pin=_rotate_body(state.pin, alpha),
        vane=_rotate_body(state.vane, alpha),
        cylinder=_rotate_body(state.cylinder, alpha),
        journal=journal,
    )


def translate_velocity(state: KinematicState, u: Vec) -> KinematicState:
    """Add the same velocity ``u`` to every body, vane and cylinder included (T5a)."""

    def add(b: BodyState) -> BodyState:
        return replace(b, vx=b.vx + u[0], vy=b.vy + u[1])

    return KinematicState(
        theta=state.theta,
        rotor=add(state.rotor),
        pieces={side: add(p) for side, p in state.pieces.items()},
        pin=add(state.pin),
        vane=add(state.vane),
        cylinder=add(state.cylinder),
        journal=state.journal,  # relative: unchanged
    )


# ---------------------------------------------------------------------------------------------
# Load ledger record (docs/DIRECTION_AUDIT_SPEC.md §4)
# ---------------------------------------------------------------------------------------------

LOAD_SOURCES = frozenset(
    {
        "gas", "film_pressure", "couette", "poiseuille", "asperity", "friction", "seal",
        "journal", "damping", "inertia",
    }
)  # fmt: skip


@dataclass(frozen=True)
class LoadTerm:
    """One load as the model applied it: who receives it, from what, and where.

    ``force`` is world-frame, on ``on``; ``moment`` is about ``on``'s reference point
    (:class:`BodyState`). ``partner`` is the body that takes the reaction (``None`` for gas).
    ``segment`` names the surface stretch the load acts on, ``("piece+1:curved", beta0, beta1)``
    and the like, so the surface partition can be checked (T3b).
    """

    name: str
    source: str
    on: str
    partner: str | None
    force: Vec
    moment: float
    segment: tuple[str, float, float] | None = None


def body_totals(terms) -> dict[str, tuple[float, float, float]]:
    """Sum of a ledger per receiving body: ``{on: (Fx, Fy, M)}``."""

    out: dict[str, list[float]] = {}
    for t in terms:
        acc = out.setdefault(t.on, [0.0, 0.0, 0.0])
        acc[0] += t.force[0]
        acc[1] += t.force[1]
        acc[2] += t.moment
    return {k: (v[0], v[1], v[2]) for k, v in out.items()}


def transfer_moment(moment: float, force: Vec, from_point: Vec, to_point: Vec) -> float:
    """Moment about ``to_point`` from the moment about ``from_point``: ``M + (A - B) x F``."""

    rx, ry = from_point[0] - to_point[0], from_point[1] - to_point[1]
    return moment + rx * force[1] - ry * force[0]


def reaction(
    term: LoadTerm, partner_point: Vec, on_point: Vec, *, name: str | None = None
) -> LoadTerm:
    """Equal and opposite load on ``term.partner``, moment moved to its reference point."""

    assert term.partner is not None
    fx, fy = -term.force[0], -term.force[1]
    moment = -transfer_moment(term.moment, term.force, on_point, partner_point)
    return LoadTerm(
        name or term.name, term.source, term.partner, term.on, (fx, fy), moment, term.segment
    )
