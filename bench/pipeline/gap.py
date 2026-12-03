"""Clearances from relative poses -- the code's own gap definitions, applied to measured DOF.

curved  h_c = c_c - (e_x cos b + e_y sin b), minimum over the sealing land within the piece
        face, e_h = O_p - O_h, O_h on the measured rotor (bore + l_g along its attitude)
flat    h_f(s) = (c_f - delta_k) + s phi_k over the wetted pad, delta_k = shift - side x_k
C_meas  max - min over the cycle of the pair's relative displacement along its normal
"""

from __future__ import annotations

import numpy as np

from bench.truth import GEOMETRY, MM, PIECE, groove_centre_mm
from mochi.common.films import film_thicknesses_m, flat_contact_length_m
from mochi.common.geometry import prescribed_state
from mochi.common.rigid_body import rotor_land_interval

FLAT_C = film_thicknesses_m(GEOMETRY, PIECE)[0] * MM  # c_f at the reference offset, 13 um
CURVED_C = (GEOMETRY.cutout_radius_m - PIECE.piece_outer_radius_m) * MM  # c_c = R_g - R_p
SHIFT = PIECE.piece_shift_m * MM
HALF_ARC = PIECE.half_arc_rad()


def groove(theta: float, dof: np.ndarray) -> np.ndarray:
    return groove_centre_mm(theta, dof)


def gaps(theta: float, dof: np.ndarray) -> dict[str, float]:
    """Minimum clearances (um) of the four films and the relative displacements (um)."""

    st = prescribed_state(GEOMETRY, theta)
    og = groove(theta, dof)
    out = {}
    for name, side, xi, phi_i, centre in (("in", 1.0, 3, 5, 0.0), ("out", -1.0, 6, 8, np.pi)):
        op = dof[xi : xi + 2]
        e = op - og
        lo, hi = rotor_land_interval(st.rotor_orientation_rad + dof[2], side)
        face_c = centre + dof[phi_i]
        b = np.linspace(max(lo, face_c - HALF_ARC), min(hi, face_c + HALF_ARC), 241)
        out[f"{name}_curved_um"] = 1e3 * float(
            np.min(CURVED_C - (e[0] * np.cos(b) + e[1] * np.sin(b)))
        )
        delta = SHIFT - side * dof[xi]
        half_l = 0.5 * flat_contact_length_m(GEOMETRY, theta, PIECE) * MM
        out[f"{name}_flat_um"] = 1e3 * float(FLAT_C - delta - abs(dof[phi_i]) * half_l)
        out[f"{name}_ex_um"] = 1e3 * float(e[0])
        out[f"{name}_ey_um"] = 1e3 * float(e[1])
        out[f"{name}_x_um"] = 1e3 * float(side * dof[xi])
    return out


def c_meas(series: np.ndarray) -> float:
    return float(np.max(series) - np.min(series))


def profiles(
    theta: float, dof: np.ndarray, n: int = 121
) -> dict[str, tuple[np.ndarray, np.ndarray]]:
    """Film thickness along each of the four films (um), on the bush-surface coordinates of the
    deck's p.23 curves: curved -- beta_bush (deg, + toward the chamber on both pieces,
    beta_world = beta_0 + phi_k + side beta_bush); flat -- s (mm, pad centre 0, + chamber)."""

    st = prescribed_state(GEOMETRY, theta)
    og = groove(theta, dof)
    out = {}
    for name, side, xi, phi_i, centre in (("in", 1.0, 3, 5, 0.0), ("out", -1.0, 6, 8, np.pi)):
        e = dof[xi : xi + 2] - og
        lo, hi = rotor_land_interval(st.rotor_orientation_rad + dof[2], side)
        face_c = centre + dof[phi_i]
        b = np.linspace(max(lo, face_c - HALF_ARC), min(hi, face_c + HALF_ARC), n)
        h = 1e3 * (CURVED_C - (e[0] * np.cos(b) + e[1] * np.sin(b)))
        bb = np.degrees(side * (b - face_c))
        o = np.argsort(bb)
        out[f"{name}_curved"] = (bb[o], h[o])
        half_l = 0.5 * flat_contact_length_m(GEOMETRY, theta, PIECE) * MM
        s = np.linspace(-half_l, half_l, n)
        delta = SHIFT - side * dof[xi]
        out[f"{name}_flat"] = (s, 1e3 * (FLAT_C - delta - side * dof[phi_i] * s))
    return out
