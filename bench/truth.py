"""[A] Ground truth: body poses per frame, from the production orbit or from a prescribed motion.

A *pose* places a body's own coordinates (mm) in the world (mm, origin at the crankshaft, y up
the vane): ``world = R(angle) @ q + (tx, ty)``. Five bodies, with the symbols of the deck:

``H`` housing (cylinder top face, fixed)      ``F`` vane (fixed, integral with the cylinder)
``C`` rotor (end face, groove included)        ``BS`` / ``BD`` suction / discharge bush piece

The rotor's own coordinates are those of the prescribed rotor at the bore centre with the
prescribed attitude removed, so the code's 9 DOF map one to one onto poses:

* rotor  : centre = pin(theta) + e_c,  angle = phi_ref(theta) + delta_phi_r
* pieces : centre = O_p,               angle = phi_k
"""

from __future__ import annotations

from dataclasses import dataclass, field
from functools import lru_cache
from math import cos, sin
from pathlib import Path

import numpy as np

from mochi.common.geometry import (
    RotaryGeometry,
    SwingBush,
    bush_piece_outline_mm,
    prescribed_state,
    rotor_contour,
    vane_outline_mm,
)

ROOT = Path(__file__).resolve().parents[1]
SPEED_SWEEP = ROOT / "results" / "cache" / "speed_sweep"
#: Model orbits of the R22 rig (POE VG32, 2026-10-21), one per test speed, written by
#: scripts/predict_speed_sweep.py. The field kit bundles all of them; a run picks one with
#: ``select_orbit`` (field kit setting ``model_rpm``) and can compare against every one.
MODEL_RPMS = (2700, 3600, 4800)
DEFAULT_RPM = 3600


def orbit_path(rpm: int) -> Path:
    return SPEED_SWEEP / f"orbit_{int(rpm)}rpm.npz"


#: The orbit every function below reads unless told otherwise; ``select_orbit`` moves it.
ORBIT = orbit_path(DEFAULT_RPM)
_selected = [ORBIT]


def available_rpms() -> list[int]:
    """Speeds with a model orbit on disk, ascending."""

    return sorted(
        int(p.stem[len("orbit_") : -len("rpm")]) for p in SPEED_SWEEP.glob("orbit_*rpm.npz")
    )


def select_orbit(rpm: int) -> Path:
    """Make the ``rpm`` model orbit the default for every function in this module."""

    path = orbit_path(rpm)
    if not path.exists():
        raise FileNotFoundError(f"no model orbit for {rpm} rpm; available: {available_rpms()}")
    _selected[0] = path
    return path


def selected_rpm() -> int:
    return int(_selected[0].stem[len("orbit_") : -len("rpm")])


def groove_centre_mm(theta: float, dof: np.ndarray) -> np.ndarray:
    """Groove centre O_h (mm, world) from the prescribed rotor and the rotor's 3 DOF."""

    st = prescribed_state(GEOMETRY, theta)
    pin = np.array(st.rotor_center_m) * MM
    ang = st.rotor_orientation_rad + dof[2]
    ell = GEOMETRY.cutout_offset_m * MM
    return pin + dof[:2] + ell * np.array([np.cos(ang), np.sin(ang)])


# Interpolating between the orbit's 2 deg samples. The pieces' world positions ride the 4.5 mm
# crank circle with the groove, and a straight line between two samples cuts that arc short by
# e (dtheta)^2 / 8 ~ 0.7 um -- the size of the films being compared. So the pieces are
# interpolated RELATIVE to the groove centre O_h (a micrometre-scale, smooth quantity) and O_h is
# re-added exactly at the target angle. The rotor DOF are already deviations and stay as they are.
_PIECE_XY = ((3, 4), (6, 7))


def _to_groove_relative(theta: np.ndarray, cols: np.ndarray) -> np.ndarray:
    rel = cols.copy()
    for k, (t, q) in enumerate(zip(theta, cols, strict=True)):
        og = groove_centre_mm(float(t), q)
        for ix, iy in _PIECE_XY:
            rel[k, ix] -= og[0]
            rel[k, iy] -= og[1]
    return rel


def _from_groove_relative(theta: float, rel: np.ndarray) -> np.ndarray:
    dof = np.array(rel, dtype=float)
    og = groove_centre_mm(theta, dof)
    for ix, iy in _PIECE_XY:
        dof[ix] += og[0]
        dof[iy] += og[1]
    return dof


@lru_cache(maxsize=8)
def _orbit_columns(path: Path) -> tuple[np.ndarray, np.ndarray, dict]:
    """(theta sorted, 9-DOF columns with the pieces groove-relative (mm/rad), raw arrays)."""

    z = np.load(path)
    theta = np.mod(z["crank_angle_rad"], 2 * np.pi)
    order = np.argsort(theta)
    cols = np.c_[
        z["eccentricity_x_m"] * MM,
        z["eccentricity_y_m"] * MM,
        z["rotor_attitude_deviation_rad"],
        z["in_piece_x_m"] * MM,
        z["in_piece_y_m"] * MM,
        z["in_piece_attitude_rad"],
        z["out_piece_x_m"] * MM,
        z["out_piece_y_m"] * MM,
        z["out_piece_attitude_rad"],
    ][order]
    raw = {
        k: np.asarray(z[k])[order]
        for k in z.files
        if np.ndim(z[k]) == 1 and len(z[k]) == len(order)
    }
    return theta[order], _to_groove_relative(theta[order], cols), raw


def _path(rpm: int | None) -> Path:
    return _selected[0] if rpm is None else orbit_path(rpm)


MM = 1e3
BODIES = ("H", "F", "C", "BS", "BD")
GEOMETRY = RotaryGeometry.default()
PIECE = SwingBush()


@dataclass
class Pose:
    angle: float  # rad
    tx: float  # mm
    ty: float  # mm

    def to_world(self, q: np.ndarray) -> np.ndarray:
        c, s = cos(self.angle), sin(self.angle)
        return q @ np.array([[c, s], [-s, c]]) + (self.tx, self.ty)

    def to_body(self, x: np.ndarray) -> np.ndarray:
        c, s = cos(self.angle), sin(self.angle)
        return (x - (self.tx, self.ty)) @ np.array([[c, -s], [s, c]])

    def compose(self, other: Pose) -> Pose:
        """self after other: world = self(other(q))."""

        p = self.to_world(np.array([[other.tx, other.ty]]))[0]
        return Pose(self.angle + other.angle, float(p[0]), float(p[1]))


@dataclass
class Frame:
    theta: float  # crank angle, rad
    poses: dict[str, Pose]
    # the 9 DOF in the code's state-vector order and units (mm, rad)
    dof: np.ndarray = field(default_factory=lambda: np.zeros(9))


def rotor_outline_body() -> np.ndarray:
    """Rotor material outline in the rotor's own coordinates (mm), theta-independent."""

    st = prescribed_state(GEOMETRY, 0.0)
    pin = np.array(st.rotor_center_m) * MM
    world = np.array(rotor_contour(GEOMETRY, 0.0).material) * MM
    return Pose(st.rotor_orientation_rad, *pin).to_body(world)


def piece_outline_body(side: float) -> np.ndarray:
    xs, ys = bush_piece_outline_mm(0.0, 0.0, side)
    return np.c_[xs, ys]


def vane_outline_world() -> np.ndarray:
    tip = prescribed_state(GEOMETRY, 0.0).vane_tip_m[1]
    xs, ys = vane_outline_mm(GEOMETRY, tip)
    return np.c_[xs, ys]


OUTLINES = {
    "C": rotor_outline_body(),
    "BS": piece_outline_body(1.0),
    "BD": piece_outline_body(-1.0),
    "F": vane_outline_world(),
}
R_CYL = GEOMETRY.cylinder_radius_m * MM


def frame_from_dof(theta: float, dof: np.ndarray) -> Frame:
    """dof = [e_cx, e_cy, dphi_r, x_s, y_s, phi_s, x_d, y_d, phi_d] (mm, rad)."""

    st = prescribed_state(GEOMETRY, theta)
    pin = np.array(st.rotor_center_m) * MM
    poses = {
        "H": Pose(0.0, 0.0, 0.0),
        "F": Pose(0.0, 0.0, 0.0),
        "C": Pose(st.rotor_orientation_rad + dof[2], pin[0] + dof[0], pin[1] + dof[1]),
        "BS": Pose(dof[5], dof[3], dof[4]),
        "BD": Pose(dof[8], dof[6], dof[7]),
    }
    return Frame(theta, poses, np.asarray(dof, dtype=float))


def dof_from_poses(theta: float, poses: dict[str, Pose]) -> np.ndarray:
    st = prescribed_state(GEOMETRY, theta)
    pin = np.array(st.rotor_center_m) * MM
    c, s, d = poses["C"], poses["BS"], poses["BD"]
    return np.array(
        [
            c.tx - pin[0],
            c.ty - pin[1],
            c.angle - st.rotor_orientation_rad,
            s.tx,
            s.ty,
            s.angle,
            d.tx,
            d.ty,
            d.angle,
        ]
    )


def orbit_frames_at(theta_rad: np.ndarray) -> list[Frame]:
    """The production orbit at given crank angles (rad), e.g. unevenly spaced (speed ripple)."""

    return [frame_from_dof(float(np.mod(t, 2 * np.pi)), model_dof(float(t))) for t in theta_rad]


def orbit_frames(step_deg: float = 2.0, rpm: int | None = None) -> list[Frame]:
    """The selected model orbit interpolated to ``step_deg`` (or the ``rpm`` one)."""

    theta, cols, _ = _orbit_columns(_path(rpm))
    want = np.radians(np.arange(0.0, 360.0, step_deg))
    ext_t = np.r_[theta - 2 * np.pi, theta, theta + 2 * np.pi]
    ext_c = np.r_[cols, cols, cols]
    rel = np.column_stack([np.interp(want, ext_t, ext_c[:, k]) for k in range(9)])
    return [frame_from_dof(t, _from_groove_relative(t, q)) for t, q in zip(want, rel, strict=True)]


def model_dof(theta: float, rpm: int | None = None) -> np.ndarray:
    """The selected model's 9 DOF at a crank angle (mm, rad), periodic interpolation."""

    th, cols, _ = _orbit_columns(_path(rpm))
    ext_t = np.r_[th - 2 * np.pi, th, th + 2 * np.pi]
    ext_c = np.r_[cols, cols, cols]
    t = float(np.mod(theta, 2 * np.pi))
    return _from_groove_relative(t, np.array([np.interp(t, ext_t, ext_c[:, k]) for k in range(9)]))


def orbit_separations(rpm: int | None = None) -> dict[str, np.ndarray]:
    """The code's own minimum separations (um) at its 180 samples, for cross-checking gap.py."""

    theta, _, raw = _orbit_columns(_path(rpm))
    out = {"theta": theta}
    for k in ("in_curved", "out_curved", "in_flat", "out_flat"):
        out[k] = raw[f"{k}_separation_m"] * 1e6
    return out


def prescribed_frames(
    kind: str, n: int, amplitude: float, theta: float = np.radians(90.0)
) -> list[Frame]:
    """Unit-test motions about the orbit state at ``theta`` (mm or rad as the kind says).

    ``shift_x``  B_S translated in x by k * amplitude (sub-pixel ramps, bias curves)
    ``rotate``   B_S rotated about O_s by k * amplitude rad
    ``contact``  B_S oscillating in x between two contacts: x = x0 + amplitude * (1 - cos)/2,
                 i.e. C_true = amplitude
    ``static``   nothing moves (noise floor)
    """

    base = orbit_frames(2.0)
    j = int(round(np.degrees(theta) / 2.0)) % len(base)
    dof0 = base[j].dof.copy()
    th = base[j].theta
    frames = []
    for k in range(n):
        dof = dof0.copy()
        if kind == "shift_x":
            dof[3] += k * amplitude
        elif kind == "rotate":
            dof[5] += k * amplitude
        elif kind == "contact":
            dof[3] += amplitude * 0.5 * (1.0 - np.cos(2 * np.pi * k / n))
        elif kind != "static":
            raise ValueError(kind)
        frames.append(frame_from_dof(th, dof))
    return frames


def phi_ref(theta: float) -> float:
    return prescribed_state(GEOMETRY, theta).rotor_orientation_rad


def groove_centre(pose_c: Pose) -> np.ndarray:
    """O_h = O_b + l_g (cos, sin)(rotor angle) -- the rotor pose's own frame point."""

    ell = GEOMETRY.cutout_offset_m * MM
    return np.array([pose_c.tx + ell * cos(pose_c.angle), pose_c.ty + ell * sin(pose_c.angle)])


def check_rotor_frame() -> float:
    """Max deviation (mm) of the rotor outline rebuilt at 90 deg from the prescribed contour."""

    th = np.radians(90.0)
    st = prescribed_state(GEOMETRY, th)
    pin = np.array(st.rotor_center_m) * MM
    rebuilt = Pose(st.rotor_orientation_rad, *pin).to_world(OUTLINES["C"])
    world = np.array(rotor_contour(GEOMETRY, th).material) * MM
    return float(np.max(np.abs(rebuilt - world)))
