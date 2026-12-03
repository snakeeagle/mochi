"""Measured part shapes in place of the CAD ones -- field kit setting ``shape_file``.

The CAD outlines put the curved clearance below zero on the rig footage: the bush arcs are 50 -
80 um smaller than the drawing and the groove's two side arcs differ from it (radius and centre),
and the bush flats are bowed ~0.1 mm while the CAD flat is straight (2700 rpm product-pressure
record, 44 manual frames; scripts/make_image_shapes.py). A shape file holds the TRUE contours
(visible boundary + 0.1 mm), in each body's frame:

* bush ``BS`` / ``BD``: origin at the arc centre, flat vertical; ``R`` the arc radius,
  ``arc_phi_deg`` its angular extent (0 = into the body), ``flat_y`` / ``flat_x`` the flat
  (x = distance from the arc centre, mirrored for the discharge bush);
* ``groove`` ``BS`` / ``BD``: the suction / discharge side arc, radius ``R`` and centre offset
  (``dx``, ``dy``) from the groove centre the fit reports.

The clearances follow bench/pipeline/gap.py (same land interval, pad length, keys), with the
measured radii and flats: curved h(b) = (R_g,side - R_p) - e . n(b), e = O_p - (O_h + offset);
flat h(s) = distance from the vane flank (half width 3.999 mm) to the bush's (bowed) flat.
"""

from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from bench.pipeline.gap import HALF_ARC
from bench.truth import GEOMETRY, MM, PIECE, groove_centre_mm
from mochi.common.films import flat_contact_length_m
from mochi.common.geometry import prescribed_state
from mochi.common.rigid_body import rotor_land_interval

VANE_HALF_MM = 0.5 * GEOMETRY.vane_width_m * MM
SIDE = {"BS": 1.0, "BD": -1.0}


@dataclass
class Shapes:
    source: str
    groove: dict  # key -> {"R", "dx", "dy"} (mm)
    bush: dict  # key -> {"R", "flat_y", "flat_x" (arrays), "phi" (lo, hi rad)}


def load(path: Path) -> Shapes:
    d = json.loads(Path(path).read_text(encoding="utf-8"))
    bush = {
        k: {
            "R": float(d[k]["R"]),
            "flat_y": np.asarray(d[k]["flat_y"], float),
            "flat_x": np.asarray(d[k]["flat_x"], float),
            "phi": tuple(np.radians(d[k]["arc_phi_deg"])),
        }
        for k in SIDE
    }
    return Shapes(str(d.get("source", Path(path).name)), d["groove"], bush)


def bush_outline(sh: Shapes, key: str) -> np.ndarray:
    """Closed polygon (body frame, mm) of the bush's true contour: the arc, then the flat."""

    b, sgn = sh.bush[key], SIDE[key]
    p = np.linspace(*b["phi"], 181)
    arc = np.c_[sgn * b["R"] * np.cos(p), b["R"] * np.sin(p)]
    o = np.argsort(-b["flat_y"])  # back down the flat, top to bottom
    flat = np.c_[sgn * b["flat_x"][o], b["flat_y"][o]]
    if arc[-1, 1] < arc[0, 1]:  # arc running top to bottom: flat bottom to top
        flat = flat[::-1]
    return np.vstack([arc, flat])


def groove_points(sh: Shapes, inset: float, step: float) -> tuple[np.ndarray, np.ndarray]:
    """Points (relative to the groove centre, mm) on the two side arcs moved ``inset`` into the
    rotor material, and their normals into the material (+radial)."""

    pts, nrm = [], []
    for key, (lo, hi) in (("BS", (-0.5 * np.pi, 0.5 * np.pi)), ("BD", (0.5 * np.pi, 1.5 * np.pi))):
        g = sh.groove[key]
        r = g["R"] + inset
        a = np.arange(lo, hi, step / r)
        u = np.c_[np.cos(a), np.sin(a)]
        pts.append(np.array([g["dx"], g["dy"]]) + r * u)
        nrm.append(u)
    return np.vstack(pts), np.vstack(nrm)


def _flat_x(sh: Shapes, key: str, y: np.ndarray) -> np.ndarray:
    b = sh.bush[key]
    o = np.argsort(b["flat_y"])
    return np.interp(y, b["flat_y"][o], b["flat_x"][o])


def _films(theta: float, dof: np.ndarray, sh: Shapes, n: int):
    st = prescribed_state(GEOMETRY, theta)
    og = groove_centre_mm(theta, dof)
    half_l = 0.5 * flat_contact_length_m(GEOMETRY, theta, PIECE) * MM
    for name, key, xi, phi_i, centre in (("in", "BS", 3, 5, 0.0), ("out", "BD", 6, 8, np.pi)):
        side = SIDE[key]
        g, b = sh.groove[key], sh.bush[key]
        op = dof[xi : xi + 2]
        e = op - (og + np.array([g["dx"], g["dy"]]))
        lo, hi = rotor_land_interval(st.rotor_orientation_rad + dof[2], side)
        face_c = centre + dof[phi_i]
        bb = np.linspace(max(lo, face_c - HALF_ARC), min(hi, face_c + HALF_ARC), n)
        hc = 1e3 * ((g["R"] - b["R"]) - (e[0] * np.cos(bb) + e[1] * np.sin(bb)))
        ylo, yhi = max(-half_l, b["flat_y"].min()), min(half_l, b["flat_y"].max())
        s = np.linspace(ylo, yhi, n)
        q = np.c_[side * _flat_x(sh, key, s), s]  # body frame
        c, si = np.cos(dof[phi_i]), np.sin(dof[phi_i])
        xw = c * q[:, 0] - si * q[:, 1] + op[0]
        hf = 1e3 * (side * xw - VANE_HALF_MM)
        yield name, side, face_c, bb, hc, s, hf, e, op


def gaps(theta: float, dof: np.ndarray, sh: Shapes) -> dict[str, float]:
    """Minimum clearances (um) of the four films with the measured shapes (gap.gaps keys)."""

    out = {}
    for name, side, _, _, hc, _, hf, e, op in _films(theta, dof, sh, 241):
        out[f"{name}_curved_um"] = float(hc.min())
        out[f"{name}_flat_um"] = float(hf.min())
        out[f"{name}_ex_um"] = 1e3 * float(e[0])
        out[f"{name}_ey_um"] = 1e3 * float(e[1])
        out[f"{name}_x_um"] = 1e3 * float(side * op[0])
    return out


def profiles(
    theta: float, dof: np.ndarray, sh: Shapes, n: int = 121
) -> dict[str, tuple[np.ndarray, np.ndarray]]:
    """Film thickness along each film (um) with the measured shapes (gap.profiles coordinates:
    curved beta_bush deg, + toward the chamber; flat s mm along the pad)."""

    out = {}
    for name, side, face_c, bb, hc, s, hf, _, _ in _films(theta, dof, sh, n):
        x = np.degrees(side * (bb - face_c))
        o = np.argsort(x)
        out[f"{name}_curved"] = (x[o], hc[o])
        out[f"{name}_flat"] = (s, hf)
    return out
