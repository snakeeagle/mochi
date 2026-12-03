"""Roller (rotor) and fixed vane as 3-D STL solids, built from the model's own geometry.

    PYTHONPATH=src python scripts/export_rotor_vane_stl.py [--lib <folder>]

``--lib``: a folder holding shapely, trimesh and manifold3d if the venv lacks them.

Plan shapes come straight from the code (``mochi.common.geometry``):

* rotor: ``rotor_contour(...).material`` -- OD, inlet OD flat, both chamber-side lips, groove arc;
  central crank-pin bore of the journal radius ``r_j`` (``mochi.common.journal.JOURNAL_RADIUS_M``),
  as the rotor mass model uses;
* vane: ``vane_outline_mm`` -- 7.998 mm tongue, R2.1 root blends into the bore, R1.5 tip
  rounds, tip 25 mm below the bore.

Axial structure from PHYSICS.md section 3.3 (the code carries the vane steps in
``AxialBands``; the rotor crank-side channel is in the dimension table only):

* rotor 21 mm thick, with a crank-side channel 8 sqrt(2) = 11.31 mm wide, centred on the
  rotor-centre -> groove-centre line, from the rotor centre to the groove, 3.15 mm deep on
  each face (14.7 mm left);
* vane full 21 mm thick from the bore to 15.4 mm deep, then two 2.4 mm ledges (top and
  bottom) down to the tip, 16.2 mm open between them.

World frame of the model (mm): origin at the crankshaft, +y up the vane, z = 0 the lower end
plate. The vane is fixed; the rotor is written at several crank angles (prescribed motion, no
dynamic deviation) so the files load into one scene. Also checks vane-rotor interference
(intersection volume) over the cycle. Outputs ``results/geometry_stl/``.
"""

from __future__ import annotations

import argparse
import json
import sys
from math import sqrt
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from mochi.common.geometry import (  # noqa: E402
    AxialBands,
    RotaryGeometry,
    prescribed_state,
    rotor_contour,
    vane_outline_mm,
)
from mochi.common.journal import JOURNAL_RADIUS_M  # noqa: E402

OUT = ROOT / "results" / "geometry_stl"
MM = 1e3
HEIGHT = 21.0  # rotor / cylinder height (mm)
CHANNEL_HALF_WIDTH = 4.0 * sqrt(2.0)  # 8 sqrt(2) / 2 (mm)
CHANNEL_DEPTH = 3.15  # per face (mm)
ANGLES_DEG = (0, 90, 180, 270)


def _clean(poly):
    """Drop the zero-length segments where the code's polylines share end points (they leave
    degenerate side faces and an extrusion that is not a closed volume); 0.1 um tolerance."""

    from shapely.geometry import Polygon

    return Polygon(poly.exterior.simplify(1e-4), [r.simplify(1e-4) for r in poly.interiors])


def rotor_mesh(geometry: RotaryGeometry, theta_deg: float):
    import trimesh
    from shapely.geometry import Point, Polygon

    theta = np.radians(theta_deg)
    st = prescribed_state(geometry, theta)
    centre = np.array(st.rotor_center_m) * MM
    groove = np.array(st.cutout_center_m) * MM
    outline = Polygon(np.array(rotor_contour(geometry, theta).material) * MM).buffer(0)
    plan = _clean(outline.difference(Point(centre).buffer(JOURNAL_RADIUS_M * MM, quad_segs=64)))
    body = trimesh.creation.extrude_polygon(plan, HEIGHT)
    axial = (groove - centre) / np.linalg.norm(groove - centre)
    trans = np.array([axial[1], -axial[0]])
    reach = geometry.cutout_offset_m * MM  # rotor centre -> groove centre
    rect = Polygon(
        [
            centre + s * CHANNEL_HALF_WIDTH * trans + a * axial
            for s, a in ((-1, 0), (1, 0), (1, reach), (-1, reach))
        ]
    )
    cuts = []
    for z0, z1 in ((-1.0, CHANNEL_DEPTH), (HEIGHT - CHANNEL_DEPTH, HEIGHT + 1.0)):
        c = trimesh.creation.extrude_polygon(rect, z1 - z0)
        c.apply_translation((0, 0, z0))
        cuts.append(c)
    return trimesh.boolean.difference([body, *cuts], engine="manifold")


def vane_mesh(geometry: RotaryGeometry, bands: AxialBands):
    import trimesh
    from shapely.geometry import Polygon, box

    tip_y = prescribed_state(geometry, 0.0).vane_tip_m[1]
    xs, ys = vane_outline_mm(geometry, tip_y)
    plan = _clean(Polygon(np.c_[xs, ys]).buffer(0))
    body = trimesh.creation.extrude_polygon(plan, HEIGHT)
    step_y = geometry.cylinder_radius_m * MM - bands.full_vane_depth_m * MM
    gap = box(-10.0, tip_y * MM - 1.0, 10.0, step_y)  # below the full-thickness segment
    lo = bands.ledge_thickness_m * MM
    cut = trimesh.creation.extrude_polygon(gap, HEIGHT - 2 * lo)
    cut.apply_translation((0, 0, lo))
    return trimesh.boolean.difference([body, cut], engine="manifold"), tip_y * MM, step_y


def preview(meshes: dict, path: Path, view: tuple[float, float]) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection

    plt.rcParams["font.family"] = ["Times New Roman", "Malgun Gothic"]
    fig = plt.figure(figsize=(6.0, 5.0), dpi=150)
    ax = fig.add_subplot(projection="3d")
    lo, hi = np.full(3, np.inf), np.full(3, -np.inf)
    for mesh, colour in meshes.values():
        ax.add_collection3d(
            Poly3DCollection(
                mesh.triangles, facecolors=colour, edgecolor="none", alpha=0.9, shade=True
            )
        )
        lo, hi = np.minimum(lo, mesh.bounds[0]), np.maximum(hi, mesh.bounds[1])
    mid, half = 0.5 * (lo + hi), 0.5 * float((hi - lo).max())
    for setter, m in zip((ax.set_xlim, ax.set_ylim, ax.set_zlim), mid, strict=True):
        setter(m - half, m + half)
    ax.set_box_aspect((1, 1, 1))
    ax.view_init(*view)
    ax.set_xlabel("x (mm)")
    ax.set_ylabel("y (mm)")
    ax.set_zlabel("z (mm)")
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def main(argv: list[str]) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--lib", help="folder holding shapely / trimesh / manifold3d")
    args = ap.parse_args(argv)
    if args.lib:
        sys.path.append(args.lib)  # after the venv, so its numpy wins
    import trimesh

    geometry = RotaryGeometry.default()
    bands = AxialBands()
    OUT.mkdir(parents=True, exist_ok=True)
    vane, tip_y, step_y = vane_mesh(geometry, bands)
    vane.export(OUT / "vane.stl")
    report = {
        "units": "mm; world frame: origin at the crankshaft, +y up the vane, z = 0 lower end",
        "vane": {
            "volume_mm3": vane.volume,
            "watertight": bool(vane.is_watertight),
            "width_mm": geometry.vane_width_m * MM,
            "tip_y_mm": tip_y,
            "full_thickness_to_y_mm": step_y,
            "ledge_mm": bands.ledge_thickness_m * MM,
        },
        "rotor": {},
    }
    rotors = {}
    for deg in ANGLES_DEG:
        r = rotor_mesh(geometry, deg)
        r.export(OUT / f"rotor_theta{deg:03d}.stl")
        rotors[deg] = r
        report["rotor"][f"theta_{deg:03d}"] = {
            "volume_mm3": r.volume,
            "watertight": bool(r.is_watertight),
        }
    # interference over the cycle: the rotor at every 5 deg against the fixed vane
    inter = []
    for deg in range(0, 360, 5):
        r = rotors.get(deg) or rotor_mesh(geometry, deg)
        common = trimesh.boolean.intersection([r, vane], engine="manifold")
        inter.append((deg, float(common.volume) if len(common.faces) else 0.0))
    report["vane_rotor_overlap_mm3"] = {f"{d:03d}": v for d, v in inter}
    report["max_overlap_mm3"] = max(v for _, v in inter)
    (OUT / "geometry_report.json").write_text(json.dumps(report, indent=1), encoding="utf-8")
    trimesh.util.concatenate([vane, rotors[0]]).export(OUT / "assembly_theta000.stl")
    for name, view in (("preview_theta000_iso", (25, -60)), ("preview_theta000_top", (90, -90))):
        preview(
            {"rotor": (rotors[0], "#d9c9a3"), "vane": (vane, "#7f8fa6")}, OUT / f"{name}.png", view
        )
    preview({"vane": (vane, "#7f8fa6")}, OUT / "preview_vane_iso.png", (20, -35))
    print(json.dumps({k: v for k, v in report.items() if k != "vane_rotor_overlap_mm3"}, indent=1))
    worst = sorted(inter, key=lambda t: -t[1])[:5]
    print("largest vane-rotor overlap (deg, mm3):", worst)
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
