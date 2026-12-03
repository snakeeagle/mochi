"""Marker layouts for the vendor: DXF drawings, coordinate tables and a quotation request (.docx).

Every marker is stated as a distance **from a surface** of the part plus one distance along that
surface. Nominal coordinates follow from the CAD contours and are checked against the clearance to
every edge and against the observation window, including the position tolerance: over a whole
revolution, except the lower bush marks, which are seen only around top dead centre. The drawings
are nominal: after the machined shape arrives, only the coordinates change.

Two ways of using the marks, one folder each (see METHODS):
  method1_profile   B and C are read from the measured surface profiles at each crank angle
  method2_allow3um  a marker pair is used as measured, A - (B + C), when it faces within 3 um

    PYTHONPATH=src python scripts/make_marker_order.py --lib <folder: ezdxf, python-docx, shapely>

Writes results/marker_layout_v2/<method>/:
  marker_layout_{bush,roller,vane,cylinder}.dxf  1:1 in mm, layers OUTLINE, ALLOWED, MARKER, ...
  preview_{bush,roller,vane,cylinder}.png        the same DXF rendered (illustration only)
  overview_{roller,cylinder}.png         small whole-part pictures for the request
  explain_{curved,flat}.png              what A, B and C are (schematic, gap exaggerated)
  marker_coords.csv / marker_coords.dat  the numbers
  measurement_reply_form.csv             the vendor fills in the measured B and C
  check_report.json                      clearances, visibility, coverage of every marker
  marker_quote_request_{laser,etching}.docx  the quotation request, one per kind of vendor

    PYTHONPATH=src python scripts/make_marker_order.py --lib <folder> --blueprint

puts the method 2 marks on the user's own part drawings (``method 2 _ original blueprint/source``)
instead: marker_blueprint_{bush,roller,cylinder}.dxf with every dimension in micrometres, previews
and blueprint_check.json (distance from each mark to the nearest drawn edge), plus in
results/marker_layout_v2/ the vendor's measurement record (marker_measurement_record.xlsx) and the
laser quotation request for these drawings (marker_quote_request_laser_blueprint.docx).
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from dataclasses import dataclass
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from mochi.common.geometry import (  # noqa: E402
    RotaryGeometry,
    SwingBush,
    bush_piece_outline_mm,
    prescribed_state,
    rotor_contour,
    vane_outline_mm,
)
from mochi.common.journal import JOURNAL_RADIUS_M  # noqa: E402
from mochi.film9.io import point_zone, write_dat  # noqa: E402

OUT_BASE = ROOT / "results" / "marker_layout_v2"
OUT = OUT_BASE  # the folder of the method being written (set by apply_layout)

MARK_DIA_MM = 0.250  # 14 px at 17.9 um/px
MARK_DIA_TOL_UM = 50.0
POSITION_TOL_UM = 50.0  # set by apply_layout
CHAMFER_NOMINAL_MM = 0.10  # drawing C0.1
CHAMFER_SEEN_MM = 0.30  # widest dark band seen on the real end faces (mean images, 2700 rpm)
EDGE_MARGIN_MM = 0.10  # plan section 7: edge of mark to chamfer start
MIN_CENTRE_INSET_MM = CHAMFER_SEEN_MM + EDGE_MARGIN_MM + 0.5 * MARK_DIA_MM + 0.05  # 0.575 mm
MIN_SPACING_MM = 1.0  # set by apply_layout
ALLOWED_GEOMETRIC_ERROR_UM = 3.0  # method 2: A - (B + C) against the true local gap
SURFACE_UM = 700.0  # every mark on every part sits this far in from its surface

# Observation window and camera framing (2700 rpm, Pressure condition 2 footage).
WINDOW_R_MM = 11.0
WINDOW_Y_MM = 29.0
SCALE_MM_PX = 17.938e-3
IMAGE_ROW0_PX, IMAGE_ROW1_PX = 501.3, 522.7  # rows above / below the window centre
IMAGE_COL0_PX, IMAGE_COL1_PX = 654.0, 626.0  # columns left / right of the vane centreline
VIEW_MARGIN_MM = 0.25  # mark radius + 0.125 mm to the edge of the view
LOWER_MIN_WINDOW_DEG = 60  # lower marks: in view at least this far either side of the top
FACE_NOTE_CYLINDER = (
    "마킹 면: 베인을 위로 두고 볼 때 흡입부 구멍 (옆면 관통) 이 오른쪽,",
    "토출부 (벽면을 판 홈) 가 왼쪽인 면. 압축기에서는 하부, 메인 베어링 반대쪽.",
)
RECESS_HALF_WIDTH_MM = 4.0 * math.sqrt(2.0)  # roller crank-side channel, 8 sqrt(2) mm (PHYSICS 3.3)

# Vane section: bore to full-thickness end, user 2026-11-03 (dug length 11 mm).
FULL_THICKNESS_DEPTH_MM = 14.0


# What differs between the vendors: the process and how the mark's relief is limited.
VENDORS = {
    "laser": {
        "title": "마커 레이저 어닐링 가공 견적 요청서 (초안)",
        "process": "레이저 어닐링 마킹",
        "relief": "재료 제거 없음, 융기·단차 1 µm 이하",
        "measured": "높이",
    },
    "etching": {
        "title": "마커 에칭 가공 견적 요청서 (초안)",
        "process": "에칭",
        "relief": "가공 깊이 1 µm 이내",
        "measured": "깊이",
    },
}


@dataclass(frozen=True)
class Layout:
    """One way of using the marks. Every row of marks has a single spacing.

    Curved rows are equally spaced in angle about the arc centre, so equally along the surface; a
    row at equal heights would open up toward its ends. Some marks leave the view away from top
    dead centre (LOWER_MIN_WINDOW_DEG).
    """

    folder: str
    name: str
    flat_from_top_um: tuple[float, ...]
    arc_step_deg: float
    arc_limit_deg: float
    roller_step_deg: float
    roller_limit_deg: float
    vane_from_bore_um: tuple[float, ...]
    position_tol_um: float
    min_spacing_mm: float
    profile_method: bool


METHODS = (
    Layout(
        folder="method1_profile",
        name="방식 1: 실측 윤곽에서 B, C를 찾아 쓰는 방식",
        flat_from_top_um=(1000.0, 3750.0, 6500.0, 9250.0, 12000.0),
        arc_step_deg=8.0,
        arc_limit_deg=40.0,
        roller_step_deg=8.0,
        roller_limit_deg=40.0,
        vane_from_bore_um=(4000.0, 8500.0, 13000.0),
        position_tol_um=50.0,
        min_spacing_mm=1.0,
        profile_method=True,
    ),
    Layout(
        folder="method2_allow3um",
        name="방식 2: 마주 보는 마커 쌍으로 재는 방식 (기하 오차 3 µm 이내)",
        flat_from_top_um=tuple(1050.0 + 600.0 * i for i in range(19)),
        # Different pitches on the two sides of a film: every offset occurs somewhere (vernier).
        arc_step_deg=4.0,
        arc_limit_deg=44.0,
        roller_step_deg=5.0,
        roller_limit_deg=40.0,
        vane_from_bore_um=(
            4450.0,
            5500.0,
            6550.0,
            7600.0,
            8650.0,
            9700.0,
            10750.0,
            11800.0,
            12850.0,
            13900.0,
            14950.0,
            16000.0,
            17050.0,
            18100.0,
        ),
        position_tol_um=20.0,
        min_spacing_mm=0.5,
        profile_method=False,
    ),
)
LAYOUT = METHODS[0]


def apply_layout(layout: Layout) -> None:
    """Point the module-level limits and the output folder at this method."""

    global LAYOUT, OUT, POSITION_TOL_UM, MIN_SPACING_MM
    LAYOUT = layout
    OUT = OUT_BASE / layout.folder
    POSITION_TOL_UM = layout.position_tol_um
    MIN_SPACING_MM = layout.min_spacing_mm


@dataclass(frozen=True)
class Marker:
    """One marker: nominal centre (mm, body frame) and how the order states it."""

    body: str
    ident: str
    x_mm: float
    y_mm: float
    surface: str
    surface_um: float
    along: str
    along_um: float


def arc_angles(limit_deg: float, step_deg: float) -> list[float]:
    """From +limit to -limit in equal steps, top first."""

    n = round(2.0 * limit_deg / step_deg)
    return [limit_deg - step_deg * i for i in range(n + 1)]


def bush_markers(g: RotaryGeometry, b: SwingBush) -> tuple[list[Marker], float]:
    """Right piece (flat towards -x as seen from the window); the left piece is its mirror."""

    radius = b.piece_outer_radius_m * 1e3 - SURFACE_UM * 1e-3
    flat = b.flat_offset_m * 1e3 + SURFACE_UM * 1e-3
    xs, ys = bush_piece_outline_mm(0.0, 0.0, 1.0)
    top = max(ys)
    rows = [(flat, top - t * 1e-3, "평면", "위쪽 끝", t) for t in LAYOUT.flat_from_top_um]
    for angle in arc_angles(LAYOUT.arc_limit_deg, LAYOUT.arc_step_deg):
        a = math.radians(angle)
        rows.append((radius * math.cos(a), radius * math.sin(a), "곡면", "곡면 중심각 (도)", angle))
    out = []
    for i, (x, y, surface, along, value) in enumerate(rows, start=1):
        for side, tag in ((1.0, "BR"), (-1.0, "BL")):
            out.append(Marker("bush", f"{tag}{i}", side * x, y, surface, SURFACE_UM, along, value))
    return out, top


def roller_markers(g: RotaryGeometry) -> list[Marker]:
    """Both sides of the groove, in equal angles about the groove centre, top first."""

    radius = g.cutout_radius_m * 1e3 + SURFACE_UM * 1e-3
    out = []
    n = 0
    for side in (1.0, -1.0):
        for angle in arc_angles(LAYOUT.roller_limit_deg, LAYOUT.roller_step_deg):
            n += 1
            a = math.radians(angle)
            out.append(
                Marker(
                    "roller",
                    f"C{n}",
                    side * radius * math.cos(a),
                    radius * math.sin(a),
                    "그루브 곡면",
                    SURFACE_UM,
                    "그루브 중심각 (도)",
                    angle,
                )
            )
    return out


def vane_markers(g: RotaryGeometry) -> list[Marker]:
    """Near both flanks, on the full-thickness part (coordinates: cylinder centre at the origin)."""

    half = 0.5 * g.vane_width_m * 1e3
    bore = g.cylinder_radius_m * 1e3
    out = []
    n = 0
    for from_bore_um in LAYOUT.vane_from_bore_um:
        for side in (1.0, -1.0):
            n += 1
            out.append(
                Marker(
                    "vane",
                    f"V{n}",
                    side * (half - SURFACE_UM * 1e-3),
                    bore - from_bore_um * 1e-3,
                    "베인 측면",
                    SURFACE_UM,
                    "보어 (중심선 연장)",
                    from_bore_um,
                )
            )
    return out


def camera_view():
    """What the camera sees: the window cut by the image frame."""

    from shapely.geometry import Point, box

    window = Point(0.0, WINDOW_Y_MM).buffer(WINDOW_R_MM, quad_segs=256)
    image = box(
        -IMAGE_COL0_PX * SCALE_MM_PX,
        WINDOW_Y_MM - IMAGE_ROW1_PX * SCALE_MM_PX,
        IMAGE_COL1_PX * SCALE_MM_PX,
        WINDOW_Y_MM + IMAGE_ROW0_PX * SCALE_MM_PX,
    )
    return window.intersection(image)


def view_region():
    """Where a mark centre must sit for the whole mark to be in view."""

    return camera_view().buffer(-VIEW_MARGIN_MM, quad_segs=64)


def motion(g: RotaryGeometry):
    angles = np.radians(np.arange(0.0, 360.0, 1.0))
    states = [prescribed_state(g, float(a)) for a in angles]
    x0 = np.array([s.cutout_center_m[0] * 1e3 for s in states])
    y0 = np.array([s.cutout_center_m[1] * 1e3 for s in states])
    turn = np.unwrap([s.rotor_orientation_rad for s in states])
    return x0, y0, turn - turn[0]


def world(
    marker: Marker, dx: float, dy: float, g: RotaryGeometry, m
) -> tuple[np.ndarray, np.ndarray]:
    x0, y0, turn = m
    x, y = marker.x_mm + dx, marker.y_mm + dy
    if marker.body == "vane":
        return np.full_like(y0, x), np.full_like(y0, y)
    if marker.body == "bush":
        return x0 + x, y0 + y
    return x0 + np.cos(turn) * x - np.sin(turn) * y, y0 + np.sin(turn) * x + np.cos(turn) * y


def outlines(g: RotaryGeometry, b: SwingBush):
    """Closed contours in each body's drawing frame (mm)."""

    from shapely.geometry import Point, Polygon

    right = Polygon(np.column_stack(bush_piece_outline_mm(0.0, 0.0, 1.0))).buffer(0)
    left = Polygon(np.column_stack(bush_piece_outline_mm(0.0, 0.0, -1.0))).buffer(0)
    state = prescribed_state(g, 0.0)
    groove = np.array(state.cutout_center_m) * 1e3
    rotor = Polygon(np.array(rotor_contour(g, 0.0).material) * 1e3 - groove).buffer(0)
    bore_centre = np.array(state.rotor_center_m) * 1e3 - groove
    bore = Point(*bore_centre).buffer(JOURNAL_RADIUS_M * 1e3, quad_segs=128)
    tip_y = state.vane_tip_m[1]
    vane = Polygon(np.column_stack(vane_outline_mm(g, tip_y))).buffer(0)
    return {"right": right, "left": left, "rotor": rotor, "bore": bore, "vane": vane}


def visible_half_window_deg(seen: np.ndarray) -> int:
    """Crank angles in view without a break on both sides of top dead centre (180 = always)."""

    if seen.all():
        return 180
    half = 0
    while half < 179 and seen[half + 1] and seen[-(half + 1)]:
        half += 1
    return half


def check(markers: list[Marker], shapes: dict, g: RotaryGeometry) -> dict:
    """Clearance to the contour and crank angles in view, worst position included.

    The vane marks stay in view for the whole revolution. Bush and roller marks need at least the
    window around top dead centre (LOWER_MIN_WINDOW_DEG), with at least three of each row of parts
    always in view for a fit over the whole revolution. Roller marks keep clear of the crank side.
    """

    from shapely import contains_xy
    from shapely.geometry import Point

    view = view_region()
    m = motion(g)
    tol = POSITION_TOL_UM * 1e-3
    offsets = [(tol * math.cos(a), tol * math.sin(a)) for a in np.radians(np.arange(0, 360, 45))]
    report = {}
    for mk in markers:
        if mk.body == "bush":
            shape = shapes["right"] if mk.x_mm > 0 else shapes["left"]
        elif mk.body == "roller":
            shape = shapes["rotor"]
        else:
            shape = shapes["vane"]
        p = Point(mk.x_mm, mk.y_mm)
        if not shape.contains(p):
            raise ValueError(f"{mk.ident} lies outside its part")
        clearance = float(shape.exterior.distance(p))
        seen = np.ones(360, dtype=bool)
        for dx, dy in [(0.0, 0.0), *offsets]:
            wx, wy = world(mk, dx, dy, g, m)
            seen &= contains_xy(view, wx, wy)
        share = float(np.mean(seen))
        half_window = visible_half_window_deg(seen)
        report[mk.ident] = {
            "clearance_to_contour_mm": round(clearance, 3),
            "visible_share_worst": round(share, 4),
            "visible_half_window_deg": half_window,
        }
        if clearance < MIN_CENTRE_INSET_MM:
            raise ValueError(
                f"{mk.ident}: {clearance:.3f} mm to the contour < {MIN_CENTRE_INSET_MM}"
            )
        if half_window < (180 if mk.body == "vane" else LOWER_MIN_WINDOW_DEG):
            raise ValueError(f"{mk.ident}: in view only +-{half_window} deg about the top")
        if mk.body == "roller" and mk.y_mm < 0.0:
            to_recess = abs(mk.x_mm) - RECESS_HALF_WIDTH_MM
            report[mk.ident]["clearance_to_recess_mm"] = round(to_recess, 3)
            if to_recess < MIN_CENTRE_INSET_MM:
                raise ValueError(f"{mk.ident}: {to_recess:.3f} mm to the crank-side channel")
    for prefix in ("BR", "BL", "C"):
        for sign in (1.0, -1.0):
            group = [
                mk
                for mk in markers
                if mk.ident.startswith(prefix)
                and mk.x_mm * sign > 0
                and mk.ident[len(prefix)].isdigit()
            ]
            always = [mk for mk in group if report[mk.ident]["visible_half_window_deg"] == 180]
            if group and len(always) < 3:
                raise ValueError(f"{prefix}: only {len(always)} marks always in view")
    for body in {mk.body for mk in markers}:
        group = [mk for mk in markers if mk.body == body]
        for i, a in enumerate(group):
            for c in group[i + 1 :]:
                d = math.hypot(a.x_mm - c.x_mm, a.y_mm - c.y_mm)
                if d < MIN_SPACING_MM:
                    raise ValueError(f"{a.ident}-{c.ident} only {d:.2f} mm apart")
    return report


def allowed_zone(shape, body: str, g: RotaryGeometry):
    """Where a mark centre may sit: inset from the contour and in view.

    On the vane, in view for the whole revolution; on the bush and roller, within
    LOWER_MIN_WINDOW_DEG of top dead centre. The roller also excludes the crank-side channel.
    """

    from shapely import affinity
    from shapely.geometry import box

    zone = shape.buffer(-MIN_CENTRE_INSET_MM, quad_segs=32)
    view = view_region()
    x0, y0, turn = motion(g)
    if body == "vane":
        return zone.intersection(view)
    angles = np.arange(0, 360, 2)
    angles = angles[np.abs((angles + 180) % 360 - 180) <= LOWER_MIN_WINDOW_DEG]
    if body == "roller":
        half = RECESS_HALF_WIDTH_MM + MIN_CENTRE_INSET_MM
        zone = zone.difference(box(-half, -40.0, half, 0.0))
    for x, y, t in zip(x0[angles], y0[angles], turn[angles], strict=True):
        moved = affinity.translate(view, -x, -y)
        if body == "roller":
            moved = affinity.rotate(moved, -t, origin=(0.0, 0.0), use_radians=True)
        zone = zone.intersection(moved)
    return zone


# ---------------------------------------------------------------- DXF


def new_dxf(ezdxf):
    from ezdxf import units

    doc = ezdxf.new("R2013", setup=True)
    doc.units = units.MM
    doc.header["$MEASUREMENT"] = 1
    doc.styles.add("KR", font="malgun.ttf")
    for name, color, linetype in (
        ("OUTLINE", 7, "CONTINUOUS"),
        ("CHAMFER_REF", 8, "DASHED"),
        ("ALLOWED", 3, "CONTINUOUS"),
        ("MARKER", 1, "CONTINUOUS"),
        ("DATUM", 5, "CENTER"),
        ("REFERENCE", 8, "DASHED"),
        ("LOW_ZONE", 6, "CONTINUOUS"),
        ("FACE_NOTE", 1, "CONTINUOUS"),
        ("DIM", 4, "CONTINUOUS"),
        ("TEXT", 7, "CONTINUOUS"),
    ):
        doc.layers.add(name, color=color, linetype=linetype)
    style = doc.dimstyles.new("MK")
    style.dxf.dimtxsty = "KR"
    return doc


def add_polygon(msp, polygon, layer: str) -> None:
    geoms = polygon.geoms if hasattr(polygon, "geoms") else [polygon]
    for geom in geoms:
        if geom.is_empty:
            continue
        msp.add_lwpolyline(list(geom.exterior.coords)[:-1], close=True, dxfattribs={"layer": layer})


def add_text(msp, text: str, x: float, y: float, height: float, layer: str = "TEXT") -> None:
    msp.add_text(text, height=height, dxfattribs={"layer": layer, "style": "KR", "insert": (x, y)})


def dim_override(size: float) -> dict:
    return {
        "dimtxt": size,
        "dimasz": 0.7 * size,
        "dimexo": 0.2 * size,
        "dimexe": 0.4 * size,
        "dimgap": 0.3 * size,
        "dimtad": 1,
        "dimtxsty": "KR",
        "dimtih": 0,
        "dimtoh": 0,
        "dimclrd": 4,
        "dimclre": 4,
        "dimclrt": 4,
    }


def add_marks(
    msp,
    markers: list[Marker],
    height: float,
    label: tuple[float, float],
    arc_labels_outside: bool = False,
) -> None:
    for mk in markers:
        msp.add_circle((mk.x_mm, mk.y_mm), 0.5 * MARK_DIA_MM, dxfattribs={"layer": "MARKER"})
        msp.add_point((mk.x_mm, mk.y_mm), dxfattribs={"layer": "MARKER"})
        sign = 1.0 if mk.x_mm >= 0 else -1.0
        tx = mk.x_mm + sign * label[0] - (0.0 if sign > 0 else 2.2 * height)
        inward = (mk.body == "bush" and mk.surface == "곡면") or mk.body == "vane"
        if inward:  # toward the middle of the part, clear of the dimension or the edge line
            tx = mk.x_mm - sign * label[0] - (2.2 * height if sign > 0 else 0.0)
        ty = mk.y_mm + label[1]
        if arc_labels_outside and mk.surface == "곡면":  # no room between the arc and flat rows
            r = math.hypot(mk.x_mm, mk.y_mm)
            scale = (r + SURFACE_UM * 1e-3 + 0.2) / r
            tx = mk.x_mm * scale - (0.0 if sign > 0 else 3.2 * height)
            ty = mk.y_mm * scale - 0.5 * height
        elif arc_labels_outside and abs(mk.y_mm) > 4.0:  # the arc row closes in: beyond the flat
            tx = mk.x_mm - sign * 0.95 - (2.2 * height if sign > 0 else 0.0)
            ty = mk.y_mm - 0.5 * height
        elif mk.body == "roller" and mk.y_mm < 0.0:  # the row turns inward going down
            tx = mk.x_mm + sign * 0.35 - (0.0 if sign > 0 else 2.2 * height)
            ty = mk.y_mm - 0.5 * height
        add_text(msp, mk.ident, tx, ty, height)


def radial_dim(
    msp, inner, outer, distance: float, text: str, over: dict, dimstyle="MK", layer="DIM"
) -> None:
    """Aligned dimension whose text reads left to right."""

    p1, p2 = (inner, outer) if inner[0] <= outer[0] else (outer, inner)
    sign = 1.0 if inner[0] <= outer[0] else -1.0
    msp.add_aligned_dim(
        p1=p1,
        p2=p2,
        distance=sign * distance,
        dimstyle=dimstyle,
        text=text,
        override=over,
        dxfattribs={"layer": layer},
    ).render()


def bush_dxf(ezdxf, markers, shapes, g, b, top) -> object:
    doc = new_dxf(ezdxf)
    msp = doc.modelspace()
    h = 0.22
    for key in ("right", "left"):
        add_polygon(msp, shapes[key], "OUTLINE")
        add_polygon(msp, shapes[key].buffer(-CHAMFER_NOMINAL_MM, quad_segs=32), "CHAMFER_REF")
        add_polygon(msp, allowed_zone(shapes[key], "bush", g), "ALLOWED")
    msp.add_line((-8.1, 0), (8.1, 0), dxfattribs={"layer": "DATUM"})
    msp.add_line((0, -7.5), (0, 7.2), dxfattribs={"layer": "DATUM"})
    add_text(
        msp,
        "마킹 면: 상하 구분 없음. 조각마다 끝면 한쪽에만 마킹하고, 그 면을 조립 기준면으로 사용.",
        -12.0,
        8.1,
        0.3,
        layer="FACE_NOTE",
    )
    add_text(
        msp,
        "마킹할 면을 위로, BR은 평면이 왼쪽, BL은 평면이 오른쪽에 오게 놓고 잼.",
        -12.0,
        7.6,
        0.3,
        layer="FACE_NOTE",
    )
    right = {mk.ident: mk for mk in markers if mk.ident.startswith("BR")}
    add_marks(msp, markers, h, (0.22, 0.2), arc_labels_outside=len(right) > 13)
    over = dim_override(h)
    flat = b.flat_offset_m * 1e3
    radius = b.piece_outer_radius_m * 1e3
    flat_row = sorted((mk for mk in right.values() if mk.surface == "평면"), key=lambda mk: mk.y_mm)
    arc_row = sorted((mk for mk in right.values() if mk.surface == "곡면"), key=lambda mk: mk.y_mm)
    few = len(right) <= 6
    for mk in flat_row if few else (flat_row[0], flat_row[-1]):
        base_y = mk.y_mm + (0.5 if mk is flat_row[-1] else -0.55)
        msp.add_linear_dim(
            base=(mk.x_mm, base_y),
            p1=(flat, mk.y_mm),
            p2=(mk.x_mm, mk.y_mm),
            location=(flat - 0.75, base_y),
            angle=0,
            dimstyle="MK",
            text=f"{SURFACE_UM:.0f} µm",
            override=over,
            dxfattribs={"layer": "DIM"},
        ).render()
    # Many marks: one dimension, on the arc mark with the widest free stretch below it.
    gaps = [(b_.y_mm - a_.y_mm, b_) for a_, b_ in zip(arc_row, arc_row[1:], strict=False)]
    dense_arc = len(arc_row) > 12  # no free stretch left: say it in words instead
    if dense_arc:
        add_text(msp, f"곡면 마커는 모두 곡면에서 {SURFACE_UM:.0f} µm", 9.0, 7.0, h, layer="DIM")
    for mk in () if dense_arc else arc_row if few else (max(gaps, key=lambda gap: gap[0])[1],):
        r = math.hypot(mk.x_mm, mk.y_mm)
        radial_dim(
            msp,
            (mk.x_mm * radius / r, mk.y_mm * radius / r),
            (mk.x_mm, mk.y_mm),
            0.55,
            f"{SURFACE_UM:.0f} µm",
            over,
        )
    pitch = LAYOUT.flat_from_top_um[1] - LAYOUT.flat_from_top_um[0]
    arc_um = math.radians(LAYOUT.arc_step_deg) * (radius - SURFACE_UM * 1e-3) * 1e3
    lines = (
        f"평면 {flat_row[-1].ident}–{flat_row[0].ident}",
        f"위쪽 끝에서 {LAYOUT.flat_from_top_um[0]:.0f} µm부터",
        f"{pitch:.0f} µm 간격",
        "",
        f"곡면 {arc_row[-1].ident}–{arc_row[0].ident}",
        f"곡면 중심각 +{LAYOUT.arc_limit_deg:.0f}°부터",
        f"-{LAYOUT.arc_limit_deg:.0f}°까지 {LAYOUT.arc_step_deg:.0f}° 간격",
        f"(호 길이 {arc_um:.0f} µm)",
    )
    for i, line in enumerate(lines):
        add_text(msp, line, 9.0, 6.2 - 0.38 * i, h, layer="DIM")
    add_text(
        msp, "관측창에서 본 방향. 원점 = 그루브 중심. 단위 mm (치수 문자는 µm).", -12.0, -8.3, 0.3
    )
    add_text(
        msp,
        f"마커 지름 {MARK_DIA_MM * 1e3:.0f} µm, 조각당 {len(right)}개, 총 {2 * len(right)}개. "
        "왼쪽 조각은 오른쪽의 좌우 대칭.",
        -12.0,
        -8.8,
        0.3,
    )
    add_text(
        msp,
        "표면 = 습동면 (모따기 전). 점선 = 도면 모따기 C0.1, 초록 = 마커 중심 허용 영역.",
        -12.0,
        -9.3,
        0.3,
    )
    add_text(msp, "공칭 CAD 기준 초안. 가공 형상 수령 후 갱신.", -12.0, -9.8, 0.3)
    return doc


def roller_dxf(ezdxf, markers, shapes, g) -> object:
    doc = new_dxf(ezdxf)
    msp = doc.modelspace()
    h = 0.32
    add_polygon(msp, shapes["rotor"], "OUTLINE")
    bore = shapes["bore"]
    add_polygon(msp, bore, "OUTLINE")
    groove = g.cutout_radius_m * 1e3
    zone = allowed_zone(shapes["rotor"], "roller", g)
    add_polygon(msp, zone, "ALLOWED")
    msp.add_line((0, -28), (0, 9.6), dxfattribs={"layer": "DATUM"})
    add_text(
        msp,
        "마킹 면: 끝면과 낮은 부분 (크랭크 쪽 채널) 의 높이 차이가 2.9 mm인 면 (반대쪽은 3.4 mm).",
        -14.0,
        9.9,
        0.5,
        layer="FACE_NOTE",
    )
    msp.add_line((-13, 0), (13, 0), dxfattribs={"layer": "DATUM"})
    add_marks(msp, markers, h, (0.3, 0.25))
    over = dim_override(h)
    right = [mk for mk in markers if mk.x_mm > 0]
    # Ends of the low part (crank-side channel): from the groove down to the crank-pin bore.
    half = RECESS_HALF_WIDTH_MM
    state = prescribed_state(g, 0.0)
    bore_y = (state.rotor_center_m[1] - state.cutout_center_m[1]) * 1e3
    bore_top = bore_y + math.sqrt((JOURNAL_RADIUS_M * 1e3) ** 2 - half**2)
    groove_y = -math.sqrt(groove**2 - half**2)
    for side in (1.0, -1.0):
        msp.add_line(
            (side * half, groove_y), (side * half, bore_top), dxfattribs={"layer": "LOW_ZONE"}
        )
    msp.add_linear_dim(
        base=(0.0, -8.9),
        p1=(-half, -8.9),
        p2=(half, -8.9),
        angle=0,
        dimstyle="MK",
        text=f"낮은 부분 폭 {2 * half * 1e3:.0f} µm",
        override=over,
        dxfattribs={"layer": "DIM"},
    ).render()
    for mk in right:
        r = math.hypot(mk.x_mm, mk.y_mm)
        # The rim is too narrow for dimensions: radial line to the mark.
        surface = (mk.x_mm * groove / r, mk.y_mm * groove / r)
        msp.add_line(surface, (mk.x_mm, mk.y_mm), dxfattribs={"layer": "DIM"})
    add_text(msp, "모든 마커: 그루브 곡면에서", -3.4, 0.7, h, layer="DIM")
    add_text(msp, f"재료 안쪽으로 {SURFACE_UM:.0f} µm", -3.4, 0.2, h, layer="DIM")
    # The lowest mark on the right has free space below it for the dimension itself.
    last = min(right, key=lambda mk: mk.y_mm)
    r = math.hypot(last.x_mm, last.y_mm)
    radial_dim(
        msp,
        (last.x_mm * groove / r, last.y_mm * groove / r),
        (last.x_mm, last.y_mm),
        -1.25,
        f"{SURFACE_UM:.0f} µm",
        over,
    )
    arc_um = math.radians(LAYOUT.roller_step_deg) * (groove + SURFACE_UM * 1e-3) * 1e3
    n_side = len(right)
    lines = (
        f"그루브 중심각 +{LAYOUT.roller_limit_deg:.0f}°부터",
        f"-{LAYOUT.roller_limit_deg:.0f}°까지 {LAYOUT.roller_step_deg:.0f}° 간격",
        f"(호 길이 {arc_um:.0f} µm)",
        f"오른쪽 C1–C{n_side}",
        f"왼쪽 C{n_side + 1}–C{2 * n_side}",
    )
    for i, line in enumerate(lines):
        add_text(msp, line, 11.0, 3.2 - 0.6 * i, h, layer="DIM")
    x0 = -14.0
    add_text(
        msp,
        "관측창 쪽 끝면에서 본 방향 (θ = 0°). 원점 = 그루브 중심, +y = 입구 쪽. 단위 mm.",
        x0,
        12.6,
        0.5,
    )
    add_text(
        msp,
        f"마커 지름 {MARK_DIA_MM * 1e3:.0f} µm, 좌우 각 {len(right)}개, 총 {2 * len(right)}개. "
        "초록 = 마커 중심 허용 영역.",
        x0,
        11.7,
        0.5,
    )
    add_text(
        msp,
        "자홍색 선 = 낮은 부분 (크랭크 쪽 채널) 끝, 안쪽 마킹 금지. 부품 치수는 도면 우선.",
        x0,
        10.8,
        0.5,
    )
    return doc


def vane_dxf(ezdxf, markers, shapes, g) -> object:
    doc = new_dxf(ezdxf)
    msp = doc.modelspace()
    h = 0.32
    add_polygon(msp, shapes["vane"], "OUTLINE")
    add_polygon(msp, allowed_zone(shapes["vane"], "vane", g), "ALLOWED")
    half = 0.5 * g.vane_width_m * 1e3
    bore = g.cylinder_radius_m * 1e3
    y_full = bore - FULL_THICKNESS_DEPTH_MM
    tip_y = prescribed_state(g, 0.0).vane_tip_m[1]
    add_text(msp, "이 아래 = 파인 구간 (윗면·아랫면 레지만 있음)", half + 0.4, y_full - 0.1, h)
    # Both ends of the low part: this line and the vane tip.
    msp.add_line((-half, tip_y * 1e3), (half, tip_y * 1e3), dxfattribs={"layer": "LOW_ZONE"})
    msp.add_line((-half, y_full), (half, y_full), dxfattribs={"layer": "LOW_ZONE"})
    msp.add_linear_dim(
        base=(-half - 0.9, y_full),
        p1=(-half, y_full),
        p2=(-half, tip_y * 1e3),
        angle=90,
        dimstyle="MK",
        text=f"파인 구간 {(y_full - tip_y * 1e3) * 1e3:.0f} µm",
        override=dim_override(h),
        dxfattribs={"layer": "DIM"},
    ).render()
    add_text(msp, "파인 구간 끝 = 베인 끝", half + 0.4, tip_y * 1e3 - 0.1, h)
    msp.add_line((0, 13.0), (0, bore + 1.0), dxfattribs={"layer": "DATUM"})
    add_text(
        msp,
        FACE_NOTE_CYLINDER[0],
        -13.0,
        12.2,
        0.5,
        layer="FACE_NOTE",
    )
    add_text(
        msp,
        FACE_NOTE_CYLINDER[1],
        -13.0,
        11.3,
        0.5,
        layer="FACE_NOTE",
    )
    add_text(msp, "← 토출부 쪽", -13.0, 18.0, 0.5, layer="FACE_NOTE")
    add_text(msp, "흡입부 구멍 쪽 →", 5.0, 18.0, 0.5, layer="FACE_NOTE")
    msp.add_arc((0, 0), bore, 80.0, 100.0, dxfattribs={"layer": "OUTLINE"})
    add_marks(msp, markers, h, (0.3, 0.25))
    over = dim_override(h)
    upper = [mk for mk in markers if mk.x_mm > 0]
    few = len(upper) <= 3
    for mk in upper if few else (upper[0], upper[-1]):
        msp.add_linear_dim(
            base=(mk.x_mm, mk.y_mm + 0.8),
            p1=(half, mk.y_mm),
            p2=(mk.x_mm, mk.y_mm),
            location=(half + 1.1, mk.y_mm + 0.8),
            angle=0,
            dimstyle="MK",
            text=f"{SURFACE_UM:.0f} µm",
            override=over,
            dxfattribs={"layer": "DIM"},
        ).render()
    if few:
        for i, mk in enumerate(upper):
            msp.add_linear_dim(
                base=(7.0 + 1.6 * i, bore),
                p1=(0.0, bore),
                p2=(mk.x_mm, mk.y_mm),
                angle=90,
                dimstyle="MK",
                text=f"{mk.along_um:.0f} µm",
                override=over,
                dxfattribs={"layer": "DIM"},
            ).render()
    else:
        add_text(msp, "보어에서 거리 (좌우 쌍)", 7.0, 36.0, h, layer="DIM")
        for i, (a, c) in enumerate(zip(markers[::2], markers[1::2], strict=True)):
            text = f"{a.ident}, {c.ident}: {a.along_um:.0f} µm"
            add_text(msp, text, 7.0, 35.3 - 0.7 * i, h, layer="DIM")
    add_text(msp, "관측창 쪽 끝면에서 본 방향. 원점 = 실린더 중심. 단위 mm.", -13.0, 10.5, 0.5)
    add_text(
        msp,
        f"마커 지름 {MARK_DIA_MM * 1e3:.0f} µm, {len(markers)}개. 초록 = 마커 중심 허용 영역, "
        "자홍색 선 = 파인 구간 양 끝.",
        -13.0,
        9.6,
        0.5,
    )
    add_text(msp, "베인 길이는 모델 25.0 mm, 실물 25.4 mm: 높이 기준은 보어.", -13.0, 8.7, 0.5)
    return doc


def cylinder_dxf(ezdxf, markers, shapes, g) -> object:
    """The vane on the whole bore, with the ports where the bore opens to them.

    The model has the bore, the vane and the port angles only (PHYSICS 3.1, 3.3). The outside of the
    cylinder, its bolt holes, the suction hole and the discharge notch have no dimensions here, so
    they are not drawn: the supplied part governs.
    """

    doc = new_dxf(ezdxf)
    msp = doc.modelspace()
    bore = g.cylinder_radius_m * 1e3
    tip_y = prescribed_state(g, 0.0).vane_tip_m[1] * 1e3
    xs, ys = vane_outline_mm(g, tip_y / 1e3, close_bore_arc=False)
    right_az = math.atan2(ys[0], xs[0])
    left_az = math.atan2(ys[-1], xs[-1])
    sweep = np.linspace(left_az, right_az + 2.0 * math.pi, 361)
    points = [
        *zip(xs, ys, strict=True),
        *zip(bore * np.cos(sweep), bore * np.sin(sweep), strict=True),
    ]
    msp.add_lwpolyline(points[:-1], close=True, dxfattribs={"layer": "OUTLINE"})
    add_polygon(msp, allowed_zone(shapes["vane"], "vane", g), "ALLOWED")
    half = 0.5 * g.vane_width_m * 1e3
    y_full = bore - FULL_THICKNESS_DEPTH_MM
    for y in (y_full, tip_y):
        msp.add_line((-half, y), (half, y), dxfattribs={"layer": "LOW_ZONE"})
    msp.add_line((-41.0, 0.0), (41.0, 0.0), dxfattribs={"layer": "DATUM"})
    msp.add_line((0.0, -39.5), (0.0, 41.0), dxfattribs={"layer": "DATUM"})
    add_marks(msp, markers, 0.32, (0.3, 0.25))

    def tick(angle_deg: float) -> tuple[float, float]:
        """End of a radial tick at an angle from the vane, positive toward the suction side."""

        a = math.radians(angle_deg)
        for r0, r1 in ((bore, bore + 5.0),):
            msp.add_line(
                (r0 * math.sin(a), r0 * math.cos(a)),
                (r1 * math.sin(a), r1 * math.cos(a)),
                dxfattribs={"layer": "FACE_NOTE"},
            )
        return (bore + 5.0) * math.sin(a), (bore + 5.0) * math.cos(a)

    suction = (g.suction_seal_angle_deg, g.compression_start_angle_deg)
    close = 360.0 - g.recompression_angle_deg
    discharge = (close - g.discharge_port_span_deg, close)
    for angle in (*suction, *discharge):
        tick(angle)
    h = 1.2
    add_text(msp, "흡입부 구멍 쪽 →", 18.0, 42.0, h, layer="FACE_NOTE")
    add_text(
        msp,
        f"베인에서 {suction[0]:.1f}–{suction[1]:.1f}°",
        18.0,
        40.2,
        h,
        layer="FACE_NOTE",
    )
    add_text(msp, "← 토출부 쪽", -34.0, 42.0, h, layer="FACE_NOTE")
    add_text(
        msp,
        f"베인에서 {360.0 - discharge[1]:.1f}–{360.0 - discharge[0]:.1f}°",
        -34.0,
        40.2,
        h,
        layer="FACE_NOTE",
    )
    add_text(msp, f"보어 지름 {2.0 * bore * 1e3:.0f} µm", -30.0, -14.0, h, layer="DIM")
    add_text(msp, "원점 = 실린더 중심", -30.0, -16.0, h, layer="DIM")
    for i, (text, layer) in enumerate(
        (
            (FACE_NOTE_CYLINDER[0], "FACE_NOTE"),
            (FACE_NOTE_CYLINDER[1], "FACE_NOTE"),
            (
                "외곽, 볼트 구멍, 흡입 구멍, 토출 홈은 치수가 없어 미표시: 지급품 실물 기준.",
                "FACE_NOTE",
            ),
            (
                f"마커 {len(markers)}개, 지름 {MARK_DIA_MM * 1e3:.0f} µm. "
                "번호와 치수: marker_layout_vane.dxf.",
                "TEXT",
            ),
            (
                "자홍색 선 = 파인 구간 양 끝, 눈금 선 = 포트 각도 (베인 중심선 기준). 단위 mm.",
                "TEXT",
            ),
        )
    ):
        add_text(msp, text, -46.0, -41.5 - 1.9 * i, h, layer=layer)
    return doc


def overview_figures(markers: list[Marker], shapes: dict) -> None:
    """Small whole-part pictures for the request. Illustration only, one plot per file."""

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle

    plt.rcParams["font.family"] = ["Arial", "Malgun Gothic"]

    # Roller: model contour, with the part of it that the detail drawing shows.
    fig, ax = plt.subplots(figsize=(46 / 25.4, 46 / 25.4))
    for shape in (shapes["rotor"], shapes["bore"]):
        ax.plot(*shape.exterior.xy, color="black", lw=0.7)
    bore_top = -25.0 + math.sqrt((JOURNAL_RADIUS_M * 1e3) ** 2 - RECESS_HALF_WIDTH_MM**2)
    for side in (1.0, -1.0):
        ax.plot(
            [side * RECESS_HALF_WIDTH_MM] * 2,
            [-RECESS_HALF_WIDTH_MM, bore_top],
            color="#d000d0",
            lw=0.7,
        )
    marks = [mk for mk in markers if mk.body == "roller"]
    ax.plot([mk.x_mm for mk in marks], [mk.y_mm for mk in marks], "o", color="red", ms=1.0)
    ax.add_patch(Rectangle((-14.5, -9.5), 32.5, 19.0, fill=False, ec="#1f4e9c", lw=0.8, ls="--"))
    ax.text(
        0.0, 12.0, "점선 = 왼쪽 그림 범위", ha="center", va="bottom", fontsize=7, color="#1f4e9c"
    )
    ax.text(0.0, -25.0, "크랭크핀\n보어", ha="center", va="center", fontsize=7)
    ax.set_xlim(-36.0, 36.0)
    ax.set_ylim(-61.0, 17.0)
    ax.set_aspect("equal")
    ax.axis("off")
    fig.savefig(OUT / "overview_roller.png", dpi=400, bbox_inches="tight", pad_inches=0.01)
    plt.close(fig)

    # Cylinder: the CAD render, the only picture of the outside (no dimensions available).
    source = ROOT / "refs" / "SG-1007_Cylinder.png"
    image = plt.imread(source)[140:810, 730:1640]
    fig, ax = plt.subplots(figsize=(62 / 25.4, 62 / 25.4 * image.shape[0] / image.shape[1]))
    ax.imshow(image, interpolation="lanczos")
    ax.text(10, 10, "보이는 윗면 =\n마킹 면", ha="left", va="top", fontsize=7, color="red")
    style = {"arrowstyle": "-", "lw": 0.6, "color": "black"}
    ax.annotate("베인", (560, 345), (800, 20), fontsize=7, ha="left", va="top", arrowprops=style)
    ax.annotate(
        "흡입 구멍", (735, 510), (760, 620), fontsize=7, ha="left", va="bottom", arrowprops=style
    )
    ax.axis("off")
    fig.subplots_adjust(0, 0, 1, 1)
    fig.savefig(OUT / "overview_cylinder.png", dpi=400)
    plt.close(fig)


def black_dimension_text(doc) -> None:
    """Preview only (call after saving the DXF): cyan text is hard to read on white paper."""

    msp = doc.modelspace()
    for text in msp.query('TEXT[layer=="DIM"]'):
        text.dxf.color = 7
    for dimension in msp.query("DIMENSION"):
        for entity in dimension.get_geometry_block().query("TEXT MTEXT"):
            entity.dxf.color = 7


def preview(doc, path: Path, width_in: float, extent: tuple[float, float, float, float]) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from ezdxf.addons.drawing import Frontend, RenderContext
    from ezdxf.addons.drawing.config import BackgroundPolicy, ColorPolicy, Configuration
    from ezdxf.addons.drawing.matplotlib import MatplotlibBackend

    plt.rcParams["font.family"] = ["Arial", "Malgun Gothic"]
    fig = plt.figure(
        figsize=(width_in, width_in * (extent[3] - extent[2]) / (extent[1] - extent[0]))
    )
    ax = fig.add_axes([0, 0, 1, 1])
    config = Configuration(
        background_policy=BackgroundPolicy.WHITE,
        color_policy=ColorPolicy.COLOR,
        min_lineweight=0.12,
    )
    Frontend(
        RenderContext(doc), MatplotlibBackend(ax, adjust_figure=False), config=config
    ).draw_layout(doc.modelspace())
    ax.set_xlim(extent[0], extent[1])
    ax.set_ylim(extent[2], extent[3])
    ax.set_aspect("equal")
    fig.savefig(path, dpi=220, facecolor="white")
    plt.close(fig)


# ---------------------------------------------------------------- literal pair coverage


def coverage_of_pairs(markers: list[Marker], g: RotaryGeometry, seed: int = 1) -> dict:
    """Share of the relative motion with a pair within the allowed error, and with position scatter.

    Nominal motion: the piece slides on the vane and the roller turns about the groove centre.
    The closest pair is taken at each position, as the video analysis would.
    """

    from shapely import contains_xy

    rng = np.random.default_rng(seed)
    allowed = ALLOWED_GEOMETRIC_ERROR_UM * 1e-3
    tol = POSITION_TOL_UM * 1e-3
    x0, y0, turn = motion(g)
    stroke = np.linspace(y0.min(), y0.max(), 1801)
    view = view_region()
    cos_t, sin_t = np.cos(turn), np.sin(turn)

    def in_view(bu: np.ndarray, ro: np.ndarray) -> np.ndarray:
        """Per crank angle, per (roller mark, bush mark): are both marks in the view?"""

        vb = np.array([contains_xy(view, x0 + x, y0 + y) for x, y in bu]).T
        vr = np.array(
            [
                contains_xy(view, x0 + cos_t * x - sin_t * y, y0 + sin_t * x + cos_t * y)
                for x, y in ro
            ]
        ).T
        return vr[:, :, None] & vb[:, None, :]

    # B and C are measured after marking, so a mark's scatter normal to its surface is known and
    # is not an error: only the slip along the surface enters. Best pair in view per crank angle.
    def curved(bu: np.ndarray, ro: np.ndarray, seen: np.ndarray) -> np.ndarray:
        rx = cos_t[:, None] * ro[:, 0] - sin_t[:, None] * ro[:, 1]
        ry = sin_t[:, None] * ro[:, 0] + cos_t[:, None] * ro[:, 1]
        dist = np.hypot(rx[:, :, None] - bu[:, 0], ry[:, :, None] - bu[:, 1])
        known = np.hypot(*ro.T)[None, :, None] - np.hypot(*bu.T)[None, None, :]
        return np.where(seen, np.abs(dist - known), np.inf).min(axis=(1, 2))

    def flat(bu: np.ndarray, va: np.ndarray) -> np.ndarray:
        wy = stroke[:, None] + bu[:, 1]
        dx = va[:, 0][None, :, None] - bu[:, 0][None, None, :]
        dy = va[:, 1][None, :, None] - wy[:, None, :]
        return (np.hypot(dx, dy) - np.abs(dx)).min(axis=(1, 2))

    def xy(prefix: str, kind: str) -> np.ndarray:
        return np.array(
            [
                (mk.x_mm, mk.y_mm)
                for mk in markers
                if mk.ident.startswith(prefix) and mk.surface == kind
            ]
        )

    arc, flats = xy("BR", "곡면"), xy("BR", "평면")
    roller = np.array([(mk.x_mm, mk.y_mm) for mk in markers if mk.body == "roller" and mk.x_mm > 0])
    seen = in_view(arc, roller)
    vane = np.array([(mk.x_mm, mk.y_mm) for mk in markers if mk.body == "vane" and mk.x_mm > 0])
    out = {
        "allowed_error_um": ALLOWED_GEOMETRIC_ERROR_UM,
        "curved_nominal_max_error_um": round(float(curved(arc, roller, seen).max()) * 1e3, 2),
        "flat_nominal_max_error_um": round(float(flat(flats, vane).max()) * 1e3, 2),
    }
    for t, label in ((tol, "at_tolerance"), (0.01, "at_10um"), (0.005, "at_5um")):
        share_c, share_f = [], []
        for _ in range(100):
            noisy = [a + rng.uniform(-t, t, a.shape) for a in (arc, roller, flats, vane)]
            share_c.append(np.mean(curved(noisy[0], noisy[1], seen) <= allowed))
            share_f.append(np.mean(flat(noisy[2], noisy[3]) <= allowed))
        out[label] = {
            "tolerance_um": round(t * 1e3, 1),
            "curved_share_mean": round(float(np.mean(share_c)), 3),
            "curved_share_worst": round(float(np.min(share_c)), 3),
            "flat_share_mean": round(float(np.mean(share_f)), 3),
            "flat_share_worst": round(float(np.min(share_f)), 3),
        }
    return out


# ---------------------------------------------------------------- A, B, C explanation


def explain_figures(layout: Layout) -> None:
    """Two schematics, one per file. Not to scale: the gap is exaggerated to be seen."""

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle, Wedge

    plt.rcParams["font.family"] = ["Arial", "Malgun Gothic"]
    blue, green, red = "#1f4e9c", "#1a7f37", "#c0392b"

    def tag(ax, x, y, text, color="black", ha="left") -> None:
        ax.text(x, y, text, color=color, ha=ha, va="center", fontsize=12)

    def polar(r: float, deg: float) -> tuple[float, float]:
        return r * math.cos(math.radians(deg)), r * math.sin(math.radians(deg))

    # Curved: bush inside the groove surface, roller outside it.
    fig, ax = plt.subplots(figsize=(6.6, 4.4))
    surface_b, surface_r, inset = 7.0, 7.35, 0.75
    spread = 5.0 if layout.profile_method else 0.6
    ax.add_patch(Wedge((0, 0), surface_b, 0, 42, facecolor="#d9d9d9", edgecolor="black"))
    ax.add_patch(
        Wedge((0, 0), 9.4, 0, 42, width=9.4 - surface_r, facecolor="#f2efe6", edgecolor="black")
    )
    a_b, a_r = 20.0, 20.0 + spread
    mb, mr = polar(surface_b - inset, a_b), polar(surface_r + inset, a_r)
    ax.plot(*zip(mb, polar(surface_b, a_b), strict=True), color=green, lw=2.4)
    ax.plot(*zip(mr, polar(surface_r, a_r), strict=True), color=green, lw=2.4)
    ax.plot(*zip(mb, mr, strict=True), color=blue, lw=1.4, ls="--")
    ax.plot(*zip(polar(surface_b, a_b), polar(surface_r, a_b), strict=True), color=red, lw=3.0)
    ax.plot(*mb, "o", ms=10, mfc="white", mec="black")
    ax.plot(*mr, "o", ms=10, mfc="white", mec="black")
    tag(ax, *polar(5.3, 8), "부시")
    tag(ax, *polar(8.5, 8), "롤러")
    tag(ax, mb[0] - 0.18, mb[1] + 0.02, "부시 마커", ha="right")
    tag(ax, mr[0] + 0.18, mr[1] + 0.08, "롤러 마커")
    tag(ax, *polar(surface_b - 0.45, a_b - 3.4), "B", green)
    tag(ax, *polar(surface_r + 0.42, a_r + 3.0), "C", green)
    tag(
        ax,
        polar(surface_r + 0.1, a_b - 1.6)[0],
        polar(surface_r + 0.1, a_b - 1.6)[1],
        "간극 h",
        red,
    )
    midx, midy = 0.5 * (mb[0] + mr[0]), 0.5 * (mb[1] + mr[1])
    tag(ax, midx - 0.45, midy + 0.2, "A", blue, ha="right")
    ax.set_xlim(4.8, 10.2)
    ax.set_ylim(0.3, 5.5)
    ax.set_aspect("equal")
    ax.axis("off")
    fig.savefig(OUT / "explain_curved.png", dpi=200, bbox_inches="tight", facecolor="white")
    plt.close(fig)

    # Flat: vane on the left, bush on the right; the bush slides along the vane.
    fig, ax = plt.subplots(figsize=(6.6, 3.8))
    face_v, face_b, inset = 0.0, 0.6, 1.3
    offset = 1.4 if layout.profile_method else 0.2
    ax.add_patch(Rectangle((-3.0, 0), 3.0, 5, facecolor="#f2efe6", edgecolor="black"))
    ax.add_patch(Rectangle((face_b, 0), 3.0, 5, facecolor="#d9d9d9", edgecolor="black"))
    y_v, y_b = 2.2, 2.2 + offset
    mv, mb = (face_v - inset, y_v), (face_b + inset, y_b)
    ax.plot([mv[0], face_v], [y_v, y_v], color=green, lw=2.4)
    ax.plot([face_b, mb[0]], [y_b, y_b], color=green, lw=2.4)
    ax.plot([mv[0], mb[0]], [y_v, y_b], color=blue, lw=1.4, ls="--")
    ax.plot([face_v, face_b], [0.25, 0.25], color=red, lw=3.0)
    ax.plot(*mv, "o", ms=10, mfc="white", mec="black")
    ax.plot(*mb, "o", ms=10, mfc="white", mec="black")
    tag(ax, -2.9, 4.6, "베인")
    tag(ax, 2.95, 4.6, "부시")
    tag(ax, mv[0] - 0.1, y_v + 0.38, "베인 마커", ha="center")
    tag(ax, mb[0] + 0.15, y_b + 0.38, "부시 마커", ha="center")
    tag(ax, -0.65, y_v - 0.28, "C", green, ha="center")
    tag(ax, 0.95, y_b + 0.27, "B", green, ha="center")
    tag(ax, 0.3, -0.35, "간극 h", red, ha="center")
    tag(ax, 0.3, 0.5 * (y_v + y_b) + 0.55, "A", blue, ha="center")
    ax.annotate("", xy=(3.95, 4.3), xytext=(3.95, 1.2), arrowprops={"arrowstyle": "<->", "lw": 1.2})
    tag(ax, 4.05, 2.75, "부시 이동")
    ax.set_xlim(-3.2, 5.2)
    ax.set_ylim(-0.7, 5.1)
    ax.set_aspect("equal")
    ax.axis("off")
    fig.savefig(OUT / "explain_flat.png", dpi=200, bbox_inches="tight", facecolor="white")
    plt.close(fig)


# ---------------------------------------------------------------- tables


def write_reply_form(markers: list[Marker]) -> None:
    """One row per mark: the vendor fills in the measured distances to the surface."""

    with open(OUT / "measurement_reply_form.csv", "w", newline="", encoding="utf-8-sig") as handle:
        w = csv.writer(handle)
        w.writerow(
            [
                "부품",
                "번호",
                "구분 (B 또는 C)",
                "기준 표면",
                "요청 거리 (um)",
                "실측 거리 (um)",
                "두 번째 기준",
                "요청 값 (um 또는 도)",
                "실측 값 (um 또는 도)",
                "측정 장비 / 반복 오차",
            ]
        )
        for mk in markers:
            w.writerow(
                [
                    mk.body,
                    mk.ident,
                    "B" if mk.body == "bush" else "C",
                    mk.surface,
                    f"{mk.surface_um:.0f}",
                    "",
                    mk.along,
                    f"{mk.along_um:.0f}",
                    "",
                    "",
                ]
            )


def write_tables(markers: list[Marker], report: dict, coverage: dict | None) -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    write_reply_form(markers)
    with open(OUT / "marker_coords.csv", "w", newline="", encoding="utf-8-sig") as handle:
        w = csv.writer(handle)
        w.writerow(
            [
                "부품",
                "번호",
                "기준 표면",
                "표면에서 거리 (um)",
                "두 번째 기준",
                "기준에서 값 (um 또는 도)",
                "공칭 x (mm)",
                "공칭 y (mm)",
                "마커 지름 (um)",
                "위치 공차 (um)",
                "윤곽까지 거리 (mm)",
                "시야 안 비율",
                "시야 안 크랭크각 (상사점 ± 도, 180 = 항상)",
            ]
        )
        for mk in markers:
            r = report[mk.ident]
            w.writerow(
                [
                    mk.body,
                    mk.ident,
                    mk.surface,
                    f"{mk.surface_um:.0f}",
                    mk.along,
                    f"{mk.along_um:.0f}",
                    f"{mk.x_mm:.3f}",
                    f"{mk.y_mm:.3f}",
                    f"{MARK_DIA_MM * 1e3:.0f}",
                    f"{POSITION_TOL_UM:.0f}",
                    r["clearance_to_contour_mm"],
                    r["visible_share_worst"],
                    r["visible_half_window_deg"],
                ]
            )
    zones = []
    for body in ("bush", "roller", "vane"):
        group = [mk for mk in markers if mk.body == body]
        zones.append(
            point_zone(
                body,
                [
                    [mk.x_mm for mk in group],
                    [mk.y_mm for mk in group],
                    [mk.surface_um for mk in group],
                    [mk.along_um for mk in group],
                    [report[mk.ident]["visible_half_window_deg"] for mk in group],
                ],
            )
        )
    write_dat(
        OUT / "marker_coords.dat",
        ["x_mm", "y_mm", "from_surface_um", "along_um_or_deg", "visible_half_window_deg"],
        zones,
        title="Marker layout, nominal CAD (bush and roller: groove centre; vane: cylinder centre)",
    )
    (OUT / "check_report.json").write_text(
        json.dumps(
            {
                "min_centre_inset_mm": MIN_CENTRE_INSET_MM,
                "position_tolerance_um": POSITION_TOL_UM,
                "min_spacing_mm": MIN_SPACING_MM,
                "literal_pair_coverage": coverage,
                "view": {
                    "window_radius_mm": WINDOW_R_MM,
                    "window_centre_y_mm": WINDOW_Y_MM,
                    "scale_mm_per_px": SCALE_MM_PX,
                    "margin_mm": VIEW_MARGIN_MM,
                },
                "markers": report,
            },
            indent=1,
            ensure_ascii=False,
        ),
        encoding="utf-8",
    )


# ---------------------------------------------------------------- quotation request


def quote_document():
    """A4 Word document in the quotation style, with its table, bullet and figure helpers."""

    from docx import Document
    from docx.enum.table import WD_TABLE_ALIGNMENT
    from docx.enum.text import WD_ALIGN_PARAGRAPH
    from docx.oxml import OxmlElement
    from docx.oxml.ns import qn
    from docx.shared import Mm, Pt, RGBColor

    doc = Document()
    section = doc.sections[0]
    section.page_width, section.page_height = Mm(210), Mm(297)
    section.left_margin = section.right_margin = Mm(20)
    section.top_margin = section.bottom_margin = Mm(18)

    def set_font(style, size: float, bold: bool = False) -> None:
        style.font.name = "Arial"
        style.font.size = Pt(size)
        style.font.bold = bold
        style.font.color.rgb = RGBColor(0, 0, 0)
        fonts = style.element.get_or_add_rPr().get_or_add_rFonts()
        fonts.set(qn("w:eastAsia"), "맑은 고딕")
        fonts.set(qn("w:ascii"), "Arial")
        fonts.set(qn("w:hAnsi"), "Arial")

    set_font(doc.styles["Normal"], 10)
    doc.styles["Normal"].paragraph_format.space_after = Pt(3)
    set_font(doc.styles["Title"], 18, True)
    border = doc.styles["Title"].element.pPr.find(qn("w:pBdr"))
    if border is not None:
        doc.styles["Title"].element.pPr.remove(border)
    set_font(doc.styles["Heading 1"], 12, True)
    doc.styles["Heading 1"].paragraph_format.space_before = Pt(10)
    doc.styles["Heading 1"].paragraph_format.space_after = Pt(4)
    doc.styles["Heading 1"].paragraph_format.keep_with_next = True
    set_font(doc.styles["List Bullet"], 10)

    def shade(cell, fill: str) -> None:
        props = cell._tc.get_or_add_tcPr()
        node = OxmlElement("w:shd")
        node.set(qn("w:val"), "clear")
        node.set(qn("w:color"), "auto")
        node.set(qn("w:fill"), fill)
        props.append(node)

    def table(
        rows: list[list[str]], widths: list[float], header: bool = True, label_col: bool = False
    ):
        t = doc.add_table(rows=len(rows), cols=len(rows[0]))
        t.style = "Table Grid"
        t.alignment = WD_TABLE_ALIGNMENT.CENTER
        t.autofit = False
        for i, row in enumerate(rows):
            for j, text in enumerate(row):
                cell = t.cell(i, j)
                cell.width = Mm(widths[j])
                para = cell.paragraphs[0]
                para.paragraph_format.space_after = Pt(1)
                para.paragraph_format.space_before = Pt(1)
                run = para.add_run(text)
                run.font.size = Pt(9)
                if (header and i == 0) or (label_col and j == 0):
                    run.bold = True
                    shade(cell, "E7E6E6")
        doc.add_paragraph().paragraph_format.space_after = Pt(2)
        return t

    def bullets(items: list[str]) -> None:
        for text in items:
            doc.add_paragraph(text, style="List Bullet")

    def figure(
        path: Path,
        width_mm: float,
        caption: str,
        beside: Path | None = None,
        beside_mm: float = 0.0,
    ) -> None:
        para = doc.add_paragraph()
        para.alignment = WD_ALIGN_PARAGRAPH.CENTER
        para.paragraph_format.keep_with_next = True
        para.add_run().add_picture(str(path), width=Mm(width_mm))
        if beside is not None:
            para.add_run().add_picture(str(beside), width=Mm(beside_mm))
        cap = doc.add_paragraph(caption)
        cap.alignment = WD_ALIGN_PARAGRAPH.CENTER
        cap.runs[0].font.size = Pt(9)

    def figure_pair(left: Path, right: Path, width_mm: float, caption: str) -> None:
        """Two pictures side by side, one caption underneath."""

        t = doc.add_table(rows=1, cols=2)
        t.alignment = WD_TABLE_ALIGNMENT.CENTER
        for cell, path in zip(t.rows[0].cells, (left, right), strict=True):
            para = cell.paragraphs[0]
            para.alignment = WD_ALIGN_PARAGRAPH.CENTER
            para.paragraph_format.keep_with_next = True
            para.add_run().add_picture(str(path), width=Mm(width_mm))
        cap = doc.add_paragraph(caption)
        cap.alignment = WD_ALIGN_PARAGRAPH.CENTER
        cap.runs[0].font.size = Pt(9)

    return doc, table, bullets, figure, figure_pair


def write_quote(markers: list[Marker], layout: Layout, vendor: str) -> Path:
    words = VENDORS[vendor]
    from docx import Document
    from docx.shared import Pt

    doc, table, bullets, figure, figure_pair = quote_document()

    def um_list(values) -> str:
        return ", ".join(f"{v:.0f}" for v in sorted(values))

    right_bush = [mk for mk in markers if mk.ident.startswith("BR")]
    n_flat = sum(mk.surface == "평면" for mk in right_bush)
    n_arc = len(right_bush) - n_flat
    n_roller = sum(mk.body == "roller" for mk in markers)
    n_vane = sum(mk.body == "vane" for mk in markers)
    total = 2 * len(right_bush) + n_roller + n_vane
    depth = f"{SURFACE_UM:.0f} µm"
    flat_pitch = layout.flat_from_top_um[1] - layout.flat_from_top_um[0]

    def arc_words(limit_deg: float, step_deg: float, radius_mm: float) -> str:
        arc_um = math.radians(step_deg) * radius_mm * 1e3
        return (
            f"+{limit_deg:.0f}°부터 −{limit_deg:.0f}°까지 {step_deg:.0f}° 간격 "
            f"(호 길이 {arc_um:.0f} µm)"
        )

    bush_arc = arc_words(layout.arc_limit_deg, layout.arc_step_deg, 7.972 - SURFACE_UM * 1e-3)
    roller_arc = arc_words(
        layout.roller_limit_deg, layout.roller_step_deg, 8.0005 + SURFACE_UM * 1e-3
    )

    doc.add_paragraph(words["title"], style="Title")
    doc.add_paragraph(layout.name).runs[0].bold = True
    table(
        [
            ["요청처", "", "업체명", ""],
            ["담당자 / 연락처", "", "납기 희망일", ""],
        ],
        [32, 53, 32, 53],
        header=False,
    )

    doc.add_heading("1. 요청 내용", level=1)
    doc.add_paragraph(
        f"지급품 끝면에 {words['process']}으로 원형 마커 총 {total}개를 새기는 "
        "가공의 견적을 요청합니다."
    )
    table(
        [
            ["품목 (수량)", "마커 수", "표면에서 들어간 거리", "두 번째 기준"],
            [
                "스윙 부시 조각 (좌우 1조)\n재질: SKH51",
                f"조각당 {len(right_bush)}개, 총 {2 * len(right_bush)}개",
                f"평면에서 {depth} {n_flat}개, 곡면에서 {depth} {n_arc}개",
                f"평면: 위쪽 끝에서 {layout.flat_from_top_um[0]:.0f}–"
                f"{layout.flat_from_top_um[-1]:.0f} µm, {flat_pitch:.0f} µm 간격 / "
                f"곡면: 곡면 중심각 {bush_arc}",
            ],
            [
                "롤러 (1개)\n재질: SKD 11",
                f"좌우 각 {n_roller // 2}개, 총 {n_roller}개",
                f"그루브 곡면에서 {depth}",
                f"그루브 중심각 {roller_arc}",
            ],
            [
                "실린더 베인 끝면 (1개)\n재질: STS440C",
                f"측면당 {n_vane // 2}개, 총 {n_vane}개",
                f"베인 측면에서 {depth}",
                f"보어에서: {um_list(layout.vane_from_bore_um)} µm",
            ],
        ],
        [36, 30, 40, 64],
    )
    doc.add_paragraph(
        "좌우는 대칭입니다. 위쪽 끝은 도면처럼 놓은 조각(BR은 평면이 왼쪽, BL은 오른쪽)의 "
        "위쪽 둥근 끝 정점입니다. 각도는 곡면 중심에서 수평선 기준으로 위쪽(입구 쪽)이 +입니다. "
        "보어 거리는 베인 중심선 위로 연장한 보어 곡면에서 잽니다. 좌표는 marker_coords.csv "
        "기준입니다."
    ).runs[0].font.size = Pt(9)

    doc.add_heading("2. 요구 사항", level=1)
    tolerance = f"± {POSITION_TOL_UM:.0f} µm"
    if not layout.profile_method:
        tolerance += " (어려우면 가능한 공차 회신)"
    measure = "모든 마커의 마커 중심–표면 실측 거리(B, C), 같은 부품 안 마커 사이 거리, 측정 장비"
    if layout.profile_method:
        measure += ", 끝면 표면 윤곽 점열(50 µm 간격, 원·직선 맞춤 없이)"
    table(
        [
            ["항목", "요구 사항"],
            [
                "마커",
                f"속이 찬 원 Ø{MARK_DIA_MM * 1e3:.0f} ± {MARK_DIA_TOL_UM:.0f} µm, 중심 간 "
                f"{MIN_SPACING_MM:.1f} mm 이상. {words['relief']} "
                "(가능 수준 회신)",
            ],
            [
                "위치",
                f"{tolerance}. 표면은 모따기 전 습동면이며 지급품 실물 기준입니다. 도면 좌표와 "
                "다르면 표면 거리를 우선합니다.",
            ],
            [
                "금지·공정",
                "부품당 도면에 지정한 끝면 한쪽만 마킹. 습동면, 모따기, 모서리 R 금지, 마커 "
                "가장자리는 모따기 시작선에서 100 µm 이상 이격. "
                "롤러 크랭크 쪽 채널(낮은 부분) 안쪽 금지. 마킹이 "
                "최종 공정이며 습동면 클램핑 금지.",
            ],
            [
                "사전 시편",
                f"같은 재질 시편에 마커 3개 이상을 새겨 사진과 {words['measured']} 측정값을 "
                "먼저 회신",
            ],
            [
                "측정 회신 (가능하면)",
                f"{measure}. 양식: measurement_reply_form.csv",
            ],
            ["납품 자료", f"마커 {words['measured']} 측정값, 확대 사진"],
            ["견적 구분", "가공비와 측정비를 나누고, 부품 수·마커 수에 따른 단가도 함께 회신"],
            [
                "첨부",
                "marker_layout_bush/roller/vane/cylinder.dxf (Drawing Exchange Format (DXF), 1:1, "
                "mm), "
                "marker_coords.csv",
            ],
        ],
        [32, 138],
        label_col=True,
    )

    heading = doc.add_heading("3. 마커가 필요한 이유", level=1)
    heading.paragraph_format.page_break_before = True
    doc.add_paragraph(
        "운전 중 간극은 수 µm에서 수십 µm라 영상에서 표면을 찾아 직접 잴 수 없습니다. 끝면의 "
        "마커를 촬영한 뒤 간극 h = A − (B + C)로 구합니다. A는 서로 다른 부품의 마커 사이 "
        "거리로 당사가 운전 영상에서 재고, B와 C는 마커 중심에서 자기 표면까지의 거리로 "
        "가공 후 실측값이 필요합니다."
    )
    if layout.profile_method:
        doc.add_paragraph(
            "부시는 롤러에 대해 ±10.37° 돌고 베인을 따라 ±4.5 mm 움직여 두 마커가 마주 보지 "
            "않습니다. 그래서 표면에 수직인 성분만 쓰고, B와 C는 그때 위치의 값을 표면 윤곽에서 "
            "찾아 씁니다. 마커 수가 적은 대신 B, C와 윤곽의 실측값이 정확도를 정합니다."
        )
    else:
        doc.add_paragraph(
            "부시는 롤러에 대해 ±10.37° 돌고 베인을 따라 ±4.5 mm 움직입니다. 간극 오차를 3 µm "
            "이내로 두려면 마커가 표면을 따라 약 ±92 µm 안에서 마주 봐야 하므로, 어느 "
            "크랭크각에서든 그런 쌍이 있도록 부품마다 간격을 다르게 하고, 한 부품 안에서는 같은 "
            "간격으로 잡았습니다."
        )
    doc.add_paragraph(
        "부시와 롤러의 아래쪽과 곡면 중앙 마커는 상사점 쪽 일부 구간에서만 관측창에 들어옵니다. "
        "위쪽 마커로 외삽하던 아래쪽과 중앙의 간극을 이 구간에서 더 정확히 재기 위한 것입니다."
    )
    figure_pair(
        OUT / "explain_curved.png",
        OUT / "explain_flat.png",
        78,
        "그림 1. 곡면(왼쪽)과 평면(오른쪽)의 A, B, C (개략도, 간극 과장)",
    )

    doc.add_heading("4. 마커 위치", level=1)
    figure(OUT / "preview_bush.png", 112, "그림 2. 부시 (marker_layout_bush.dxf)")
    heading = doc.add_paragraph()
    heading.paragraph_format.page_break_before = True
    heading.paragraph_format.space_after = Pt(0)
    figure(
        OUT / "preview_roller.png",
        120,
        "그림 3. 롤러 (marker_layout_roller.dxf). 오른쪽: 롤러 전체 형상 (윤곽, 치수 아님)",
        OUT / "overview_roller.png",
        46,
    )
    figure(
        OUT / "preview_vane.png",
        92,
        "그림 4. 베인 (marker_layout_vane.dxf). 오른쪽: 실린더 전체 형상 (CAD 렌더링, 치수 아님)",
        OUT / "overview_cylinder.png",
        62,
    )
    path = OUT / f"marker_quote_request_{vendor}.docx"
    # The user edits this file in Word: never overwrite those edits with a fresh one.
    if path.exists() and Document(path).core_properties.last_modified_by:
        path = OUT / f"marker_quote_request_{vendor}_generated.docx"
        print("kept the hand-edited quote; merge changes by hand from", path)
    doc.save(path)
    return path


# ---------------------------------------------------------------- marks on the supplied drawings
#
# The user's own part drawings (DXF exported from the CAD sheet, 2026-11-12) replace the contours
# built in code: the method 2 marks go on the real outline, in the 1:1 (or 2:1) view and in the
# enlarged view, and every dimension on the sheet is written in micrometres.

BLUEPRINT_DIR = OUT_BASE / "method 2 _ original blueprint"
BLUEPRINT_SOURCE = BLUEPRINT_DIR / "source"
BLUEPRINT_LAYERS = (  # name, colour, linetype
    ("MARKER", 1, "CONTINUOUS"),
    ("MARK_LABEL", 1, "CONTINUOUS"),
    ("MARK_DIM", 5, "CONTINUOUS"),
    ("MARK_REF", 8, "DASHED"),
    ("MARK_NOTE", 7, "CONTINUOUS"),
    ("MARK_ORIGIN", 6, "CONTINUOUS"),
)
TABLE_TEXT = 1.6  # sheet mm
# Tolerances on the supplied drawings (user, 2026-11-12). The spacing of neighbouring marks in a row
# sets the +-92 um pairing of method 2, so it carries the tight, one-sided tolerance; absolute
# positions and surface distances are measured afterwards and reported in the workbook.
SPACING_TOL_UM = (0.0, -20.0)  # upper, lower deviation of a neighbour spacing
GENERAL_TOL_UM = 50.0  # absolute position and surface distance (keeps the marks off the chamfer)
BLUEPRINT_BOOK = OUT_BASE / "marker_measurement_record.xlsx"
BLUEPRINT_QUOTE = OUT_BASE / "marker_quote_request_laser_blueprint.docx"
NOTE_TEXT = 1.8


@dataclass(frozen=True)
class SheetView:
    """One view of the part on the sheet: where the body-frame origin sits, the view scale and the
    angle (degrees, counter-clockwise) by which the CAD export turned the view on the sheet."""

    name: str
    origin: tuple[float, float]
    scale: float
    rot_deg: float = 0.0

    def at(self, x_mm: float, y_mm: float) -> tuple[float, float]:
        c, s = math.cos(math.radians(self.rot_deg)), math.sin(math.radians(self.rot_deg))
        return (
            self.origin[0] + self.scale * (c * x_mm - s * y_mm),
            self.origin[1] + self.scale * (s * x_mm + c * y_mm),
        )

    def body(self, sheet: np.ndarray) -> np.ndarray:
        """Sheet points (..., 2) back to the body frame (mm)."""

        c, s = math.cos(math.radians(self.rot_deg)), math.sin(math.radians(self.rot_deg))
        d = (np.asarray(sheet) - np.array(self.origin)) / self.scale
        return np.stack([c * d[..., 0] + s * d[..., 1], -s * d[..., 0] + c * d[..., 1]], axis=-1)


@dataclass(frozen=True)
class Blueprint:
    """A supplied drawing and how its views map onto the body frame of the marks.

    ``anchor`` is an arc drawn in every view (body frame: centre x, centre y, radius, mm). The
    approximate view origins are snapped onto it; a view without it stops the run, so a re-exported
    sheet with moved views cannot silently shift the marks.
    """

    part: str
    source: str
    views: tuple[SheetView, ...]  # the last one is the enlarged view that carries the labels
    anchor: tuple[float, float, float]
    notes_at: tuple[float, float]
    table_at: tuple[float, float]
    table_columns: int
    column_width: float
    label_text: float


BLUEPRINTS = (
    Blueprint(
        part="bush",
        source="bush_blueprint.dxf",
        views=(
            SheetView("main", (68.1485, 220.2347), 2.0),
            SheetView("A", (198.7353, 229.864), 4.0),
        ),
        anchor=(0.0, 0.0, 7.87),  # R7.87: outer radius 7.972 less the 0.1 mm edge fillet
        notes_at=(262.0, 276.0),
        table_at=(262.0, 240.0),
        table_columns=2,
        column_width=40.0,
        label_text=1.1,
    ),
    Blueprint(
        part="roller",
        source="roller_blueprint.dxf",
        views=(
            SheetView("main", (78.0517, 240.1515), 1.0),
            SheetView("A", (241.9122, 221.9466), 4.0),
        ),
        anchor=(0.0, 0.0, 8.0),  # the groove
        notes_at=(228.0, 150.0),
        table_at=(150.0, 150.0),
        table_columns=2,
        column_width=36.0,
        label_text=1.3,
    ),
    Blueprint(
        part="cylinder",
        source="cylinder_blueprint.dxf",
        views=(
            SheetView("main", (106.5982, 201.0598), 1.0),
            SheetView("A", (223.6408, 135.568), 3.0),
        ),
        anchor=(-2.5, 15.0, 1.4),  # vane tip corner, inner (edge fillet) line
        notes_at=(175.0, 93.0),
        table_at=(175.0, 139.0),
        table_columns=2,
        column_width=36.0,
        label_text=1.4,
    ),
)


def snap_view(doc, view: SheetView, anchor: tuple[float, float, float]) -> SheetView:
    """The view origin moved onto the anchor arc found on the sheet."""

    cx, cy, radius = anchor
    want = np.array(view.at(cx, cy))
    best = None
    for e in doc.modelspace().query("ARC CIRCLE"):
        centre = np.array((e.dxf.center.x, e.dxf.center.y))
        miss = float(np.hypot(*(centre - want)))
        if abs(e.dxf.radius - view.scale * radius) < 0.01 * view.scale and miss < 0.5 * view.scale:
            if best is None or miss < best[0]:
                best = (miss, centre)
    if best is None:
        raise ValueError(f"view {view.name}: anchor arc R{radius} not found near {want.round(3)}")
    turned = np.array(SheetView("", (0.0, 0.0), view.scale, view.rot_deg).at(cx, cy))
    origin = best[1] - turned
    return SheetView(view.name, (float(origin[0]), float(origin[1])), view.scale, view.rot_deg)


def sheet_segments(doc) -> np.ndarray:
    """Every visible edge of the sheet as straight pieces, shape (n, 2, 2), sheet mm."""

    from ezdxf import path as ezpath

    pieces = []
    for e in doc.modelspace():
        if not e.dxf.layer.startswith("Visible"):
            continue
        if e.dxftype() not in {"LINE", "ARC", "CIRCLE", "ELLIPSE", "SPLINE", "LWPOLYLINE"}:
            continue
        pts = np.array([(v.x, v.y) for v in ezpath.make_path(e).flattening(0.0005)])
        if len(pts) > 1:
            pieces.append(np.stack([pts[:-1], pts[1:]], axis=1))
    return np.concatenate(pieces)


def clearance_on_view(segments: np.ndarray, view: SheetView, markers: list[Marker]) -> dict:
    """Distance (mm, part scale) from every mark centre to the nearest drawn edge of this view."""

    xy = np.array([(mk.x_mm, mk.y_mm) for mk in markers])
    body = view.body(segments)
    lo, hi = xy.min(axis=0) - 2.0, xy.max(axis=0) + 2.0
    near = (body.max(axis=1) >= lo).all(axis=1) & (body.min(axis=1) <= hi).all(axis=1)
    a = body[near, 0]
    d = body[near, 1] - a
    out = {}
    for mk, p in zip(markers, xy, strict=True):
        t = np.clip(((p - a) * d).sum(axis=1) / np.maximum((d * d).sum(axis=1), 1e-18), 0.0, 1.0)
        out[mk.ident] = float(np.min(np.hypot(*(a + t[:, None] * d - p).T)))
    return out


def blueprint_setup(doc) -> None:
    from ezdxf.tools.standards import linetypes

    for name, desc, pattern in linetypes():
        if name == "DASHED" and name not in doc.linetypes:
            doc.linetypes.add(name, pattern=pattern, description=desc)
    for name, color, linetype in BLUEPRINT_LAYERS:
        if name not in doc.layers:
            doc.layers.add(name, color=color, linetype=linetype)
    if "KR" not in doc.styles:
        doc.styles.add("KR", font="malgun.ttf")
    if "MK_UM" not in doc.dimstyles:
        doc.dimstyles.new("MK_UM").dxf.dimtxsty = "KR"


def dimensions_in_um(doc) -> list[str]:
    """Rewrite the sheet's own dimensions in micrometres (true size: the view scale is undone)."""

    written = []
    for dim in doc.modelspace().query("DIMENSION"):
        kind = dim.dxf.dimtype & 7
        if kind in (2, 5):  # angles stay in degrees
            continue
        scale = dim.override().get("dimlfac", 1.0) or 1.0
        text = f"{ {3: 'Ø', 4: 'R'}.get(kind, '') }{dim.get_measurement() * scale * 1e3:.0f} µm"
        dim.dxf.text = text
        block = dim.get_geometry_block()
        for t in block.query("MTEXT"):
            t.text = text
            t.dxf.width = 0.0  # one line, never wrapped
        for t in block.query("TEXT"):
            t.dxf.text = text
        written.append(text)
    return written


def sheet_text(msp, text: str, at, height: float, align: str = "MIDDLE_LEFT", layer="MARK_NOTE"):
    from ezdxf.enums import TextEntityAlignment

    msp.add_text(text, height=height, dxfattribs={"layer": layer, "style": "KR"}).set_placement(
        at, align=TextEntityAlignment[align]
    )


def spacing_text(spacing_um: float) -> str:
    up, low = SPACING_TOL_UM
    return f"{spacing_um:.0f} µm (+{up:.0f} / {low:.0f} µm)"


def spacing_dim(msp, v: SheetView, a: Marker, c: Marker, offset_mm: float, size: float) -> None:
    """Aligned dimension between two neighbouring marks, offset towards the body-frame origin."""

    p1, p2 = np.array((a.x_mm, a.y_mm)), np.array((c.x_mm, c.y_mm))
    along = (p2 - p1) / np.hypot(*(p2 - p1))
    left = np.array((-along[1], along[0]))
    sign = -1.0 if left @ (0.5 * (p1 + p2)) > 0 else 1.0  # positive distance = left of p1 -> p2
    msp.add_aligned_dim(
        p1=v.at(*p1),
        p2=v.at(*p2),
        distance=sign * offset_mm * v.scale,
        dimstyle="MK_UM",
        text=spacing_text(float(np.hypot(*(p2 - p1))) * 1e3),
        override=sheet_dim_override(size),
        dxfattribs={"layer": "MARK_DIM"},
    ).render()


def sheet_dim_override(size: float) -> dict:
    over = dim_override(size)
    over.update(dimtxsty="KR", dimclrd=5, dimclre=5, dimclrt=5)
    return over


@dataclass(frozen=True)
class TableOrigin:
    """Origin of the coordinate table, on the part itself (body frame, mm).

    ``x_sign`` = -1 mirrors x (left bush piece: +x still points from the flat into the material).
    Marks whose name starts with ``prefix`` are measured from this origin.
    """

    name: str
    x_mm: float
    y_mm: float
    x_sign: float
    prefix: str

    def local(self, x_mm: float, y_mm: float) -> tuple[float, float]:
        return (self.x_sign * (x_mm - self.x_mm), y_mm - self.y_mm)

    def body(self, u_mm: float, v_mm: float) -> tuple[float, float]:
        return (self.x_mm + self.x_sign * u_mm, self.y_mm + v_mm)


def table_origins(part: str, g: RotaryGeometry, b: SwingBush) -> tuple[TableOrigin, ...]:
    """Bush: middle of each piece's flat face. Vane: middle of its free end (the tip); the other
    end runs into the cylinder and has no edge to measure from. Roller: groove centre."""

    if part == "bush":
        flat = b.flat_offset_m * 1e3
        return (TableOrigin("OR", flat, 0.0, 1.0, "BR"), TableOrigin("OL", -flat, 0.0, -1.0, "BL"))
    if part == "roller":
        return (TableOrigin("O", 0.0, 0.0, 1.0, ""),)
    tip = prescribed_state(g, 0.0).vane_tip_m[1] * 1e3
    return (TableOrigin("O", 0.0, tip, 1.0, ""),)


def origin_for(origins: tuple[TableOrigin, ...], mk: Marker) -> TableOrigin:
    return next(o for o in origins if mk.ident.startswith(o.prefix))


def table_rows(markers: list[Marker], origins: tuple[TableOrigin, ...]) -> list:
    """(name, x um, y um) per mark; mirrored pieces with equal numbers share one row."""

    rows = []
    for mk in markers:
        u, v = origin_for(origins, mk).local(mk.x_mm, mk.y_mm)
        rows.append((mk.ident, round(u * 1e3), round(v * 1e3)))
    if len(origins) == 2:
        first = [r for r in rows if r[0].startswith(origins[0].prefix)]
        second = [r for r in rows if r[0].startswith(origins[1].prefix)]
        if [r[1:] for r in first] == [r[1:] for r in second]:
            return [(f"{a[0]}, {c[0]}", *a[1:]) for a, c in zip(first, second, strict=True)]
    return rows


def coordinate_table(msp, rows: list, bp: Blueprint, header: list[str]) -> None:
    """Nominal mark centres in micrometres from the table origin, several columns."""

    h = TABLE_TEXT
    step = 1.5 * h
    per = math.ceil(len(rows) / bp.table_columns)
    x0, y0 = bp.table_at
    for i, line in enumerate(header):
        sheet_text(msp, line, (x0, y0 - 1.5 * NOTE_TEXT * i), NOTE_TEXT)
    y0 -= 1.5 * NOTE_TEXT * (len(header) - 1)
    xcol, ycol = 0.62 * bp.column_width, 0.92 * bp.column_width
    for c in range(bp.table_columns):
        cx = x0 + c * bp.column_width
        sheet_text(msp, "번호", (cx, y0 - 1.6 * step), h)
        sheet_text(msp, "x", (cx + xcol, y0 - 1.6 * step), h, "MIDDLE_RIGHT")
        sheet_text(msp, "y", (cx + ycol, y0 - 1.6 * step), h, "MIDDLE_RIGHT")
    for i, (name, u, v) in enumerate(rows):
        c, r = divmod(i, per)
        cx, cy = x0 + c * bp.column_width, y0 - (2.6 + r) * step
        sheet_text(msp, name, (cx, cy), h)
        sheet_text(msp, f"{u:.0f}", (cx + xcol, cy), h, "MIDDLE_RIGHT")
        sheet_text(msp, f"{v:.0f}", (cx + ycol, cy), h, "MIDDLE_RIGHT")


def origin_mark(
    msp,
    v: SheetView,
    o: TableOrigin,
    x_len: float,
    y_len: float,
    h: float,
    texts: list | None = None,
) -> None:
    """The table origin on one view: circle, cross, +x / +y arrows (lengths in part mm) and texts.

    ``texts`` = [(text, (u, v) part mm from the origin in table axes, alignment)]; the default puts
    +x above its arrow, +y above its tip and the name with (0, 0) under the origin. Left/right
    alignments are mirrored with the axis.
    """

    def at(u: float, w: float) -> tuple[float, float]:
        return v.at(*o.body(u, w))

    layer = {"layer": "MARK_ORIGIN"}
    ox, oy = at(0.0, 0.0)
    r = max(0.35, 0.45 * h)
    msp.add_circle((ox, oy), r, dxfattribs=layer)
    msp.add_line((ox - 1.6 * r, oy), (ox + 1.6 * r, oy), dxfattribs=layer)
    msp.add_line((ox, oy - 1.6 * r), (ox, oy + 1.6 * r), dxfattribs=layer)
    for length, (du, dw) in ((x_len, (1.0, 0.0)), (y_len, (0.0, 1.0))):
        if length <= 0.0:
            continue
        tip = np.array(at(du * length, dw * length))
        unit = (tip - np.array((ox, oy))) / np.hypot(*(tip - np.array((ox, oy))))
        normal = np.array((-unit[1], unit[0]))
        back = min(0.45 * length * v.scale, 0.9 * h)
        base = tip - back * unit
        msp.add_line((ox, oy), tuple(tip), dxfattribs=layer)
        msp.add_solid(
            [tuple(tip), tuple(base + 0.35 * back * normal), tuple(base - 0.35 * back * normal)],
            dxfattribs=layer,
        )
    if texts is None:
        lift = 0.5 * h / v.scale
        texts = [
            ("+x", (0.65 * x_len, lift), "BOTTOM_CENTER"),
            ("+y", (0.0, y_len + lift), "BOTTOM_CENTER"),
            (f"{o.name} (0, 0)", (0.0, -(r + 0.3 * h) / v.scale), "TOP_CENTER"),
        ]
    swap = {"LEFT": "RIGHT", "RIGHT": "LEFT"}
    for text, (u, w), align in texts:
        if o.x_sign < 0:
            vertical, _, horizontal = align.partition("_")
            align = f"{vertical}_{swap.get(horizontal, horizontal)}"
        sheet_text(msp, text, at(u, w), h, align, "MARK_ORIGIN")


def draw_origins(msp, part: str, views: list[SheetView], origins: tuple[TableOrigin, ...]):
    for v in views:
        enlarged = v is views[-1]
        for o in origins:
            if part == "bush" and enlarged:
                # The gap labels stop 1.4 mm short of the flat: the strip next to it is free.
                texts = [
                    ("+x", (-0.45, 0.12), "BOTTOM_CENTER"),
                    ("+y", (-0.12, 1.75), "MIDDLE_RIGHT"),
                    (o.name, (-0.45, -0.15), "TOP_CENTER"),
                ]
                origin_mark(msp, v, o, 0.45, 1.8, 1.1, texts)
            elif part == "bush":
                origin_mark(msp, v, o, 0.0, 0.0, 1.2, [(o.name, (-0.9, 0.0), "MIDDLE_RIGHT")])
            elif part == "roller":
                size = 3.0 if enlarged else 5.0
                origin_mark(msp, v, o, size, size, 1.6 if enlarged else 1.2)
            else:
                origin_mark(msp, v, o, 2.0, 2.4 if enlarged else 3.0, 1.4 if enlarged else 1.2)


def notes_block(msp, bp: Blueprint, lines: list[str]) -> None:
    x0, y0 = bp.notes_at
    for i, line in enumerate(lines):
        sheet_text(msp, line, (x0, y0 - 1.6 * NOTE_TEXT * i), NOTE_TEXT)


def bush_on_sheet(msp, v: SheetView, markers: list[Marker], b: SwingBush, top: float, h: float):
    flat = b.flat_offset_m * 1e3
    radius = b.piece_outer_radius_m * 1e3
    for mk in markers:
        side = 1.0 if mk.x_mm > 0 else -1.0
        if mk.surface == "평면":  # in the gap between the two pieces
            at = v.at(side * (flat - 1.4), mk.y_mm)
            align = "MIDDLE_RIGHT" if side > 0 else "MIDDLE_LEFT"
        else:  # outside the arc
            k = (radius + 0.25) / math.hypot(mk.x_mm, mk.y_mm)
            at = v.at(mk.x_mm * k, mk.y_mm * k)
            align = "MIDDLE_LEFT" if side > 0 else "MIDDLE_RIGHT"
        sheet_text(msp, mk.ident, at, h, align, "MARK_LABEL")
    over = sheet_dim_override(1.3)
    first = max(
        (mk for mk in markers if mk.ident.startswith("BR") and mk.surface == "평면"),
        key=lambda mk: mk.y_mm,
    )
    msp.add_linear_dim(
        base=v.at(first.x_mm, top + 0.5),
        p1=v.at(flat, first.y_mm),
        p2=v.at(first.x_mm, first.y_mm),
        location=v.at(first.x_mm + 1.6, top + 0.5),
        angle=0,
        dimstyle="MK_UM",
        text=f"{SURFACE_UM:.0f} µm",
        override=over,
        dxfattribs={"layer": "MARK_DIM"},
    ).render()
    msp.add_line(v.at(flat - 0.4, top), v.at(flat + 1.2, top), dxfattribs={"layer": "MARK_REF"})
    # Spacing tolerance: two flat marks below the origin (dimension in the free strip beside the
    # flat, clear of OR and of the 700 um dimension) and the two arc marks either side of 0 deg
    # (dimension inside the piece, between the rows).
    right = [mk for mk in markers if mk.ident.startswith("BR")]
    flats = sorted((mk for mk in right if mk.surface == "평면"), key=lambda mk: -mk.y_mm)
    k = 14  # BR15-BR16
    pitch = abs(flats[k].y_mm - flats[k + 1].y_mm) * 1e3
    msp.add_linear_dim(
        base=v.at(flat - 0.6, 0.0),
        p1=v.at(flats[k].x_mm, flats[k].y_mm),
        p2=v.at(flats[k + 1].x_mm, flats[k + 1].y_mm),
        angle=90,
        dimstyle="MK_UM",
        text=spacing_text(pitch),
        override=sheet_dim_override(1.0),
        dxfattribs={"layer": "MARK_DIM"},
    ).render()
    arcs = sorted((mk for mk in right if mk.surface == "곡면"), key=lambda mk: -mk.y_mm)
    mid = min(range(len(arcs) - 1), key=lambda i: abs(arcs[i].y_mm))
    spacing_dim(msp, v, arcs[mid], arcs[mid + 1], 1.3, 1.0)


def roller_on_sheet(msp, v: SheetView, markers: list[Marker], g: RotaryGeometry, h: float):
    groove = g.cutout_radius_m * 1e3
    for mk in markers:
        side = 1.0 if mk.x_mm > 0 else -1.0
        k = (groove + SURFACE_UM * 1e-3 + 0.3) / math.hypot(mk.x_mm, mk.y_mm)
        align = "MIDDLE_LEFT" if side > 0 else "MIDDLE_RIGHT"
        sheet_text(msp, mk.ident, v.at(mk.x_mm * k, mk.y_mm * k), h, align, "MARK_LABEL")
    over = sheet_dim_override(1.3)
    first = markers[0]  # C1: top of the right row
    angle = math.degrees(math.atan2(first.y_mm, first.x_mm))
    msp.add_line(
        v.at(-groove - 1.6, 0.0), v.at(groove + 1.6, 0.0), dxfattribs={"layer": "MARK_REF"}
    )
    msp.add_line(v.at(0.0, 0.0), v.at(first.x_mm, first.y_mm), dxfattribs={"layer": "MARK_REF"})
    msp.add_angular_dim_cra(
        center=v.at(0.0, 0.0),
        radius=v.scale * 4.0,
        start_angle=0.0,
        end_angle=angle,
        distance=0.0,
        text=f"{angle:.0f}°",
        dimstyle="MK_UM",
        override=over,
        dxfattribs={"layer": "MARK_DIM"},
    ).render()
    right = [mk for mk in markers if mk.x_mm > 0]
    spacing_dim(msp, v, right[3], right[4], 3.0, 1.2)  # C4-C5, inside the groove
    # The 0 deg mark: the surface distance as a plain horizontal dimension, text inside the groove.
    mid = min((mk for mk in markers if mk.x_mm > 0), key=lambda mk: abs(mk.y_mm))
    msp.add_linear_dim(
        base=v.at(groove, mid.y_mm - 0.38),
        p1=v.at(groove, mid.y_mm),
        p2=v.at(mid.x_mm, mid.y_mm),
        location=v.at(groove - 1.6, mid.y_mm - 0.38),
        angle=0,
        dimstyle="MK_UM",
        text=f"{SURFACE_UM:.0f} µm",
        override=over,
        dxfattribs={"layer": "MARK_DIM"},
    ).render()


def vane_on_sheet(msp, v: SheetView, markers: list[Marker], g: RotaryGeometry, h: float):
    half = 0.5 * g.vane_width_m * 1e3
    bore = g.cylinder_radius_m * 1e3
    for mk in markers:
        side = 1.0 if mk.x_mm > 0 else -1.0
        align = "MIDDLE_RIGHT" if side > 0 else "MIDDLE_LEFT"
        sheet_text(msp, mk.ident, v.at(mk.x_mm - side * 0.3, mk.y_mm), h, align, "MARK_LABEL")
    msp.add_arc(
        v.at(0.0, 0.0),
        v.scale * bore,
        80.0 + v.rot_deg,
        100.0 + v.rot_deg,
        dxfattribs={"layer": "MARK_REF"},
    )
    # Centre line x = 0 of the table frame (origin O at the tip, drawn by draw_origins).
    tip_y = prescribed_state(g, 0.0).vane_tip_m[1] * 1e3
    msp.add_line(v.at(0.0, tip_y - 0.6), v.at(0.0, bore + 0.4), dxfattribs={"layer": "MARK_ORIGIN"})
    sheet_text(msp, "x = 0", v.at(0.15, bore - 1.2), h, "MIDDLE_LEFT", "MARK_ORIGIN")
    over = sheet_dim_override(1.3)
    v1 = markers[0]
    # Spacing with its tolerance on a middle pair (V13-V15): its long text stays clear of 4450 um.
    va, vb = markers[12], markers[14]
    bottom = min((mk for mk in markers if mk.x_mm > 0), key=lambda mk: mk.y_mm)
    for p1, p2, text in (
        ((0.0, bore), (v1.x_mm, v1.y_mm), f"{v1.along_um:.0f} µm"),
        ((va.x_mm, va.y_mm), (vb.x_mm, vb.y_mm), spacing_text(vb.along_um - va.along_um)),
    ):
        msp.add_linear_dim(
            base=v.at(half + 1.6, 0.0),
            p1=v.at(*p1),
            p2=v.at(*p2),
            angle=90 + v.rot_deg,
            dimstyle="MK_UM",
            text=text,
            override=over,
            dxfattribs={"layer": "MARK_DIM"},
        ).render()
    lowest = min((mk for mk in markers if mk.x_mm < 0), key=lambda mk: mk.y_mm)
    msp.add_linear_dim(
        base=v.at(-half - 1.6, 0.0),
        p1=v.at(0.0, tip_y),
        p2=v.at(lowest.x_mm, lowest.y_mm),
        angle=90 + v.rot_deg,
        dimstyle="MK_UM",
        text=f"{(lowest.y_mm - tip_y) * 1e3:.0f} µm",
        override=over,
        dxfattribs={"layer": "MARK_DIM"},
    ).render()
    msp.add_linear_dim(
        base=v.at(-half - 1.6, 0.0),
        p1=v.at(0.0, bore),
        p2=v.at(-half, bore - FULL_THICKNESS_DEPTH_MM),
        angle=90 + v.rot_deg,
        dimstyle="MK_UM",
        text=f"{FULL_THICKNESS_DEPTH_MM * 1e3:.0f} µm",
        override=over,
        dxfattribs={"layer": "MARK_DIM"},
    ).render()
    msp.add_linear_dim(
        base=v.at(bottom.x_mm, bottom.y_mm - 0.8),
        p1=v.at(half, bottom.y_mm),
        p2=v.at(bottom.x_mm, bottom.y_mm),
        location=v.at(half + 1.3, bottom.y_mm - 0.8),
        angle=v.rot_deg,
        dimstyle="MK_UM",
        text=f"{SURFACE_UM:.0f} µm",
        override=over,
        dxfattribs={"layer": "MARK_DIM"},
    ).render()


def blueprint_notes(part: str, markers: list[Marker], b: SwingBush, g: RotaryGeometry) -> list:
    up, low = SPACING_TOL_UM
    common = [
        f"치수 단위: µm (도면 원래 치수 포함). 빨간 원 = 마커, 지름 {MARK_DIA_MM * 1e3:.0f} ± "
        f"{MARK_DIA_TOL_UM:.0f} µm, 중심점 표시.",
        f"공차 (가장 중요): 같은 줄 이웃 마커 중심 사이 거리 +{up:.0f} / {low:.0f} µm "
        "(간격 치수에 표기, 모든 이웃 간격에 적용).",
        f"마커 절대 위치와 표면에서의 거리: 일반 공차 ±{GENERAL_TOL_UM:.0f} µm, "
        "실측값은 측정 기록표 (marker_measurement_record.xlsx)로 회신.",
        "본 뷰의 마커는 실제 크기 (뷰 축척 그대로).",
    ]
    if part == "bush":
        arc = math.radians(LAYOUT.arc_step_deg) * (b.piece_outer_radius_m * 1e3 - 0.7) * 1e3
        pitch = LAYOUT.flat_from_top_um[1] - LAYOUT.flat_from_top_um[0]
        return [
            *common,
            "BR = 오른쪽 조각, BL = 왼쪽 조각 (좌우 대칭). 조각당 42개, 총 84개.",
            "좌표 원점: 조각마다 평면 (직선 면) 가운데, BR은 OR, BL은 OL. 두 조각의 좌표는 같음.",
            f"평면 마커: 평면에서 {SURFACE_UM:.0f} µm, 위쪽 끝 (점선)에서 "
            f"{LAYOUT.flat_from_top_um[0]:.0f} µm부터 {pitch:.0f} µm 간격.",
            f"곡면 마커: 곡면에서 {SURFACE_UM:.0f} µm, "
            f"중심각 +{LAYOUT.arc_limit_deg:.0f}°부터 -{LAYOUT.arc_limit_deg:.0f}°까지 "
            f"{LAYOUT.arc_step_deg:.0f}° 간격 (호 길이 {arc:.0f} µm).",
            FACE_NOTE_BUSH,
        ]
    if part == "roller":
        groove = g.cutout_radius_m * 1e3
        arc = math.radians(LAYOUT.roller_step_deg) * (groove + 0.7) * 1e3
        return [
            *common,
            "C1-C17 = 오른쪽, C18-C34 = 왼쪽. "
            f"모두 그루브 곡면에서 재료 쪽으로 {SURFACE_UM:.0f} µm.",
            f"그루브 중심각 +{LAYOUT.roller_limit_deg:.0f}°부터 "
            f"-{LAYOUT.roller_limit_deg:.0f}°까지 "
            f"{LAYOUT.roller_step_deg:.0f}° 간격 (호 길이 {arc:.0f} µm).",
            "마킹 면: 측면도의 마킹 가공면 (낮은 부분과 높이 차 2900 µm인 면).",
        ]
    tip = prescribed_state(g, 0.0).vane_tip_m[1] * 1e3
    return [
        *common,
        f"V 홀수 = 오른쪽 (흡입부 구멍 쪽), 짝수 = 왼쪽. 베인 측면에서 {SURFACE_UM:.0f} µm.",
        f"베인 끝 (원점 O)에서 {(min(mk.y_mm for mk in markers) - tip) * 1e3:.0f} µm부터 "
        f"{LAYOUT.vane_from_bore_um[1] - LAYOUT.vane_from_bore_um[0]:.0f} µm 간격으로 "
        f"V27·V28에서 V1·V2까지 {len(markers) // 2}쌍.",
        f"(보어 (점선, 중심선 연장)에서 재면 {LAYOUT.vane_from_bore_um[0]:.0f} µm부터.)",
        FACE_NOTE_CYLINDER[0],
        FACE_NOTE_CYLINDER[1],
    ]


FACE_NOTE_BUSH = "마킹 면: 조각마다 끝면 한쪽, 마킹할 면을 위로 두고 BR은 평면이 왼쪽에 오게."


def spacing_rows(marks: dict) -> list[tuple[str, str, Marker, Marker]]:
    """Neighbouring marks of every row: (part, row name, first, second)."""

    rows = []

    def add(part: str, name: str, row: list[Marker]) -> None:
        rows.extend((part, name, a, c) for a, c in zip(row, row[1:], strict=False))

    for prefix, piece in (("BR", "오른쪽 조각"), ("BL", "왼쪽 조각")):
        piece_marks = [mk for mk in marks["bush"] if mk.ident.startswith(prefix)]
        add("부시", f"{piece} 평면", [mk for mk in piece_marks if mk.surface == "평면"])
        add("부시", f"{piece} 곡면", [mk for mk in piece_marks if mk.surface == "곡면"])
    add("롤러", "오른쪽", [mk for mk in marks["roller"] if mk.x_mm > 0])
    add("롤러", "왼쪽", [mk for mk in marks["roller"] if mk.x_mm < 0])
    add("베인", "오른쪽 (홀수)", [mk for mk in marks["cylinder"] if mk.x_mm > 0])
    add("베인", "왼쪽 (짝수)", [mk for mk in marks["cylinder"] if mk.x_mm < 0])
    return rows


def write_measurement_book(marks: dict, g: RotaryGeometry, b: SwingBush) -> Path:
    """The vendor's measurement record (xlsx): positions, surface distances, diameters, spacings.

    Nominal values are written from the drawings' coordinate tables; deviations and OK / NG come
    from formulas against the tolerance cells on the first sheet, so a changed tolerance or a
    corrected nominal value recalculates the whole book.
    """

    from openpyxl import Workbook
    from openpyxl.formatting.rule import FormulaRule
    from openpyxl.styles import Alignment, Border, Font, PatternFill, Side
    from openpyxl.workbook.properties import CalcProperties

    font = Font(name="Arial", size=10)
    bold = Font(name="Arial", size=10, bold=True)
    title = Font(name="Arial", size=14, bold=True)
    given = Font(name="Arial", size=10, color="0000FF")  # values set by us (tolerances)
    fill_in = PatternFill("solid", fgColor="FFFF00")  # the vendor fills these
    nominal = PatternFill("solid", fgColor="E7E6E6")
    head = PatternFill("solid", fgColor="D9E1F2")
    thin = Side(style="thin", color="999999")
    box = Border(left=thin, right=thin, top=thin, bottom=thin)
    centre = Alignment(horizontal="center", vertical="center", wrap_text=True)
    red = PatternFill("solid", fgColor="FFC7CE")

    wb = Workbook()
    wb.calculation = CalcProperties(fullCalcOnLoad=True)

    # -------------------------------------------------------------- guide and tolerances
    ws = wb.active
    ws.title = "안내"
    ws["A1"] = "마커 위치 측정 기록표 (실물 도면 기준, 방식 2)"
    ws["A1"].font = title
    lines = [
        "노란 칸만 입력해 주십시오. 회색 칸은 도면의 공칭값, 나머지는 자동 계산입니다.",
        "단위는 모두 µm입니다. 좌표 원점과 축은 도면 (marker_blueprint_*.dxf)의 O, OR, OL 표시와 "
        "같습니다.",
        "마커위치 시트: 마커 중심 좌표 (x, y), 마커 중심에서 기준 표면까지의 거리, 마커 지름.",
        "마커간격 시트: 같은 줄 이웃 마커 중심 사이 거리. 직접 잰 값을 넣거나, 비워 두면 "
        "마커위치 시트의 실측 좌표로 계산합니다.",
        "곡면 줄의 간격은 두 마커 중심을 잇는 직선 거리입니다.",
    ]
    for i, text in enumerate(lines, start=3):
        ws.cell(i, 1, text).font = font
    ws["A9"] = "측정 정보"
    ws["A9"].font = bold
    info = ["측정 업체", "측정자", "측정일", "측정 장비", "반복 측정 오차 (µm)"]
    for i, name in enumerate(info, start=10):
        ws.cell(i, 1, name).font = font
        cell = ws.cell(i, 3)
        cell.fill, cell.border, cell.font = fill_in, box, font
    ws["A16"] = "공차 (µm, 도면과 같음)"
    ws["A16"].font = bold
    up, low = SPACING_TOL_UM
    tolerances = [
        ("간격 공차 상한", up, "이웃 마커 중심 사이 거리 - 공칭"),
        ("간격 공차 하한", low, "가장 중요한 공차"),
        ("위치·표면 거리 일반 공차 (±)", GENERAL_TOL_UM, "실측값 회신이 목적, 벗어나면 '확인'"),
        ("마커 공칭 지름", MARK_DIA_MM * 1e3, ""),
        ("마커 지름 공차 (±)", MARK_DIA_TOL_UM, ""),
    ]
    for i, (name, value, note) in enumerate(tolerances, start=17):
        ws.cell(i, 1, name).font = font
        cell = ws.cell(i, 3, value)
        cell.font, cell.border = given, box
        ws.cell(i, 4, note).font = font
    tol_up, tol_low, tol_pos, dia, dia_tol = (f"'안내'!$C${r}" for r in range(17, 22))
    ws["A23"] = "좌표 원점"
    ws["A23"].font = bold
    origins = [
        "부시: 조각마다 평면 (직선 면)의 가운데. 오른쪽 조각 OR, 왼쪽 조각 OL. +x = 평면에서 "
        "재료 쪽, +y = 위쪽 끝 쪽 (두 조각의 공칭 좌표는 같음).",
        "롤러: 그루브 중심 O. +x = 오른쪽 (C1-C17 쪽), +y = 그루브 입구 쪽.",
        "베인: 베인 끝 (튀어나온 끝) 가운데 O. +x = 흡입부 구멍 쪽 (오른쪽), +y = 보어 쪽.",
    ]
    for i, text in enumerate(origins, start=24):
        ws.cell(i, 1, text).font = font
    ws["A28"] = "작성 예시 (마커위치 시트의 한 줄)"
    ws["A28"].font = bold
    example_head = [
        "번호",
        "공칭 x",
        "공칭 y",
        "실측 x",
        "실측 y",
        "Δx",
        "Δy",
        "위치 판정",
        "공칭 표면 거리",
        "실측 표면 거리",
        "Δ표면",
        "실측 지름",
        "지름 판정",
    ]
    example = ["BR1", 700, 5419, 704, 5408, 4, -11, "OK", 700, 697, -3, 262, "OK"]
    for j, (h, value) in enumerate(zip(example_head, example, strict=True), start=1):
        ws.cell(29, j, h).font = bold
        ws.cell(29, j).fill = head
        ws.cell(30, j, value).font = font
        for r in (29, 30):
            ws.cell(r, j).border, ws.cell(r, j).alignment = box, centre
    ws.column_dimensions["A"].width = 30
    ws.column_dimensions["B"].width = 10
    ws.column_dimensions["C"].width = 16
    ws.column_dimensions["D"].width = 36

    # -------------------------------------------------------------- positions
    wp = wb.create_sheet("마커위치")
    wp["A1"] = "마커 중심 좌표, 표면 거리, 지름 (µm)"
    wp["A1"].font = title
    columns = [
        ("부품", 8),
        ("번호", 8),
        ("원점", 6),
        ("기준 표면", 12),
        ("공칭 x", 9),
        ("공칭 y", 9),
        ("실측 x", 9),
        ("실측 y", 9),
        ("Δx", 8),
        ("Δy", 8),
        ("위치 판정", 9),
        ("공칭 표면 거리", 10),
        ("실측 표면 거리", 10),
        ("Δ표면", 8),
        ("실측 지름", 9),
        ("지름 판정", 9),
        ("비고", 24),
    ]
    header_row = 3
    for j, (name, width) in enumerate(columns, start=1):
        cell = wp.cell(header_row, j, name)
        cell.font, cell.fill, cell.border, cell.alignment = bold, head, box, centre
        wp.column_dimensions[cell.column_letter].width = width
    part_name = {"bush": "부시", "roller": "롤러", "cylinder": "베인"}
    where = {}
    r = header_row
    for part in ("bush", "roller", "cylinder"):
        origins_ = table_origins(part, g, b)
        # One piece after the other (BR before BL), as they are measured.
        for mk in sorted(marks[part], key=lambda mk: mk.ident.startswith("BL")):
            r += 1
            o = origin_for(origins_, mk)
            u, w = o.local(mk.x_mm, mk.y_mm)
            where[mk.ident] = r
            values = [part_name[part], mk.ident, o.name, mk.surface, round(u * 1e3), round(w * 1e3)]
            for j, value in enumerate(values, start=1):
                wp.cell(r, j, value)
            wp.cell(r, 9, f'=IF(G{r}="","",G{r}-E{r})')
            wp.cell(r, 10, f'=IF(H{r}="","",H{r}-F{r})')
            wp.cell(
                r,
                11,
                f'=IF(OR(G{r}="",H{r}=""),"",'
                f'IF(AND(ABS(I{r})<={tol_pos},ABS(J{r})<={tol_pos}),"OK","확인"))',
            )
            wp.cell(r, 12, round(mk.surface_um))
            wp.cell(r, 14, f'=IF(M{r}="","",M{r}-L{r})')
            wp.cell(r, 16, f'=IF(O{r}="","",IF(ABS(O{r}-{dia})<={dia_tol},"OK","NG"))')
            for j in range(1, len(columns) + 1):
                cell = wp.cell(r, j)
                cell.font, cell.border = font, box
                cell.alignment = Alignment(horizontal="center")
                if j in (5, 6, 12):
                    cell.fill = nominal
                if j in (7, 8, 13, 15, 17):
                    cell.fill = fill_in
                if j in (9, 10, 14):
                    cell.number_format = "0"
    last_p = r
    wp.freeze_panes = wp.cell(header_row + 1, 3)
    wp.auto_filter.ref = f"A{header_row}:Q{last_p}"
    for col in ("K", "P"):
        wp.conditional_formatting.add(
            f"{col}{header_row + 1}:{col}{last_p}",
            FormulaRule(
                formula=[f'OR({col}{header_row + 1}="NG",{col}{header_row + 1}="확인")'], fill=red
            ),
        )

    # -------------------------------------------------------------- spacings
    wsp = wb.create_sheet("마커간격")
    wsp["A1"] = "같은 줄 이웃 마커 중심 사이 거리 (µm), 공차는 '안내' 시트"
    wsp["A1"].font = title
    wsp["A2"] = "OK 수"
    wsp["C2"] = "NG 수"
    wsp["E2"] = "미측정 수"
    for c in ("A2", "C2", "E2"):
        wsp[c].font = bold
    columns = [
        ("부품", 8),
        ("줄", 16),
        ("마커 1", 8),
        ("마커 2", 8),
        ("공칭 간격", 10),
        ("실측 간격 (직접)", 12),
        ("좌표로 계산", 11),
        ("판정에 쓴 값", 11),
        ("편차", 8),
        ("판정", 8),
        ("비고", 24),
    ]
    header_row = 4
    for j, (name, width) in enumerate(columns, start=1):
        cell = wsp.cell(header_row, j, name)
        cell.font, cell.fill, cell.border, cell.alignment = bold, head, box, centre
        wsp.column_dimensions[cell.column_letter].width = width
    r = header_row
    for part, row_name, a, c in spacing_rows(marks):
        r += 1
        ra, rc = where[a.ident], where[c.ident]
        pos = "'마커위치'!"
        wsp.cell(r, 1, part)
        wsp.cell(r, 2, row_name)
        wsp.cell(r, 3, a.ident)
        wsp.cell(r, 4, c.ident)
        # Design value (straight distance between the centres), not from the rounded coordinates.
        wsp.cell(r, 5, round(math.hypot(c.x_mm - a.x_mm, c.y_mm - a.y_mm) * 1e3, 1))
        wsp.cell(
            r,
            7,
            f'=IF(OR({pos}G{ra}="",{pos}H{ra}="",{pos}G{rc}="",{pos}H{rc}=""),"",'
            f"SQRT(({pos}G{rc}-{pos}G{ra})^2+({pos}H{rc}-{pos}H{ra})^2))",
        )
        wsp.cell(r, 8, f'=IF(F{r}<>"",F{r},G{r})')
        wsp.cell(r, 9, f'=IF(H{r}="","",H{r}-E{r})')
        wsp.cell(r, 10, f'=IF(I{r}="","",IF(AND(I{r}>={tol_low},I{r}<={tol_up}),"OK","NG"))')
        for j in range(1, len(columns) + 1):
            cell = wsp.cell(r, j)
            cell.font, cell.border = font, box
            cell.alignment = Alignment(horizontal="center")
            if j == 5:
                cell.fill = nominal
            if j in (6, 11):
                cell.fill = fill_in
            if j in (5, 7, 8, 9):
                cell.number_format = "0.0"
    last_s = r
    first_s = header_row + 1
    wsp["B2"] = f'=COUNTIF(J{first_s}:J{last_s},"OK")'
    wsp["D2"] = f'=COUNTIF(J{first_s}:J{last_s},"NG")'
    wsp["F2"] = f"=COUNTA(C{first_s}:C{last_s})-B2-D2"
    for c in ("B2", "D2", "F2"):
        wsp[c].font = font
    wsp.freeze_panes = wsp.cell(header_row + 1, 5)
    wsp.auto_filter.ref = f"A{header_row}:K{last_s}"
    wsp.conditional_formatting.add(
        f"J{first_s}:J{last_s}", FormulaRule(formula=[f'J{first_s}="NG"'], fill=red)
    )
    for sheet in (ws, wp, wsp):
        sheet.page_setup.orientation = "landscape"
        sheet.page_setup.fitToWidth = 1
        sheet.page_setup.fitToHeight = 0
        sheet.sheet_properties.pageSetUpPr.fitToPage = True
    path = BLUEPRINT_BOOK
    if path.exists():
        from openpyxl import load_workbook

        if load_workbook(path).properties.lastModifiedBy not in (None, "", "openpyxl"):
            path = path.with_name(path.stem + "_generated.xlsx")
            print("kept the edited workbook; the new one is", path)
    wb.save(path)
    return path


def write_blueprint_quote(marks: dict, g: RotaryGeometry, b: SwingBush) -> Path:
    """Laser quotation request for the marks on the supplied drawings (method 2)."""

    from docx import Document
    from docx.shared import Pt

    words = VENDORS["laser"]
    doc, table, bullets, figure, figure_pair = quote_document()
    bush, roller, vane = marks["bush"], marks["roller"], marks["cylinder"]
    total = len(bush) + len(roller) + len(vane)
    up, low = SPACING_TOL_UM
    tol = f"+{up:.0f} / {low:.0f} µm"
    depth = f"{SURFACE_UM:.0f} µm"
    spacing = {}
    for part, row_name, a, c in spacing_rows(marks):
        spacing.setdefault((part, row_name.split()[-1]), []).append(
            math.hypot(c.x_mm - a.x_mm, c.y_mm - a.y_mm) * 1e3
        )

    def nominal(part: str, row: str) -> str:
        values = spacing[(part, row)]
        return f"{np.mean(values):.0f} µm"

    title = words["title"].replace(" (초안)", "") + " (실물 도면 기준, 초안)"
    doc.add_paragraph(title, style="Title")
    doc.add_paragraph(METHODS[1].name).runs[0].bold = True
    table(
        [["요청처", "", "업체명", ""], ["담당자 / 연락처", "", "납기 희망일", ""]],
        [32, 53, 32, 53],
        header=False,
    )

    doc.add_heading("1. 요청 내용", level=1)
    doc.add_paragraph(
        f"지급품 끝면에 {words['process']}으로 원형 마커 총 {total}개를 새기는 가공의 견적을 "
        "요청합니다. 마커 위치는 당사 부품 도면 위에 그린 첨부 도면 "
        "(Drawing Exchange Format (DXF), 치수 단위 µm)을 따릅니다."
    )
    table(
        [
            [
                "품목 (수량)",
                "마커 수",
                "좌표 원점",
                "표면에서 들어간 거리",
                "이웃 마커 간격 (공칭)",
            ],
            [
                "스윙 부시 조각 (좌우 1조)\n재질: SKH51",
                f"조각당 {len(bush) // 2}개, 총 {len(bush)}개",
                "조각마다 평면 가운데 (OR, OL)",
                f"평면·곡면에서 {depth}",
                f"평면 {nominal('부시', '평면')}, 곡면 {nominal('부시', '곡면')} (직선 거리)",
            ],
            [
                "롤러 (1개)\n재질: SKD 11",
                f"좌우 각 {len(roller) // 2}개, 총 {len(roller)}개",
                "그루브 중심 (O)",
                f"그루브 곡면에서 {depth}",
                f"{nominal('롤러', '오른쪽')} (직선 거리)",
            ],
            [
                "실린더 베인 끝면 (1개)\n재질: STS440C",
                f"측면당 {len(vane) // 2}개, 총 {len(vane)}개",
                "베인 끝 가운데 (O)",
                f"베인 측면에서 {depth}",
                nominal("베인", "(홀수)"),
            ],
        ],
        [34, 28, 34, 34, 40],
    )
    doc.add_paragraph(
        "각 마커의 공칭 좌표는 도면의 좌표표와 측정 기록표 (marker_measurement_record.xlsx)에 "
        "있습니다. 원점과 +x, +y 방향은 도면에 표시했습니다."
    ).runs[0].font.size = Pt(9)

    doc.add_heading("2. 요구 사항", level=1)
    table(
        [
            ["항목", "요구 사항"],
            [
                "마커",
                f"속이 찬 원 Ø{MARK_DIA_MM * 1e3:.0f} ± {MARK_DIA_TOL_UM:.0f} µm. "
                f"{words['relief']} (가능 수준 회신)",
            ],
            [
                "마커 사이 거리 (가장 중요)",
                f"같은 줄 이웃 마커 중심 사이 거리: 공칭값 {tol}. 모든 이웃 간격에 적용하며 도면의 "
                "간격 치수에 표기했습니다. 공칭값보다 길어지면 안 됩니다. 어려우면 가능한 공차를 "
                "회신해 주십시오.",
            ],
            [
                "절대 위치와 표면 거리",
                f"일반 공차 ±{GENERAL_TOL_UM:.0f} µm. 가공 후 모든 마커의 중심 좌표와 "
                "기준 표면까지의 거리를 실측하여 측정 기록표로 회신해 주십시오. "
                "당사는 이 실측값을 씁니다.",
            ],
            [
                "금지·공정",
                "부품당 도면에 지정한 끝면 한쪽만 마킹. 습동면, 모따기, 모서리 R 금지, 마커 "
                "가장자리는 모따기 시작선에서 100 µm 이상 이격. "
                "롤러 크랭크 쪽 채널 (낮은 부분) 안쪽 "
                "금지. 마킹이 최종 공정이며 습동면 클램핑 금지.",
            ],
            [
                "사전 시편",
                f"같은 재질 시편에 마커 3개 이상을 새겨 사진과 {words['measured']}, 이웃 간격 "
                "측정값을 먼저 회신",
            ],
            [
                "측정 회신",
                "marker_measurement_record.xlsx의 노란 칸: 마커 중심 좌표, 표면 거리, 지름, "
                "이웃 마커 간격 (직접 잰 값이 없으면 좌표로 자동 계산), 측정 장비와 반복 오차",
            ],
            ["납품 자료", f"측정 기록표, 마커 {words['measured']} 측정값, 확대 사진"],
            ["견적 구분", "가공비와 측정비를 나누고, 부품 수·마커 수에 따른 단가도 함께 회신"],
            [
                "첨부",
                "marker_blueprint_bush.dxf, marker_blueprint_roller.dxf, "
                "marker_blueprint_cylinder.dxf (실물 부품 도면 위 마커, 치수 µm), "
                "marker_measurement_record.xlsx",
            ],
        ],
        [36, 134],
        label_col=True,
    )

    heading = doc.add_heading("3. 마커가 필요한 이유와 간격 공차", level=1)
    heading.paragraph_format.page_break_before = True
    doc.add_paragraph(
        "운전 중 간극은 수 µm에서 수십 µm라 영상에서 표면을 찾아 직접 잴 수 없습니다. 끝면의 "
        "마커를 촬영한 뒤 간극 h = A − (B + C)로 구합니다. A는 서로 다른 부품의 마커 사이 "
        "거리로 당사가 운전 영상에서 재고, B와 C는 마커 중심에서 자기 표면까지의 거리로 "
        "가공 후 실측값이 필요합니다."
    )
    doc.add_paragraph(
        "부시는 롤러에 대해 ±10.37° 돌고 베인을 따라 ±4.5 mm 움직입니다. 간극 오차를 "
        f"{ALLOWED_GEOMETRIC_ERROR_UM:.0f} µm 이내로 두려면 마커가 표면을 따라 약 ±92 µm 안에서 "
        "마주 봐야 하므로, 부품마다 이웃 간격을 다르게 잡아 어느 크랭크각에서든 그런 쌍이 "
        "있게 했습니다. 그래서 같은 줄 이웃 마커 사이 거리가 가장 중요합니다."
    )
    doc.add_paragraph(
        f"이웃 간격이 모두 공칭값에서 {tol} 안에 있으면 (모두 -20 µm인 경우와 무작위인 경우), "
        f"모든 크랭크각에서 간극 오차 {ALLOWED_GEOMETRIC_ERROR_UM:.0f} µm 이내의 쌍이 남는 것을 "
        "당사 계산으로 확인했습니다 (최대 2.7 µm). 절대 위치와 표면 거리는 실측값을 쓰므로 "
        "일반 공차로 충분합니다."
    )
    method2 = OUT_BASE / METHODS[1].folder
    figure_pair(
        method2 / "explain_curved.png",
        method2 / "explain_flat.png",
        78,
        "그림 1. 곡면(왼쪽)과 평면(오른쪽)의 A, B, C (개략도, 간극 과장)",
    )

    doc.add_heading("4. 마커 위치 (첨부 도면의 확대도)", level=1)
    figure(
        BLUEPRINT_DIR / "preview_blueprint_bush_A.png",
        120,
        "그림 2. 부시 (marker_blueprint_bush.dxf, 확대도 A). 원점 OR, OL = 각 조각 평면 가운데",
    )
    para = doc.add_paragraph()
    para.paragraph_format.page_break_before = True
    para.paragraph_format.space_after = Pt(0)
    figure(
        BLUEPRINT_DIR / "preview_blueprint_roller_A.png",
        140,
        "그림 3. 롤러 (marker_blueprint_roller.dxf, 확대도 A). 원점 O = 그루브 중심",
    )
    figure(
        BLUEPRINT_DIR / "preview_blueprint_cylinder_A.png",
        62,
        "그림 4. 베인 (marker_blueprint_cylinder.dxf, 확대도 A). 원점 O = 베인 끝 가운데",
    )
    path = BLUEPRINT_QUOTE
    # The user edits this file in Word: never overwrite those edits with a fresh one.
    if path.exists() and Document(path).core_properties.last_modified_by not in ("", "python-docx"):
        path = path.with_name(path.stem + "_generated.docx")
        print("kept the hand-edited quote; the new one is", path)
    doc.save(path)
    return path


def blueprint_drawings(ezdxf, g: RotaryGeometry, b: SwingBush) -> dict:
    """The method 2 marks on the supplied drawings, checked against the real drawn edges."""

    apply_layout(METHODS[1])
    bush, top = bush_markers(g, b)
    marks = {"bush": bush, "roller": roller_markers(g), "cylinder": vane_markers(g)}
    headers = {
        "bush": [
            "마커 중심 좌표 (µm). 원점 OR, OL = 각 조각 평면 (직선 면)의 가운데.",
            "+x = 평면에서 재료 쪽, +y = 위쪽 끝 쪽. BR은 OR, BL은 OL에서 잼.",
        ],
        "roller": ["마커 중심 좌표 (µm). 원점 O = 그루브 중심, +y = 그루브 입구 쪽."],
        "cylinder": [
            "마커 중심 좌표 (µm). 원점 O = 베인 끝 (튀어나온 끝) 가운데.",
            "+x = 흡입부 구멍 쪽 (오른쪽), +y = 보어 쪽.",
        ],
    }
    allowed = MIN_CENTRE_INSET_MM - CHAMFER_NOMINAL_MM  # the inner line is the 0.1 mm edge fillet
    report = {}
    for bp in BLUEPRINTS:
        doc = ezdxf.readfile(BLUEPRINT_SOURCE / bp.source)
        # The CAD export already carries an empty MLINESTYLE; only new errors stop the run.
        known = {(e.code, e.message) for e in doc.audit().errors}
        markers = marks[bp.part]
        views = [snap_view(doc, v, bp.anchor) for v in bp.views]
        segments = sheet_segments(doc)
        seen = {v.name: clearance_on_view(segments, v, markers) for v in views}
        worst = {}
        for name, per_mark in seen.items():
            ident = min(per_mark, key=per_mark.get)
            worst[name] = {"min_clearance_mm": round(per_mark[ident], 4), "mark": ident}
            if per_mark[ident] < allowed:
                raise ValueError(f"{bp.part} {name}: {ident} {per_mark[ident]:.3f} mm to an edge")
        spread = max(
            abs(seen[views[0].name][k] - seen[views[-1].name][k]) for k in seen[views[0].name]
        )
        if spread > 0.01:
            raise ValueError(f"{bp.part}: views disagree by {spread:.3f} mm")
        blueprint_setup(doc)
        converted = dimensions_in_um(doc)
        msp = doc.modelspace()
        for v in views:
            for mk in markers:
                centre = v.at(mk.x_mm, mk.y_mm)
                msp.add_circle(centre, 0.5 * MARK_DIA_MM * v.scale, dxfattribs={"layer": "MARKER"})
                msp.add_point(centre, dxfattribs={"layer": "MARKER"})
        origins = table_origins(bp.part, g, b)
        draw_origins(msp, bp.part, views, origins)
        detail = views[-1]
        if bp.part == "bush":
            bush_on_sheet(msp, detail, markers, b, top, bp.label_text)
        elif bp.part == "roller":
            roller_on_sheet(msp, detail, markers, g, bp.label_text)
        else:
            vane_on_sheet(msp, detail, markers, g, bp.label_text)
        notes_block(msp, bp, blueprint_notes(bp.part, markers, b, g))
        rows = table_rows(markers, origins)
        coordinate_table(msp, rows, bp, headers[bp.part])
        new = [e.message for e in doc.audit().errors if (e.code, e.message) not in known]
        if new:
            raise RuntimeError(f"{bp.part}: DXF audit errors {new}")
        doc.saveas(BLUEPRINT_DIR / f"marker_blueprint_{bp.part}.dxf")
        preview(doc, BLUEPRINT_DIR / f"preview_blueprint_{bp.part}.png", 16.5, (0, 420, 0, 297))
        points = [(mk.x_mm, mk.y_mm) for mk in markers] + [(o.x_mm, o.y_mm) for o in origins]
        xy = np.array([detail.at(*p) for p in points])
        lo, hi = xy.min(axis=0) - 4.0 * detail.scale, xy.max(axis=0) + 4.0 * detail.scale
        preview(
            doc,
            BLUEPRINT_DIR / f"preview_blueprint_{bp.part}_A.png",
            10.0,
            (lo[0], hi[0], lo[1], hi[1]),
        )
        report[bp.part] = {
            "source": bp.source,
            "views": {
                v.name: {"origin_mm": [round(c, 4) for c in v.origin], "scale": v.scale}
                for v in views
            },
            "clearance_to_drawn_edge": worst,
            "required_mm": round(allowed, 3),
            "view_disagreement_mm": round(spread, 5),
            "dimensions_um": converted,
            "table_origins_body_mm": {
                o.name: [round(o.x_mm, 4), round(o.y_mm, 4)] for o in origins
            },
            "table_um": rows,
            "marks": len(markers),
        }
    book = write_measurement_book(marks, g, b)
    quote = write_blueprint_quote(marks, g, b)
    report["files"] = [str(book.relative_to(OUT_BASE)), str(quote.relative_to(OUT_BASE))]
    (BLUEPRINT_DIR / "blueprint_check.json").write_text(
        json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    return report


# ---------------------------------------------------------------- cylinder drawing v2 (2026-11-27)
#
# The user's revised cylinder sheet (source/Cylinde_marking_v2.dxf): front view 1:1, detail B 3:1
# and section A-A through the vane, with the measured vane width and thickness on the dimensions.
# The CAD export turned every view 0.1 deg counter-clockwise on the sheet (the vane flanks lean
# 37 um over their 21 mm in the front view); left out, the marks at the bore end would sit up to
# 60 um beside the drawn vane, so the views carry the angle. Written next to the first version,
# which stays as it was.

CYL_V2 = Blueprint(
    part="cylinder",
    source="Cylinde_marking_v2.dxf",
    views=(
        SheetView("main", (83.1403, 199.3146), 1.0, 0.1),
        SheetView("B", (231.3343, 110.2259), 3.0, 0.1),
    ),
    anchor=(-2.5, 15.0, 1.4),  # vane tip corner, inner (edge fillet) line
    notes_at=(25.0, 106.0),
    table_at=(25.0, 66.0),
    table_columns=3,
    column_width=36.0,
    label_text=1.4,
)
CYL_V2_SECTION_FACE = ((325.7558, 213.2795), (325.7142, 240.9794))  # right face of A-A, sheet mm
CYL_V2_SECTION_CENTRE_Y = 199.678  # centre mark of A-A (cylinder axis)
# The sheet's own dimensions, rewritten in micrometres with the tolerance and measured value kept.
CYL_V2_DIMS = {
    8.0: ("7.998", "8000 µm (+0 / -5 µm)\\P실측값 7998 µm"),
    21.0: ("20.998", "21000 ± 2 µm\\P실측값 20998 µm"),
}
CYL_V2_FACE_NOTE = (
    "마킹 면: 정면도에 보이는 면 = A-A 단면도의 오른쪽 면 (링 홈이 있는 면, 화살표).",
    "정면도에서 흡입 구멍이 오른쪽 위에 보이는 방향. 압축기에서는 하부, 메인 베어링 반대쪽.",
)


def check_mirror_anchor(doc, view: SheetView, anchor: tuple[float, float, float]) -> float:
    """Miss (part mm) of the mirrored anchor arc: checks the view angle across the vane."""

    cx, cy, radius = anchor
    want = np.array(view.at(-cx, cy))
    miss = min(
        float(np.hypot(e.dxf.center.x - want[0], e.dxf.center.y - want[1]))
        for e in doc.modelspace().query("ARC CIRCLE")
        if abs(e.dxf.radius - view.scale * radius) < 0.01 * view.scale
    )
    return miss / view.scale


def cylinder_v2_dimensions(doc) -> list[str]:
    written = []
    for dim in doc.modelspace().query("DIMENSION"):
        size = round(dim.get_measurement() * (dim.override().get("dimlfac", 1.0) or 1.0), 3)
        measured, text = CYL_V2_DIMS[size]
        if measured not in dim.dxf.text:
            raise ValueError(f"dimension {size} mm: measured {measured} not in {dim.dxf.text!r}")
        dim.dxf.text = text
        over = dim.override()
        over["dimtxsty"] = "KR"  # Hangul in the measured-value line
        over.commit()
        block = dim.get_geometry_block()
        for t in block.query("MTEXT"):
            t.text = text
            t.dxf.width = 0.0
            t.dxf.style = "KR"
        written.append(text.replace("\\P", " / "))
    return written


def section_on_sheet(msp, lo: float, hi: float, label: str, tip: float) -> dict:
    """A-A: arrow to the marking face and the band lo..hi (body y, mm) that carries the marks."""

    (x1, y1), (x2, y2) = CYL_V2_SECTION_FACE
    yc = CYL_V2_SECTION_CENTRE_Y
    x0 = x1 + (x2 - x1) * (yc - y1) / (y2 - y1)
    # Frame of the section: u = out of the marking face (sheet +x), y = cylinder y.
    sec = SheetView("A-A", (x0, yc), 1.0, 0.1)
    u = 1.6
    msp.add_line(sec.at(u, lo), sec.at(u, hi), dxfattribs={"layer": "MARKER"})
    for y in (lo, hi):
        msp.add_line(sec.at(0.3, y), sec.at(u + 0.6, y), dxfattribs={"layer": "MARKER"})
    mid = 0.5 * (lo + hi)
    sheet_text(msp, label, sec.at(u + 1.2, mid + 1.4), 1.8, layer="MARK_LABEL")
    sheet_text(
        msp,
        f"(베인 끝에서 {(lo - tip) * 1e3:.0f}-{(hi - tip) * 1e3:.0f} µm)",
        sec.at(u + 1.2, mid - 1.4),
        1.6,
        layer="MARK_LABEL",
    )
    ya = 37.5
    layer = {"layer": "MARK_ORIGIN"}
    msp.add_line(sec.at(0.15, ya), sec.at(9.0, ya), dxfattribs=layer)
    msp.add_solid(
        [sec.at(0.15, ya), sec.at(1.6, ya + 0.45), sec.at(1.6, ya - 0.45)], dxfattribs=layer
    )
    sheet_text(msp, "마킹 면", sec.at(9.5, ya), 2.0, "MIDDLE_LEFT", "MARK_ORIGIN")
    return {"face_at_axis_sheet_mm": [round(x0, 4), yc], "marks_y_mm": [round(lo, 3), round(hi, 3)]}


def cylinder_v2_drawing(ezdxf, g: RotaryGeometry, b: SwingBush) -> dict:
    """Method 2 vane marks on the revised cylinder sheet; nothing else is rewritten."""

    apply_layout(METHODS[1])
    tip = prescribed_state(g, 0.0).vane_tip_m[1] * 1e3
    bp = CYL_V2
    markers = vane_markers(g)
    doc = ezdxf.readfile(BLUEPRINT_SOURCE / bp.source)
    known = {(e.code, e.message) for e in doc.audit().errors}
    views = [snap_view(doc, v, bp.anchor) for v in bp.views]
    mirror = {v.name: round(check_mirror_anchor(doc, v, bp.anchor), 5) for v in views}
    if max(mirror.values()) > 0.005:
        raise ValueError(f"view angle: mirrored tip fillet misses by {mirror} mm")
    allowed = MIN_CENTRE_INSET_MM - CHAMFER_NOMINAL_MM
    segments = sheet_segments(doc)
    seen = {v.name: clearance_on_view(segments, v, markers) for v in views}
    worst = {}
    for name, per_mark in seen.items():
        ident = min(per_mark, key=per_mark.get)
        worst[name] = {"min_clearance_mm": round(per_mark[ident], 4), "mark": ident}
        if per_mark[ident] < allowed:
            raise ValueError(f"cylinder v2 {name}: {ident} {per_mark[ident]:.3f} mm to an edge")
    spread = max(abs(seen["main"][k] - seen["B"][k]) for k in seen["main"])
    if spread > 0.01:
        raise ValueError(f"cylinder v2: views disagree by {spread:.3f} mm")
    blueprint_setup(doc)
    converted = cylinder_v2_dimensions(doc)
    msp = doc.modelspace()
    for v in views:
        for mk in markers:
            centre = v.at(mk.x_mm, mk.y_mm)
            msp.add_circle(centre, 0.5 * MARK_DIA_MM * v.scale, dxfattribs={"layer": "MARKER"})
            msp.add_point(centre, dxfattribs={"layer": "MARKER"})
    origins = table_origins(bp.part, g, b)
    draw_origins(msp, bp.part, views, origins)
    detail = views[-1]
    vane_on_sheet(msp, detail, markers, g, bp.label_text)
    ys = [mk.y_mm for mk in markers]
    section = section_on_sheet(msp, min(ys), max(ys), "마커 V1-V28", tip)
    notes = blueprint_notes(bp.part, markers, b, g)[:-2] + list(CYL_V2_FACE_NOTE)
    notes_block(msp, bp, notes)
    rows = table_rows(markers, origins)
    coordinate_table(
        msp,
        rows,
        bp,
        [
            "마커 중심 좌표 (µm). 원점 O = 베인 끝 (튀어나온 끝) 가운데.",
            "+x = 흡입부 구멍 쪽 (오른쪽), +y = 보어 쪽.",
        ],
    )
    new = [e.message for e in doc.audit().errors if (e.code, e.message) not in known]
    if new:
        raise RuntimeError(f"cylinder v2: DXF audit errors {new}")
    doc.saveas(BLUEPRINT_DIR / "marker_blueprint_cylinder_v2.dxf")
    preview(doc, BLUEPRINT_DIR / "preview_blueprint_cylinder_v2.png", 16.5, (0, 420, 0, 297))
    points = [(mk.x_mm, mk.y_mm) for mk in markers] + [(o.x_mm, o.y_mm) for o in origins]
    xy = np.array([detail.at(*p) for p in points])
    lo, hi = xy.min(axis=0) - 4.0 * detail.scale, xy.max(axis=0) + 4.0 * detail.scale
    preview(
        doc,
        BLUEPRINT_DIR / "preview_blueprint_cylinder_v2_B.png",
        10.0,
        (lo[0], hi[0], lo[1], hi[1]),
    )
    preview(
        doc,
        BLUEPRINT_DIR / "preview_blueprint_cylinder_v2_section.png",
        8.0,
        (295.0, 360.0, 120.0, 280.0),
    )
    report = {
        "source": bp.source,
        "views": {
            v.name: {
                "origin_mm": [round(c, 4) for c in v.origin],
                "scale": v.scale,
                "rot_deg": v.rot_deg,
            }
            for v in views
        },
        "mirrored_anchor_miss_mm": mirror,
        "clearance_to_drawn_edge": worst,
        "required_mm": round(allowed, 3),
        "view_disagreement_mm": round(spread, 5),
        "dimensions_um": converted,
        "section_A-A": section,
        "table_um": rows,
        "marks": len(markers),
    }
    (BLUEPRINT_DIR / "blueprint_check_cylinder_v2.json").write_text(
        json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    return report


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lib", help="extra folder holding ezdxf, python-docx and shapely")
    parser.add_argument(
        "--blueprint",
        action="store_true",
        help="only put the method 2 marks on the supplied drawings (BLUEPRINT_SOURCE)",
    )
    parser.add_argument(
        "--cylinder-v2",
        action="store_true",
        help="only put the vane marks on the revised cylinder sheet (Cylinde_marking_v2.dxf)",
    )
    args = parser.parse_args()
    if args.lib:
        sys.path.append(args.lib)
    import ezdxf

    g = RotaryGeometry.default()
    b = SwingBush()
    if args.cylinder_v2:
        print(json.dumps(cylinder_v2_drawing(ezdxf, g, b), ensure_ascii=False, indent=1))
        return
    if args.blueprint:
        report = blueprint_drawings(ezdxf, g, b)
        print(json.dumps(report, indent=1))
        return
    for layout in METHODS:
        apply_layout(layout)
        OUT.mkdir(parents=True, exist_ok=True)
        bush, top = bush_markers(g, b)
        roller = roller_markers(g)
        vane = vane_markers(g)
        markers = [*bush, *roller, *vane]
        shapes = outlines(g, b)
        report = check(markers, shapes, g)
        coverage = None if layout.profile_method else coverage_of_pairs(markers, g)
        write_tables(markers, report, coverage)
        explain_figures(layout)
        overview_figures(markers, shapes)

        docs = {
            "bush": (bush_dxf(ezdxf, bush, shapes, g, b, top), 8.0, (-12.5, 14.2, -10.3, 8.6)),
            "roller": (roller_dxf(ezdxf, roller, shapes, g), 8.0, (-14.5, 18.0, -9.5, 13.5)),
            "vane": (vane_dxf(ezdxf, vane, shapes, g), 6.0, (-13.5, 16.0, 8.2, 39.5)),
            "cylinder": (cylinder_dxf(ezdxf, vane, shapes, g), 8.0, (-47.5, 47.5, -51.5, 45.0)),
        }
        for name, (doc, size, extent) in docs.items():
            audit = doc.audit()
            if audit.has_errors:
                raise RuntimeError(f"{name}: DXF audit errors {audit.errors}")
            doc.saveas(OUT / f"marker_layout_{name}.dxf")
            black_dimension_text(doc)
            preview(doc, OUT / f"preview_{name}.png", size, extent)
        for vendor in VENDORS:
            path = write_quote(markers, layout, vendor)
        print(layout.folder, len(markers), "marks", json.dumps(coverage, ensure_ascii=False))
        print("wrote", path)


if __name__ == "__main__":
    main()
