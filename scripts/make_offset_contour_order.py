"""Method 4: a laser contour line 1000 um inside the outline of the vane and of each bush piece.

The outline is the outer edge of the part, chamfer included (the outer of the two drawn lines). The
contour is its inward offset by 1000 um, so its distance to the edge in a microscope or rig image is
a length reference along the whole outline instead of at a few dots (methods 1, 2) or along two
lines (method 3).

- Vane (revised cylinder sheet, source/Cylinde_marking_v2.dxf): flanks x = +-4000 um, tip corners
  R1500 um, straight flank up to 22504 um from the tip, then a R2000 um fillet into the bore. The
  contour is a U: x = +-3000 um up to the end of the straight flank, tip line 1000 um from the tip,
  corners R500 um (the true offset of R1500).
- Bush (the user's "Bush _ original case_Ver2.dxf", same views as source/bush_blueprint.dxf, with
  measured sizes): flat x = +-3992 um, arc R7970 um about the bush centre, corners R500 um.
  The offset of a convex R500 corner by 1000 um is a sharp corner, so each piece gets a closed
  D: flat line at 1000 um and arc R6970 um, meeting at a point.
- Roller (the user's marker_layout_roller_v2.dxf, same views as source/roller_blueprint.dxf):
  groove wall R8000 um (edge line R8100, C0.1), crank-side channel step at y = -6697 um from the
  groove centre
  (edge line 200 um above it). Each side gets only the curved part (user, 2026-11-27): an arc
  R9000 um from the end of the groove wall at the chamber-side opening (where the R1000 edge round
  starts; its offset is a point) down to 1000 um above the step. No straight line along the step.

Requirements (user, 2026-11-27): only the 1000 um gap from line centre to the outline, within
+-3 um along the whole contour, and a line width of at least 30 um. Only the drawings, previews and
offset_contour_check.json are written; the user writes the quote and the measurement record.

Run:  PYTHONPATH=src python scripts/make_offset_contour_order.py
"""

from __future__ import annotations

import dataclasses
import json
import math
import re
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import make_marker_order as mo  # noqa: E402
import make_vane_lines_order as vl  # noqa: E402

from mochi.common.geometry import RotaryGeometry, SwingBush, prescribed_state  # noqa: E402

OUT = mo.OUT_BASE / "method4_offset_contour"
OFFSET_MM = 1.0
GAP_TOL_UM = 3.0  # line centre to outline, along the whole contour (user, 2026-11-27)
LINE_WIDTH_MIN_UM = 30.0
CHAMFER_MM = 0.1  # outer to inner drawn line: vane, bush, roller groove
# Outline as drawn (body frame, mm), read off the sheets and checked against them below.
VANE_HALF, VANE_CORNER, VANE_FLANK_TOP = 4.0, 1.5, 36.0035
BUSH_FLAT, BUSH_RADIUS, BUSH_CORNER = 3.992, 7.97, 0.5
BUSH_SHEET = mo.BLUEPRINT_DIR / "Bush _ original case_Ver2.dxf"
ROLLER_SHEET = mo.BLUEPRINT_DIR / "marker_layout_roller_v2.dxf"
GROOVE_R = 8.0  # groove wall; edge line R8.1
GROOVE_END_DEG = math.degrees(math.atan2(5.3489, 5.9489))  # wall meets the R1.0 chamber-side round
STEP_Y, STEP_EDGE_MM = -6.6966, 0.2  # crank-side channel step (both sides), its edge line
ROLLER = mo.Blueprint(
    part="roller",
    source=ROLLER_SHEET.name,
    views=(
        mo.SheetView("main", (78.0517, 240.1515), 1.0),
        mo.SheetView("A", (241.9122, 221.9466), 4.0),
    ),
    anchor=(0.0, 0.0, GROOVE_R),
    notes_at=(165.0, 145.0),
    table_at=(165.0, 112.0),
    table_columns=2,
    column_width=40.0,
    label_text=1.3,
)


# A path is a list of ("line", p0, p1) and ("arc", centre, radius, start_deg, end_deg), CCW.
def vane_path(tip: float) -> list:
    h, rc = VANE_HALF - OFFSET_MM, VANE_CORNER - OFFSET_MM
    cy = tip + VANE_CORNER
    xc = VANE_HALF - VANE_CORNER
    return [
        ("line", (-h, VANE_FLANK_TOP), (-h, cy)),
        ("arc", (-xc, cy), rc, 180.0, 270.0),
        ("line", (-xc, cy - rc), (xc, cy - rc)),
        ("arc", (xc, cy), rc, 270.0, 360.0),
        ("line", (h, cy), (h, VANE_FLANK_TOP)),
    ]


def bush_path(side: float) -> tuple[list, tuple[float, float]]:
    x = BUSH_FLAT + OFFSET_MM
    r = BUSH_RADIUS - OFFSET_MM
    y = math.sqrt(r * r - x * x)
    half = math.degrees(math.atan2(y, x))
    if side > 0:
        arc = ("arc", (0.0, 0.0), r, -half, half)
    else:
        arc = ("arc", (0.0, 0.0), r, 180.0 - half, 180.0 + half)
    return [("line", (side * x, -y), (side * x, y)), arc], (x, y)


def roller_path(side: float) -> list:
    ys = STEP_Y + OFFSET_MM
    r = GROOVE_R + OFFSET_MM
    xk = math.sqrt(r * r - ys * ys)
    low = math.degrees(math.atan2(ys, xk))
    if side > 0:
        return [("arc", (0.0, 0.0), r, low, GROOVE_END_DEG)]
    return [("arc", (0.0, 0.0), r, 180.0 - GROOVE_END_DEG, 180.0 - low)]


def seg_samples(seg, step: float = 0.02) -> tuple[np.ndarray, np.ndarray]:
    """Points along one segment and their distance (mm) from the nearer end."""

    if seg[0] == "line":
        a, c = np.array(seg[1]), np.array(seg[2])
        length = float(np.hypot(*(c - a)))
        t = np.linspace(0.0, 1.0, max(2, int(length / step) + 1))
        pts = a + t[:, None] * (c - a)
    else:
        _, cen, r, a0, a1 = seg
        length = math.radians(a1 - a0) * r
        t = np.linspace(0.0, 1.0, max(2, int(length / step) + 1))
        ang = np.radians(a0 + t * (a1 - a0))
        pts = np.stack([cen[0] + r * np.cos(ang), cen[1] + r * np.sin(ang)], axis=1)
    return pts, np.minimum(t, 1.0 - t) * length


def samples(path: list, step: float = 0.02) -> np.ndarray:
    return np.concatenate([seg_samples(seg, step)[0] for seg in path])


def clearance(segments: np.ndarray, v: mo.SheetView, pts: np.ndarray) -> np.ndarray:
    marks = [vl._Pt(str(i), x, y) for i, (x, y) in enumerate(pts)]
    seen = mo.clearance_on_view(segments, v, marks)
    return np.array([seen[str(i)] for i in range(len(pts))])


def draw(msp, v: mo.SheetView, path: list) -> None:
    attr = {"layer": "MARKER", "lineweight": 35}
    for seg in path:
        if seg[0] == "line":
            msp.add_line(v.at(*seg[1]), v.at(*seg[2]), dxfattribs=attr)
        else:
            _, cen, r, a0, a1 = seg
            msp.add_arc(v.at(*cen), r * v.scale, a0 + v.rot_deg, a1 + v.rot_deg, dxfattribs=attr)


def check_views(
    doc, views, paths: list, name: str, edge: dict | None = None, floor_mm: float | None = None
) -> dict:
    """Contour against the drawn edges. 1.0 mm from the outline is 1.0 mm less the chamfer from the
    nearest drawn line (the edge line), along every segment away from its ends; nowhere closer.

    ``edge`` maps (path index, segment index) to that segment's chamfer, default CHAMFER_MM;
    ``floor_mm`` lowers the nowhere-closer limit where an end meets an edge with a wider chamfer.
    """

    segments = mo.sheet_segments(doc)
    edge = edge or {}
    out = {}
    for v in views:
        lo_all, hi_all, floor = math.inf, -math.inf, math.inf
        for i, path in enumerate(paths):
            for j, seg in enumerate(path):
                want = OFFSET_MM - edge.get((i, j), CHAMFER_MM)
                floor = min(floor, want)
                pts, from_end = seg_samples(seg)
                d = clearance(segments, v, pts)
                inner = d[from_end > 0.3]
                if np.abs(inner - want).max() > 0.003:
                    raise ValueError(
                        f"{name} {v.name} path {i} segment {j}: {inner.min():.4f}-"
                        f"{inner.max():.4f} mm from the drawn edge, want {want} mm"
                    )
                lo_all, hi_all = min(lo_all, float(d.min())), max(hi_all, float(inner.max()))
        if floor_mm is not None:
            floor = floor_mm
        if lo_all < floor - 0.003:
            raise ValueError(f"{name} {v.name}: contour {lo_all:.4f} mm from a drawn edge")
        out[v.name] = {"min_mm": round(lo_all, 4), "max_mm": round(hi_all, 4)}
    return out


def dims_keep_tolerance(doc) -> list[str]:
    """The sheet's own dimensions in micrometres, keeping the tolerance and the measured value."""

    written = []
    for dim in doc.modelspace().query("DIMENSION"):
        raw = dim.dxf.text
        kind = dim.dxf.dimtype & 7
        if (raw and not raw.strip()) or kind in (2, 5):  # deliberately blank, or an angle
            continue
        size = dim.get_measurement() * (dim.override().get("dimlfac", 1.0) or 1.0)
        text = f"{ {3: 'Ø', 4: 'R'}.get(kind, '') }{size * 1e3:.0f}"
        tol = re.search(r"%%[Pp]\s*([0-9.]+)", raw)
        text += f" ± {float(tol.group(1)) * 1e3:.0f} µm" if tol else " µm"
        seen = re.search(r"([0-9]+\.[0-9]+)\s*mm", raw)
        if seen:
            text += f"\\P실측값 {float(seen.group(1)) * 1e3:.0f} µm"
        dim.dxf.text = text
        over = dim.override()
        over["dimtxsty"] = "KR"
        over.commit()
        for t in dim.get_geometry_block().query("MTEXT"):
            t.text = text
            t.dxf.width = 0.0
            t.dxf.style = "KR"
        written.append(text.replace("\\P", " / "))
    return written


def radius_text(msp, v, centre, radius, angle_deg, text, h):
    """Leader from outside onto an arc: the radius of a contour corner."""

    a = math.radians(angle_deg)
    on = (centre[0] + radius * math.cos(a), centre[1] + radius * math.sin(a))
    far = (centre[0] + (radius + 1.6) * math.cos(a), centre[1] + (radius + 1.6) * math.sin(a))
    msp.add_line(v.at(*on), v.at(*far), dxfattribs={"layer": "MARK_DIM"})
    u = np.array(v.at(*on)) - np.array(v.at(*far))
    u /= np.hypot(*u)
    n = np.array((-u[1], u[0]))
    tip = np.array(v.at(*on))
    base = tip - 0.9 * u
    msp.add_solid(
        [tuple(tip), tuple(base + 0.3 * n), tuple(base - 0.3 * n)], dxfattribs={"layer": "MARK_DIM"}
    )
    align = "MIDDLE_LEFT" if math.cos(a) > 0 else "MIDDLE_RIGHT"
    mo.sheet_text(
        msp, text, v.at(far[0] + 0.15 * math.copysign(1, math.cos(a)), far[1]), h, align, "MARK_DIM"
    )


def common_notes(shape: str) -> list[str]:
    gap = OFFSET_MM * 1e3
    return [
        "치수 단위: µm (도면 원래 치수 포함). 빨간 선 = 레이저 마킹 윤곽선 (4안).",
        f"윤곽선: 모따기를 포함한 바깥 윤곽 (부품 외곽선)에서 안쪽으로 {gap:.0f} µm 떨어진 선.",
        shape,
        "요구 조건 (2개):",
        f"  1. 선 중심과 외곽선 사이 거리 {gap:.0f} ± {GAP_TOL_UM:.0f} µm, 윤곽선 전체에서.",
        f"  2. 선 폭 {LINE_WIDTH_MIN_UM:.0f} µm 이상.",
    ]


def save_previews(doc, name: str, crops: dict) -> None:
    mo.black_dimension_text(doc)
    mo.preview(doc, OUT / f"preview_{name}.png", 16.5, (0, 420, 0, 297))
    for tag, extent in crops.items():
        mo.preview(doc, OUT / f"preview_{name}_{tag}.png", 9.0, extent)


def finish(doc, known, path: Path) -> None:
    new = [e.message for e in doc.audit().errors if (e.code, e.message) not in known]
    if new:
        raise RuntimeError(f"{path.name}: DXF audit errors {new}")
    doc.saveas(path)


def cylinder(ezdxf, g: RotaryGeometry) -> dict:
    bp = dataclasses.replace(mo.CYL_V2, table_columns=2)
    doc = ezdxf.readfile(mo.BLUEPRINT_SOURCE / bp.source)
    known = {(e.code, e.message) for e in doc.audit().errors}
    views = [mo.snap_view(doc, v, bp.anchor) for v in bp.views]
    miss = {w.name: mo.check_mirror_anchor(doc, w, bp.anchor) for w in views}
    if max(miss.values()) > 0.005:
        raise ValueError(f"view angle: mirrored tip fillet misses by {miss} mm")
    tip = prescribed_state(g, 0.0).vane_tip_m[1] * 1e3
    if abs(tip + VANE_CORNER - 15.0) > 1e-6:
        raise ValueError(f"vane tip {tip} mm does not meet the drawn corner centre y = 15 mm")
    path = vane_path(tip)
    seen = check_views(doc, views, [path], "vane")

    mo.blueprint_setup(doc)
    converted = mo.cylinder_v2_dimensions(doc)
    msp = doc.modelspace()
    for v in views:
        draw(msp, v, path)
    origins = (mo.TableOrigin("O", 0.0, tip, 1.0, ""),)
    mo.draw_origins(msp, "cylinder", views, origins)

    v, h = views[-1], bp.label_text
    hx = VANE_HALF - OFFSET_MM
    xc, rc, cy = VANE_HALF - VANE_CORNER, VANE_CORNER - OFFSET_MM, tip + VANE_CORNER
    points = [
        ("P1", (-hx, VANE_FLANK_TOP), (0.25, -0.5), "MIDDLE_LEFT"),
        ("P2", (-hx, cy), (0.25, 0.9), "MIDDLE_LEFT"),
        ("P3", (-xc, cy - rc), (0.6, 0.45), "MIDDLE_LEFT"),
        ("P4", (xc, cy - rc), (-0.6, 0.45), "MIDDLE_RIGHT"),
        ("P5", (hx, cy), (-0.25, 0.9), "MIDDLE_RIGHT"),
        ("P6", (hx, VANE_FLANK_TOP), (-0.25, -0.5), "MIDDLE_RIGHT"),
    ]
    for name, p, (dx, dy), align in points:
        mo.sheet_text(msp, name, v.at(p[0] + dx, p[1] + dy), h, align, "MARK_LABEL")
        for w in views:
            msp.add_circle(w.at(*p), 0.25, dxfattribs={"layer": "MARK_LABEL"})
    y_side = tip + 8.0
    vl.dim(
        msp,
        v,
        (VANE_HALF, y_side),
        (hx, y_side),
        (0.0, y_side),
        0,
        f"{OFFSET_MM * 1e3:.0f} µm",
        location=(VANE_HALF + 1.4, y_side),
    )
    vl.dim(
        msp,
        v,
        (-1.4, tip),
        (-1.4, cy - rc),
        (-1.4, 0.0),
        90,
        f"{OFFSET_MM * 1e3:.0f} µm",
        location=(-VANE_HALF - 0.7, tip + 0.5),
    )
    vl.dim(
        msp,
        v,
        (0.0, tip),
        (hx, VANE_FLANK_TOP),
        (VANE_HALF + 3.4, 0.0),
        90,
        f"{(VANE_FLANK_TOP - tip) * 1e3:.0f} µm",
    )
    radius_text(msp, v, (xc, cy), rc, -20.0, f"R{rc * 1e3:.0f} µm", h)
    section = mo.section_on_sheet(msp, cy - rc, VANE_FLANK_TOP, "윤곽선 (4안)", tip)
    shape = (
        f"베인: U자 (측면에서 {OFFSET_MM * 1e3:.0f} µm, 끝에서 {OFFSET_MM * 1e3:.0f} µm, "
        f"모서리 R{rc * 1e3:.0f} µm), 측면 직선 구간 끝 (P1, P6)에서 끝냄."
    )
    mo.notes_block(msp, bp, common_notes(shape) + list(mo.CYL_V2_FACE_NOTE))
    rows = [(n, round(p[0] * 1e3), round((p[1] - tip) * 1e3)) for n, p, _, _ in points]
    rows += [
        ("C2-3 (R중심)", round(-xc * 1e3), round(VANE_CORNER * 1e3)),
        ("C4-5 (R중심)", round(xc * 1e3), round(VANE_CORNER * 1e3)),
    ]
    mo.coordinate_table(
        msp,
        rows,
        bp,
        [
            "윤곽선 꼭짓점 좌표 (µm). 원점 O = 베인 끝 (튀어나온 끝) 가운데, +x = 흡입부 구멍 쪽.",
            f"P1-P2, P5-P6, P3-P4 직선. P2-P3, P4-P5 원호 R{rc * 1e3:.0f} µm (중심 C).",
        ],
    )
    dxf = OUT / "offset_contour_cylinder_v2.dxf"
    finish(doc, known, dxf)
    lo, hi = v.at(-VANE_HALF - 4.5, tip - 2.0), v.at(VANE_HALF + 5.0, VANE_FLANK_TOP + 2.5)
    save_previews(
        doc,
        "offset_contour_cylinder_v2",
        {
            "B": (lo[0], hi[0], lo[1], hi[1]),
            "section": (295.0, 360.0, 120.0, 280.0),
        },
    )
    return {
        "source": bp.source,
        "drawing": dxf.name,
        "views": {
            w.name: {
                "origin_mm": [round(c, 4) for c in w.origin],
                "scale": w.scale,
                "rot_deg": w.rot_deg,
            }
            for w in views
        },
        "contour_from_edge_line_mm": seen,
        "points_um": rows,
        "dimensions_um": converted,
        "section_A-A": section,
    }


def bush(ezdxf, b: SwingBush) -> dict:
    bp = next(p for p in mo.BLUEPRINTS if p.part == "bush")
    if abs(b.flat_offset_m * 1e3 - BUSH_FLAT) > 0.001:
        raise ValueError(f"bush flat {b.flat_offset_m * 1e3} mm, drawing {BUSH_FLAT} mm")
    bp = dataclasses.replace(bp, source=BUSH_SHEET.name)
    doc = ezdxf.readfile(BUSH_SHEET)
    known = {(e.code, e.message) for e in doc.audit().errors}
    views = [mo.snap_view(doc, v, bp.anchor) for v in bp.views]
    (right, (qx, qy)), (left, _) = bush_path(1.0), bush_path(-1.0)
    seen = check_views(doc, views, [right, left], "bush")

    mo.blueprint_setup(doc)
    converted = dims_keep_tolerance(doc)
    msp = doc.modelspace()
    for v in views:
        draw(msp, v, right)
        draw(msp, v, left)
    origins = (
        mo.TableOrigin("OR", BUSH_FLAT, 0.0, 1.0, "BR"),
        mo.TableOrigin("OL", -BUSH_FLAT, 0.0, -1.0, "BL"),
    )
    mo.draw_origins(msp, "bush", views, origins)

    v, h = views[-1], bp.label_text
    for s in (1.0, -1.0):
        align = "MIDDLE_LEFT" if s > 0 else "MIDDLE_RIGHT"
        mo.sheet_text(msp, "Q1", v.at(s * (qx + 0.15), qy + 0.15), h, align, "MARK_LABEL")
        mo.sheet_text(msp, "Q2", v.at(s * (qx + 0.15), -qy - 0.15), h, align, "MARK_LABEL")
        for w in views:
            for y in (qy, -qy):
                msp.add_circle(w.at(s * qx, y), 0.25, dxfattribs={"layer": "MARK_LABEL"})
    mo.sheet_text(msp, "Z", v.at(0.0, -0.45), h, "TOP_CENTER", "MARK_LABEL")
    msp.add_circle(v.at(0.0, 0.0), 0.25, dxfattribs={"layer": "MARK_LABEL"})
    y_d = -3.0
    vl.dim(
        msp,
        v,
        (BUSH_FLAT, y_d),
        (qx, y_d),
        (0.0, y_d),
        0,
        f"{OFFSET_MM * 1e3:.0f} µm",
        location=(BUSH_FLAT - 1.9, y_d),
    )
    ang = math.radians(20.0)
    r_in = BUSH_RADIUS - OFFSET_MM
    p_out = (BUSH_RADIUS * math.cos(ang), BUSH_RADIUS * math.sin(ang))
    p_in = (r_in * math.cos(ang), r_in * math.sin(ang))
    far = BUSH_RADIUS + 1.3
    vl.dim(
        msp,
        v,
        p_in,
        p_out,
        p_in,
        20.0,
        f"{OFFSET_MM * 1e3:.0f} µm",
        location=(far * math.cos(ang), far * math.sin(ang)),
    )
    radius_text(msp, v, (0.0, 0.0), r_in, -25.0, f"R{r_in * 1e3:.0f} µm (중심 Z)", h)
    shape = (
        "부시: 조각마다 닫힌 D자 (평면에서 1000 µm 직선 + 원호 R"
        f"{r_in * 1e3:.0f} µm), Q1, Q2는 뾰족한 꼭짓점 (R 없음)."
    )
    notes = common_notes(shape) + [
        "두 조각 (BR, BL) 모두 가공. " + mo.FACE_NOTE_BUSH.removeprefix("마킹 면: "),
    ]
    mo.notes_block(msp, bp, notes)
    u = OFFSET_MM * 1e3
    rows = [
        ("Q1", round(u), round(qy * 1e3)),
        ("Q2", round(u), round(-qy * 1e3)),
        ("Z", round(-BUSH_FLAT * 1e3), 0),
    ]
    mo.coordinate_table(
        msp,
        rows,
        dataclasses.replace(bp, table_columns=1),
        [
            "윤곽선 꼭짓점 좌표 (µm). 원점 OR, OL = 각 조각 평면 (직선 면)의 가운데,",
            "+x = 평면에서 재료 쪽, +y = 위쪽. 두 조각 같은 값. Q1-Q2 직선,",
            f"Q1-Q2 원호 = 중심 Z (부시 중심), 반지름 {r_in * 1e3:.0f} µm.",
        ],
    )
    dxf = OUT / "offset_contour_bush.dxf"
    finish(doc, known, dxf)
    lo, hi = (
        v.at(-BUSH_RADIUS - 2.5, -BUSH_RADIUS - 1.0),
        v.at(BUSH_RADIUS + 4.5, BUSH_RADIUS + 1.0),
    )
    save_previews(doc, "offset_contour_bush", {"A": (lo[0], hi[0], lo[1], hi[1])})
    return {
        "source": bp.source,
        "drawing": dxf.name,
        "views": {
            w.name: {"origin_mm": [round(c, 4) for c in w.origin], "scale": w.scale} for w in views
        },
        "contour_from_edge_line_mm": seen,
        "points_um": rows,
        "arc_radius_um": round(r_in * 1e3),
        "dimensions_um": converted,
    }


def roller(ezdxf) -> dict:
    bp = ROLLER
    doc = ezdxf.readfile(ROLLER_SHEET)
    known = {(e.code, e.message) for e in doc.audit().errors}
    views = [mo.snap_view(doc, v, bp.anchor) for v in bp.views]
    right, left = roller_path(1.0), roller_path(-1.0)
    # The arcs end 1000 um above the step outline, 800 um from its 200 um edge line.
    seen = check_views(doc, views, [right, left], "roller", floor_mm=OFFSET_MM - STEP_EDGE_MM)

    mo.blueprint_setup(doc)
    converted = dims_keep_tolerance(doc)
    msp = doc.modelspace()
    for ml in msp.query("MULTILEADER"):  # the groove diameter is a leader note, in mm
        text = ml.context.mtext.default_content if ml.context.mtext else ""
        m = re.fullmatch(r"%%[Cc]([0-9.]+)%%[Pp]([0-9.]+)", text.strip())
        if m:
            ml.context.mtext.default_content = (
                f"%%C{float(m.group(1)) * 1e3:.0f}%%P{float(m.group(2)) * 1e3:.0f} µm"
            )
            converted.append(f"Ø{float(m.group(1)) * 1e3:.0f} ± {float(m.group(2)) * 1e3:.0f} µm")
    for v in views:
        draw(msp, v, right)
        draw(msp, v, left)
    mo.draw_origins(msp, "roller", views, (mo.TableOrigin("O", 0.0, 0.0, 1.0, ""),))

    v, h = views[-1], bp.label_text
    r = GROOVE_R + OFFSET_MM
    ys = STEP_Y + OFFSET_MM
    xk = math.sqrt(r * r - ys * ys)
    mx, my = r * math.cos(math.radians(GROOVE_END_DEG)), r * math.sin(math.radians(GROOVE_END_DEG))
    points = [
        ("U1", (-xk, ys), (-0.25, 0.0), "MIDDLE_RIGHT"),
        ("U2", (-mx, my), (-0.25, 0.0), "MIDDLE_RIGHT"),
        ("U3", (mx, my), (0.25, 0.0), "MIDDLE_LEFT"),
        ("U4", (xk, ys), (0.25, 0.0), "MIDDLE_LEFT"),
    ]
    for name, p, (dx, dy), align in points:
        mo.sheet_text(msp, name, v.at(p[0] + dx, p[1] + dy), h, align, "MARK_LABEL")
        for w in views:
            msp.add_circle(w.at(*p), 0.25, dxfattribs={"layer": "MARK_LABEL"})
    radius_text(msp, v, (0.0, 0.0), r, 15.0, f"R{r * 1e3:.0f} µm (중심 O)", h)
    a = math.radians(200.0)
    vl.dim(
        msp,
        v,
        (GROOVE_R * math.cos(a), GROOVE_R * math.sin(a)),
        (r * math.cos(a), r * math.sin(a)),
        (GROOVE_R * math.cos(a), GROOVE_R * math.sin(a)),
        20.0,
        f"{OFFSET_MM * 1e3:.0f} µm",
        location=(10.6 * math.cos(a), 10.6 * math.sin(a)),
    )
    vl.dim(
        msp,
        v,
        (xk, STEP_Y),
        (xk, ys),
        (xk, 0.0),
        90,
        f"{OFFSET_MM * 1e3:.0f} µm",
        location=(xk + 1.6, -4.6),
    )
    shape = (
        f"롤러: 홈 양쪽 곡면부만, 원호 R{r * 1e3:.0f} µm (중심 O = 홈 중심). 위 끝은 홈 입구 "
        "모서리 R 시작점 (U2, U3), "
        f"아래 끝은 크랭크 쪽 채널 단차에서 {OFFSET_MM * 1e3:.0f} µm 위 (U1, U4)."
    )
    face = "마킹 면: 끝면과 낮은 부분 (크랭크 쪽 채널)의 높이 차이가 2.9 mm인 면 (반대쪽은 3.4 mm)."
    mo.notes_block(msp, bp, common_notes(shape) + [face])
    rows = [(n, round(p[0] * 1e3), round(p[1] * 1e3)) for n, p, _, _ in points]
    mo.coordinate_table(
        msp,
        rows,
        bp,
        [
            "윤곽선 꼭짓점 좌표 (µm). 원점 O = 원형 홈 중심, +y = 홈 입구 쪽.",
            f"U1-U2, U3-U4 원호 R{r * 1e3:.0f} µm (중심 O). 직선 없음.",
        ],
    )
    dxf = OUT / "offset_contour_roller_v2.dxf"
    finish(doc, known, dxf)
    lo, hi = v.at(-21.0, -11.0), v.at(21.0, 10.0)
    save_previews(doc, "offset_contour_roller_v2", {"A": (lo[0], hi[0], lo[1], hi[1])})
    return {
        "source": bp.source,
        "drawing": dxf.name,
        "views": {
            w.name: {"origin_mm": [round(c, 4) for c in w.origin], "scale": w.scale} for w in views
        },
        "contour_from_edge_line_mm": seen,
        "points_um": rows,
        "dimensions_um": converted,
    }


def main() -> None:
    import ezdxf

    OUT.mkdir(parents=True, exist_ok=True)
    report = {
        "offset_um": OFFSET_MM * 1e3,
        "cylinder_vane": cylinder(ezdxf, RotaryGeometry.default()),
        "bush": bush(ezdxf, SwingBush()),
        "roller": roller(ezdxf),
    }
    (OUT / "offset_contour_check.json").write_text(
        json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    print(json.dumps(report, ensure_ascii=False, indent=1))


if __name__ == "__main__":
    main()
