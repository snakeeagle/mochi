"""Method 2 marks (allowed error 3 um) drawn on the user's real-part drawings, as filled black dots.

The user's sheets of the real parts (results/marker_layout_v2/method 2 _ original blueprint/):
  bush      Bush _ original case_Ver2.dxf        (measured sizes; views as source/bush_blueprint.dxf)
  roller    marker_layout_roller_v2.dxf          (views as source/roller_blueprint.dxf)
  cylinder  source/Cylinde_marking_v2.dxf        (vane; front view 1:1, detail B 3:1)
Each mark of method 2 (make_marker_order.METHODS[1], the same positions as
method2_allow3um/marker_coords.csv) is drawn in every view of its sheet as a filled black circle of
diameter 250 um (true scale times the view scale): a CIRCLE outline and a SOLID HATCH, both true-colour
black, on layer MARK_DOT. Nothing else on the sheet is changed. The views are snapped onto a drawn arc
of the part (make_marker_order.snap_view) and every mark is checked against the drawn edges.

    PYTHONPATH=src python scripts/make_marker_real_part.py

Output -> results/marker_layout_v2/method2_allow3um/marker_real_part_{bush,roller,cylinder}.dxf,
preview_real_part_*.png and real_part_check.json (user, 2026-12-01: new names, old files kept).
"""
from __future__ import annotations

import dataclasses
import math
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import make_marker_order as mo  # noqa: E402
import make_offset_contour_order as oc  # noqa: E402
from mochi.common.geometry import RotaryGeometry, SwingBush, prescribed_state  # noqa: E402

OUT = mo.OUT_BASE / "method2_allow3um"
LAYER = "MARK_DOT"
DIM_LAYER, REF_LAYER = "MARK_DIM", "MARK_REF"
# Dot colour: white (user, 2026-12-01: black was hard to see on the CAD screen). The previews are
# drawn on a black background, as the sheet is seen in CAD.
DOT_RGB = (255, 255, 255)
WALL_TOL_MM, PITCH_TOL_MM = 0.001, 0.003  # user, 2026-12-01: wall to mark centre, mark to mark
DIM_LINEWEIGHT = 35  # 0.35 mm (default lines 0.25), dimension and extension lines


def sheets():
    bush = next(p for p in mo.BLUEPRINTS if p.part == "bush")
    return (
        (dataclasses.replace(bush, source=oc.BUSH_SHEET.name), oc.BUSH_SHEET),
        (oc.ROLLER, oc.ROLLER_SHEET),
        (mo.CYL_V2, mo.BLUEPRINT_SOURCE / mo.CYL_V2.source),
    )


def filled_dot(msp, centre, radius, rgb_int) -> None:
    msp.add_circle(centre, radius, dxfattribs={"layer": LAYER, "true_color": rgb_int})
    hatch = msp.add_hatch(dxfattribs={"layer": LAYER, "true_color": rgb_int})
    hatch.set_solid_fill(rgb=DOT_RGB)
    hatch.paths.add_edge_path().add_arc(centre, radius, 0.0, 360.0)


def setup_annotation(doc) -> None:
    if "KR" not in doc.styles:
        doc.styles.add("KR", font="malgun.ttf")
    if "TNR_DIM" not in doc.styles:  # symbols in Times New Roman (the diameter sign rendered half filled)
        doc.styles.add("TNR_DIM", font="times.ttf")
    if "MK_MM" not in doc.dimstyles:
        doc.dimstyles.new("MK_MM").dxf.dimtxsty = "KR"
    style = doc.dimstyles.get("MK_MM")
    style.dxf.dimlwd = DIM_LINEWEIGHT  # dimension lines (1/100 mm); user, 2026-12-01: a little thicker
    style.dxf.dimlwe = DIM_LINEWEIGHT  # extension lines
    for name, color in ((DIM_LAYER, 4), (REF_LAYER, 4)):
        if name not in doc.layers:
            doc.layers.add(name, color=color)
    from ezdxf.tools.standards import linetypes

    for name, desc, pattern in linetypes():
        if name == "CENTER" and name not in doc.linetypes:
            doc.linetypes.add(name, pattern=pattern, description=desc)


def roller_annotations(msp, v, markers, groove_r: float, h: float = 1.3) -> dict:
    """Roller detail view (user, 2026-12-01), every length in mm:
    - wall to mark centre: a radial line from the groove wall to every mark centre (as the old
      method 2 roller sheet), the dimension "0.7 +-0.001" on one of them only (C9, at 0 deg);
    - mark to mark: one aligned dimension of the straight (chord) distance, tolerance +-0.003 (C4-C5);
    - the lowest mark (C17): its x and y from the groove centre O;
    - the mark diameter: one diameter dimension (C12)."""

    over = mo.dim_override(h)
    ref = {"layer": REF_LAYER}
    by = {mk.ident: mk for mk in markers}
    for mk in markers:
        r = math.hypot(mk.x_mm, mk.y_mm)
        wall = (mk.x_mm * groove_r / r, mk.y_mm * groove_r / r)
        msp.add_line(v.at(*wall), v.at(mk.x_mm, mk.y_mm), dxfattribs=ref)
    # O: groove centre
    s = 0.35
    msp.add_line(v.at(-s, 0.0), v.at(s, 0.0), dxfattribs=ref)
    msp.add_line(v.at(0.0, -s), v.at(0.0, s), dxfattribs=ref)
    msp.add_text("O (그루브 중심)", height=h, dxfattribs={"layer": DIM_LAYER, "style": "KR"}).set_placement(
        v.at(0.3, 0.3))
    # wall to centre on C9 (0 deg): plain horizontal dimension, text right of the mark (user, 2026-12-01)
    c9 = by["C9"]
    wall_um = math.hypot(c9.x_mm, c9.y_mm) - groove_r
    msp.add_linear_dim(base=v.at(groove_r, c9.y_mm - 0.45), p1=v.at(groove_r, c9.y_mm), p2=v.at(c9.x_mm, c9.y_mm),
                       location=v.at(c9.x_mm + 1.9, c9.y_mm - 0.45), angle=0, dimstyle="MK_MM",
                       text=f"{wall_um:.1f} ±{WALL_TOL_MM:.3f}", override=over,
                       dxfattribs={"layer": DIM_LAYER}).render()
    # mark to mark, straight distance (C4-C5), offset toward O
    a, c = by["C4"], by["C5"]
    p1, p2 = np.array((a.x_mm, a.y_mm)), np.array((c.x_mm, c.y_mm))
    chord = float(np.hypot(*(p2 - p1)))
    along = (p2 - p1) / chord
    left = np.array((-along[1], along[0]))
    sign = -1.0 if left @ (0.5 * (p1 + p2)) > 0 else 1.0
    # dimension line inside the groove, clear of the wall lines (sheet distance: v.at scales)
    msp.add_aligned_dim(p1=v.at(*p1), p2=v.at(*p2), distance=sign * 3.6 * v.scale, dimstyle="MK_MM",
                        text=f"{chord:.3f} ±{PITCH_TOL_MM:.3f}", override=over,
                        dxfattribs={"layer": DIM_LAYER}).render()
    # lowest mark C17 from O: both dimension lines inside the groove
    low = min((mk for mk in markers if mk.x_mm > 0), key=lambda mk: mk.y_mm)
    msp.add_linear_dim(base=v.at(0.0, -1.4), p1=v.at(0.0, 0.0), p2=v.at(low.x_mm, low.y_mm), angle=0,
                       dimstyle="MK_MM", text=f"{low.x_mm:.3f}", override=over, dxfattribs={"layer": DIM_LAYER}).render()
    msp.add_linear_dim(base=v.at(4.3, 0.0), p1=v.at(0.0, 0.0), p2=v.at(low.x_mm, low.y_mm), angle=90,
                       dimstyle="MK_MM", text=f"{abs(low.y_mm):.3f}", override=over, dxfattribs={"layer": DIM_LAYER}).render()
    # mark diameter (C12): a linear dimension across the diameter along the arc tangent, so both
    # extension lines start on the mark's rim and run outward (radially, into the material where
    # nothing else is drawn); dimension line 0.6 mm outside the centre, text beyond the far arrow
    # (user, 2026-12-01: the extension lines must meet the mark diameter)
    d12 = by["C12"]
    ang = math.atan2(d12.y_mm, d12.x_mm)
    n = np.array((math.cos(ang), math.sin(ang)))  # outward
    t = np.array((-math.sin(ang), math.cos(ang)))  # along the row
    c12 = np.array((d12.x_mm, d12.y_mm))
    rad = 0.5 * mo.MARK_DIA_MM
    base = c12 + 0.6 * n
    msp.add_linear_dim(base=v.at(*base), p1=v.at(*(c12 - rad * t)), p2=v.at(*(c12 + rad * t)),
                       angle=math.degrees(ang) + 90.0 + v.rot_deg, location=v.at(*(base - 1.25 * t + 0.15 * n)),
                       text=f"ϕ{mo.MARK_DIA_MM:.2f}", dimstyle="MK_MM",  # user, 2026-12-01: long (straight) phi, U+03D5
                       override={**over, "dimexo": 0.0, "dimtxsty": "TNR_DIM"},
                       dxfattribs={"layer": DIM_LAYER}).render()
    return {"wall_to_centre_mm": [round(wall_um, 4), WALL_TOL_MM, "C9"],
            "mark_to_mark_mm": [round(chord, 4), PITCH_TOL_MM, "C4-C5"],
            "lowest_mark": [low.ident, round(low.x_mm, 4), round(low.y_mm, 4)],
            "mark_diameter_mm": [mo.MARK_DIA_MM, "C12"]}


MATERIAL = {"roller": "재질: SKD 11", "cylinder": "재질: STS440C", "bush": "재질: SKH 51"}  # user, 2026-12-01
VANE_TOL_MM = 0.003  # user, 2026-12-01: tip to first mark, mark to mark, row to row


def vane_annotations(msp, v, markers, tip_y: float, note_at: tuple[float, float], h: float = 1.4) -> dict:
    """Vane detail view B (user, 2026-12-01), lengths in mm, tolerance +-0.003:
    - vane tip (its flat, x = 0) to the centre of the first mark from the tip (V27);
    - mark to mark along a row: one dimension (V27-V25);
    - row to row: one dimension on the first pair (V27-V28); the rows are straight lines, so a note
      asks for both spacings to hold for every mark."""

    over = mo.dim_override(h)
    rot = v.rot_deg
    by = {mk.ident: mk for mk in markers}
    right = sorted((mk for mk in markers if mk.x_mm > 0), key=lambda mk: mk.y_mm)
    left = sorted((mk for mk in markers if mk.x_mm < 0), key=lambda mk: mk.y_mm)
    first, second, pair = right[0], right[1], left[0]
    # tip -> first mark (vertical) on the left mark of the first pair, dimension line outside the
    # left flank (clear of the row-to-row dimension); the tip point on its flat part (|x| < 2.5)
    msp.add_linear_dim(base=v.at(pair.x_mm - 2.4, 0.5 * (tip_y + pair.y_mm)), p1=v.at(-2.0, tip_y),
                       p2=v.at(pair.x_mm, pair.y_mm), angle=90.0 + rot, dimstyle="MK_MM",
                       text=f"{pair.y_mm - tip_y:.3f} ±{VANE_TOL_MM:.3f}",
                       override=over, dxfattribs={"layer": DIM_LAYER}).render()
    # mark to mark along the right row, dimension line outside the right flank, text right of it
    mid = 0.5 * (first.y_mm + second.y_mm)
    msp.add_linear_dim(base=v.at(first.x_mm + 1.7, first.y_mm), p1=v.at(first.x_mm, first.y_mm),
                       p2=v.at(second.x_mm, second.y_mm), angle=90.0 + rot, dimstyle="MK_MM",
                       location=v.at(first.x_mm + 2.5, mid),
                       text=f"{second.y_mm - first.y_mm:.3f} ±{VANE_TOL_MM:.3f}", override=over,
                       dxfattribs={"layer": DIM_LAYER}).render()
    # row to row on the first pair, dimension line just below it
    msp.add_linear_dim(base=v.at(0.0, first.y_mm - 0.9), p1=v.at(pair.x_mm, pair.y_mm), p2=v.at(first.x_mm, first.y_mm),
                       angle=rot, dimstyle="MK_MM", text=f"{first.x_mm - pair.x_mm:.3f} ±{VANE_TOL_MM:.3f}",
                       override=over, dxfattribs={"layer": DIM_LAYER}).render()
    rows = f"{first.x_mm - pair.x_mm:.3f} ±{VANE_TOL_MM:.3f}"
    pitch = f"{second.y_mm - first.y_mm:.3f} ±{VANE_TOL_MM:.3f}"
    lines = [
        f"두 마커 줄 사이 간격 {rows} mm와 줄을 따른 마커 간격 {pitch} mm는",
        f"첫 마커 ({first.ident}, {pair.ident}, {first.ident}-{second.ident})에만 치수를 표시함.",
        f"{markers[0].ident}–{markers[-1].ident} 모든 마커에서 같은 간격이 유지되도록 가공 의뢰함.",
    ]
    for k, line in enumerate(lines):
        msp.add_text(line, height=2.6, dxfattribs={"layer": DIM_LAYER, "style": "KR"}).set_placement(
            (note_at[0], note_at[1] - 4.2 * k))
    return {"tip_to_first_mm": [pair.ident, round(pair.y_mm - tip_y, 4), VANE_TOL_MM],
            "mark_to_mark_mm": [f"{first.ident}-{second.ident}", round(second.y_mm - first.y_mm, 4), VANE_TOL_MM],
            "row_to_row_mm": [f"{pair.ident}-{first.ident}", round(first.x_mm - pair.x_mm, 4), VANE_TOL_MM],
            "note": lines}


BUSH_SURFACE_MM, BUSH_WALL_TOL_MM, BUSH_PITCH_TOL_MM = 0.7, 0.001, 0.003  # user, 2026-12-01


def bush_marks_on_sheet(markers):
    """Curved-row marks put 0.700 mm inside the arc AS DRAWN on the real-part sheet (R7.970, measured;
    method 2 used the model R7.972, i.e. 0.702 mm -- outside the +-0.001 the user asks for). Angles kept
    (4 deg pitch, +-44 deg); the flat row (0.7 mm from the flat at x = 3.992) is unchanged."""

    r = oc.BUSH_RADIUS - BUSH_SURFACE_MM
    out = []
    for mk in markers:
        if mk.surface == "평면":
            out.append(mk)
            continue
        a = math.atan2(mk.y_mm, mk.x_mm)
        out.append(dataclasses.replace(mk, x_mm=r * math.cos(a), y_mm=r * math.sin(a)))
    return out


def bush_annotations(msp, v, markers, h: float = 1.3) -> dict:
    """Bush detail view A, right piece (BR), lengths in mm (user, 2026-12-01):
    - curved row on a pitch circle: PCD (centre O = arc centre) drawn as centre-line arcs over both
      pieces' rows, one diameter dimension "PCD 14.540";
    - mark centre to the curved face 0.7 +-0.001 (BR31, 0 deg) and to the flat 0.7 +-0.001 (BR5);
    - mark to mark centre distance +-0.003: one on each row (curved BR22-BR23 chord, flat BR2-BR3);
    - start point = the lowest mark of each row: flat BR19 by its distance below O, curved BR42 by
      its angle below the horizontal through O."""

    over = mo.dim_override(h)
    ref = {"layer": REF_LAYER, "linetype": "CENTER"}
    rot = v.rot_deg
    by = {mk.ident: mk for mk in markers}
    R = oc.BUSH_RADIUS
    flat_x = oc.BUSH_FLAT
    right = [mk for mk in markers if mk.x_mm > 0]
    curved = [mk for mk in right if mk.surface != "평면"]
    flat = [mk for mk in right if mk.surface == "평면"]
    r_pc = math.hypot(curved[0].x_mm, curved[0].y_mm)
    # O and the pitch circle (centre-line arcs over each piece's curved row)
    s = 0.35
    msp.add_line(v.at(-s, 0.0), v.at(s, 0.0), dxfattribs={"layer": REF_LAYER})
    msp.add_line(v.at(0.0, -s), v.at(0.0, s), dxfattribs={"layer": REF_LAYER})
    msp.add_text("O (원호 중심)", height=h, dxfattribs={"layer": DIM_LAYER, "style": "KR"}).set_placement(
        v.at(-3.6, 0.35))
    # the whole pitch circle as a centre line; its diameter dimension vertical, through the empty
    # gap between the pieces (crosses no mark), text above the circle
    msp.add_circle(v.at(0.0, 0.0), r_pc * v.scale, dxfattribs=ref)
    msp.add_diameter_dim(center=v.at(0.0, 0.0), radius=r_pc * v.scale, angle=90.0 + rot,
                         location=v.at(0.0, r_pc + 1.2), text=f"PCD {2 * r_pc:.3f}", dimstyle="MK_MM",
                         override=over, dxfattribs={"layer": DIM_LAYER}).render()
    # centre to curved face (BR31, 0 deg), text outside the arc
    c0 = min(curved, key=lambda mk: abs(mk.y_mm))
    msp.add_linear_dim(base=v.at(R, c0.y_mm - 0.45), p1=v.at(c0.x_mm, c0.y_mm), p2=v.at(R, c0.y_mm),
                       location=v.at(R + 2.0, c0.y_mm - 0.45), angle=rot, dimstyle="MK_MM",
                       text=f"{R - r_pc:.1f} ±{BUSH_WALL_TOL_MM:.3f}", override=over,
                       dxfattribs={"layer": DIM_LAYER}).render()
    # centre to flat (BR5), text in the gap left of the flat
    f5 = flat[4]
    msp.add_linear_dim(base=v.at(flat_x, f5.y_mm - 0.45), p1=v.at(flat_x, f5.y_mm), p2=v.at(f5.x_mm, f5.y_mm),
                       location=v.at(flat_x - 2.2, f5.y_mm - 0.45), angle=rot, dimstyle="MK_MM",
                       text=f"{f5.x_mm - flat_x:.1f} ±{BUSH_WALL_TOL_MM:.3f}", override=over,
                       dxfattribs={"layer": DIM_LAYER}).render()
    # mark to mark: curved chord (BR22-BR23, offset outward), flat pitch (BR2-BR3, line in the gap)
    a, c = curved[2], curved[3]
    p1, p2 = np.array((a.x_mm, a.y_mm)), np.array((c.x_mm, c.y_mm))
    chord = float(np.hypot(*(p2 - p1)))
    along = (p2 - p1) / chord
    left = np.array((-along[1], along[0]))
    out = 1.0 if left @ (0.5 * (p1 + p2)) > 0 else -1.0  # positive distance = left of p1 -> p2 = outward
    msp.add_aligned_dim(p1=v.at(*p1), p2=v.at(*p2), distance=out * 1.6 * v.scale, dimstyle="MK_MM",
                        text=f"{chord:.3f} ±{BUSH_PITCH_TOL_MM:.3f}", override=over,
                        dxfattribs={"layer": DIM_LAYER}).render()
    f2, f3 = flat[1], flat[2]
    msp.add_linear_dim(base=v.at(flat_x - 0.9, f2.y_mm), p1=v.at(f2.x_mm, f2.y_mm), p2=v.at(f3.x_mm, f3.y_mm),
                       location=v.at(flat_x - 1.6, 0.5 * (f2.y_mm + f3.y_mm) + 0.9), angle=90.0 + rot, dimstyle="MK_MM",
                       text=f"{f2.y_mm - f3.y_mm:.3f} ±{BUSH_PITCH_TOL_MM:.3f}", override=over,
                       dxfattribs={"layer": DIM_LAYER}).render()
    # start points: lowest flat mark below O; lowest curved mark by its angle
    fl = min(flat, key=lambda mk: mk.y_mm)
    msp.add_linear_dim(base=v.at(3.3, 0.0), p1=v.at(0.0, 0.0), p2=v.at(fl.x_mm, fl.y_mm), angle=90.0 + rot,
                       location=v.at(3.3, fl.y_mm + 0.9),  # text below the O -> lowest-curved-mark line
                       dimstyle="MK_MM", text=f"{abs(fl.y_mm):.3f}", override=over, dxfattribs={"layer": DIM_LAYER}).render()
    cl = min(curved, key=lambda mk: mk.y_mm)
    ang = math.degrees(math.atan2(cl.y_mm, cl.x_mm))
    msp.add_line(v.at(0.0, 0.0), v.at(cl.x_mm, cl.y_mm), dxfattribs={"layer": REF_LAYER})
    msp.add_angular_dim_cra(center=v.at(0.0, 0.0), radius=1.9 * v.scale, start_angle=ang + rot, end_angle=rot,
                            distance=0.0, text=f"{abs(ang):.0f}°", dimstyle="MK_MM", override=over,
                            dxfattribs={"layer": DIM_LAYER}).render()
    pitch_deg = abs(math.degrees(math.atan2(curved[0].y_mm, curved[0].x_mm) - math.atan2(curved[1].y_mm, curved[1].x_mm)))
    return {"pcd_mm": round(2 * r_pc, 4), "curved_face_to_centre_mm": [c0.ident, round(R - r_pc, 4), BUSH_WALL_TOL_MM],
            "flat_to_centre_mm": [f5.ident, round(f5.x_mm - flat_x, 4), BUSH_WALL_TOL_MM],
            "curved_chord_mm": [f"{a.ident}-{c.ident}", round(chord, 4), BUSH_PITCH_TOL_MM, round(pitch_deg, 3)],
            "flat_pitch_mm": [f"{f2.ident}-{f3.ident}", round(f2.y_mm - f3.y_mm, 4), BUSH_PITCH_TOL_MM],
            "start_flat": [fl.ident, round(fl.x_mm, 4), round(fl.y_mm, 4)],
            "start_curved": [cl.ident, round(ang, 3)]}


def material_note(doc, msp, text: str, rgb_int: int, height: float = 9.0) -> dict:
    """White text just above the title block (lower right). The block's top edge is the highest long
    horizontal line in the lower right of the sheet, read inside block inserts (TITLEBLOCK)."""

    found = []

    def walk(entities):
        for e in entities:
            if e.dxftype() == "INSERT":
                walk(e.virtual_entities())
            elif e.dxftype() == "LINE":
                s, t = e.dxf.start, e.dxf.end
                lo, hi = min(s.x, t.x), max(s.x, t.x)
                if abs(s.y - t.y) < 0.05 and hi - lo > 80.0 and lo > 150.0 and 10.0 < s.y < 120.0:
                    found.append((s.y, lo))

    walk(msp)
    if not found:
        raise ValueError("title block top edge not found")
    top, left = max(found)
    msp.add_text(text, height=height, dxfattribs={"layer": DIM_LAYER, "style": "KR", "true_color": rgb_int}).set_placement(
        (left + 1.0, top + 10.0))
    return {"text": text, "at_sheet_mm": [round(left + 1.0, 2), round(top + 10.0, 2)], "title_block_top_mm": round(top, 2)}


def preview_dark(doc, path: Path, width_in: float, extent, invert: bool = True) -> None:
    """As make_marker_order.preview, drawn on a black background as in CAD (white dots); with
    ``invert`` the saved PNG is colour-inverted (white paper, black dots and lines, cyan dimensions
    become red) -- user, 2026-12-01."""

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from ezdxf.addons.drawing import Frontend, RenderContext
    from ezdxf.addons.drawing.config import BackgroundPolicy, ColorPolicy, Configuration
    from ezdxf.addons.drawing.matplotlib import MatplotlibBackend

    plt.rcParams["font.family"] = ["Arial", "Malgun Gothic"]
    fig = plt.figure(figsize=(width_in, width_in * (extent[3] - extent[2]) / (extent[1] - extent[0])))
    ax = fig.add_axes([0, 0, 1, 1])
    cfg = Configuration(background_policy=BackgroundPolicy.BLACK, color_policy=ColorPolicy.COLOR, min_lineweight=0.12)
    Frontend(RenderContext(doc), MatplotlibBackend(ax, adjust_figure=False), config=cfg).draw_layout(doc.modelspace())
    ax.set_xlim(extent[0], extent[1])
    ax.set_ylim(extent[2], extent[3])
    ax.set_aspect("equal")
    fig.savefig(path, dpi=220, facecolor="black")
    plt.close(fig)
    if invert:
        from PIL import Image, ImageOps

        ImageOps.invert(Image.open(path).convert("RGB")).save(path)


def main() -> None:
    import ezdxf
    from ezdxf import colors

    g, b = RotaryGeometry.default(), SwingBush()
    mo.apply_layout(mo.METHODS[1])
    marks = {"bush": bush_marks_on_sheet(mo.bush_markers(g, b)[0]), "roller": mo.roller_markers(g),
             "cylinder": mo.vane_markers(g)}
    allowed = mo.MIN_CENTRE_INSET_MM - mo.CHAMFER_NOMINAL_MM
    dot = colors.rgb2int(DOT_RGB)
    report = {"mark_diameter_um": mo.MARK_DIA_MM * 1e3, "fill": f"solid white (true colour {DOT_RGB})",
              "layer": LAYER, "required_clearance_mm": round(allowed, 3)}
    for bp, path in sheets():
        doc = ezdxf.readfile(path)
        known = {(e.code, e.message) for e in doc.audit().errors}
        markers = marks[bp.part]
        views = [mo.snap_view(doc, v, bp.anchor) for v in bp.views]
        segments = mo.sheet_segments(doc)
        seen = {v.name: mo.clearance_on_view(segments, v, markers) for v in views}
        worst = {}
        for name, per_mark in seen.items():
            ident = min(per_mark, key=per_mark.get)
            worst[name] = {"min_clearance_mm": round(per_mark[ident], 4), "mark": ident,
                           "ok": bool(per_mark[ident] >= allowed)}
        names = list(seen)
        spread = max(abs(seen[names[0]][k] - seen[names[-1]][k]) for k in seen[names[0]])
        if spread > 0.01:
            raise ValueError(f"{bp.part}: views disagree by {spread:.3f} mm")
        if LAYER not in doc.layers:
            doc.layers.add(LAYER, color=7)
        msp = doc.modelspace()
        setup_annotation(doc)
        for v in views:
            for mk in markers:
                filled_dot(msp, v.at(mk.x_mm, mk.y_mm), 0.5 * mo.MARK_DIA_MM * v.scale, dot)
        dims = None
        if bp.part == "roller":
            dims = roller_annotations(msp, views[-1], markers, g.cutout_radius_m * 1e3)
        elif bp.part == "bush":
            dims = bush_annotations(msp, views[-1], markers)
        elif bp.part == "cylinder":
            tip = prescribed_state(g, 0.0).vane_tip_m[1] * 1e3  # vane tip (flat) in the body frame
            dims = vane_annotations(msp, views[-1], markers, tip, note_at=(190.0, 115.0))
        if bp.part in MATERIAL:
            dims = {**(dims or {}), "material": material_note(doc, msp, MATERIAL[bp.part], dot)}
        new = [e.message for e in doc.audit().errors if (e.code, e.message) not in known]
        if new:
            raise RuntimeError(f"{bp.part}: DXF audit errors {new}")
        OUT.mkdir(parents=True, exist_ok=True)
        doc.saveas(OUT / f"marker_real_part_{bp.part}.dxf")
        preview_dark(doc, OUT / f"preview_real_part_{bp.part}.png", 16.5, (0, 420, 0, 297))
        detail = views[-1]
        xy = np.array([detail.at(mk.x_mm, mk.y_mm) for mk in markers] + [detail.at(0.0, 0.0)])
        lo, hi = xy.min(axis=0) - 4.0 * detail.scale, xy.max(axis=0) + 4.0 * detail.scale
        preview_dark(doc, OUT / f"preview_real_part_{bp.part}_{detail.name}.png", 10.0, (lo[0], hi[0], lo[1], hi[1]))
        report[bp.part] = {
            "source": str(path.relative_to(mo.OUT_BASE)),
            "marks": len(markers),
            "views": {v.name: {"origin_mm": [round(c, 4) for c in v.origin], "scale": v.scale, "rot_deg": v.rot_deg}
                      for v in views},
            "clearance_to_drawn_edge": worst,
            "view_disagreement_mm": round(spread, 5),
            **({"dimensions": dims} if dims else {}),
            "marks_um": [[mk.ident, round(mk.x_mm * 1e3, 1), round(mk.y_mm * 1e3, 1)] for mk in markers],
        }
    (OUT / "real_part_check.json").write_text(json.dumps(report, ensure_ascii=False, indent=1), encoding="utf-8")
    print(json.dumps({k: (v if not isinstance(v, dict) else {kk: vv for kk, vv in v.items() if kk != "marks_um"})
                      for k, v in report.items()}, ensure_ascii=False, indent=1))


if __name__ == "__main__":
    main()
