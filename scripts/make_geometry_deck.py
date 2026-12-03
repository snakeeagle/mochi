"""Three lab-format slides on the compressor at crank angle 0 deg, in native PowerPoint objects.

1. Lengths: cylinder, roller, crank pin and its clearance, groove and bush (zoom inset), with
   the 2026-10-01 drawing values marked.
2. How the nine degrees of freedom are connected: bodies, the force elements between them, and
   the equations of motion.
3. Port angles, the chamber-volume formulas, the port-timed pressure rule, and the chamber
   pressure animation (``results/rotor_motion/mechanism.gif``).

Every outline comes from the model's own geometry (``prescribed_state``, ``rotor_contour``,
``vane_outline_mm``, ``bush_piece_outline_mm``), converted to PowerPoint freeforms, ovals and
lines. Every symbol on a drawing is its own text box named after the symbol, so it can be
replaced by hand. Equations follow the lab template: the Equation tool with "normal text" runs
in Times New Roman (``m:nor``), never Cambria Math, and simple symbols as plain text.

Usage::

    python scripts/make_geometry_deck.py      # -> docs/decks/compressor_geometry_theta0.pptx
"""

from __future__ import annotations

import copy
import math
import sys
from pathlib import Path

from lxml import etree
from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.dml import MSO_LINE_DASH_STYLE
from pptx.enum.shapes import MSO_SHAPE
from pptx.enum.text import MSO_ANCHOR, PP_ALIGN
from pptx.oxml.ns import qn
from pptx.util import Inches, Pt

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from mochi.common.films import AXIAL_CLEARANCE_M, film_thicknesses_m  # noqa: E402
from mochi.common.geometry import (  # noqa: E402
    MM,
    RotaryGeometry,
    SwingBush,
    bush_piece_outline_mm,
    prescribed_state,
    rotor_contour,
    vane_outline_mm,
)
from mochi.common.journal import JOURNAL_CLEARANCE_M, JOURNAL_RADIUS_M  # noqa: E402

TEMPLATE = ROOT / "docs" / "templates" / "Lab_Presentation_format_New_20240509.pptx"
OUT = ROOT / "docs" / "decks" / "compressor_geometry_theta0.pptx"
GIF = ROOT / "results" / "rotor_motion" / "mechanism.gif"

BLACK = RGBColor(0x1B, 0x25, 0x30)
GREY = RGBColor(0x8A, 0x90, 0x99)
ROTOR_FILL = RGBColor(0xD9, 0xD9, 0xD9)
PIN_FILL = RGBColor(0xB4, 0xBB, 0xC4)
BUSH_FILL = RGBColor(0x9D, 0xB4, 0xCC)
BUSH_LINE = RGBColor(0x2F, 0x4F, 0x6F)
SUCTION = RGBColor(0x3D, 0x7F, 0xC1)
DISCHARGE = RGBColor(0xE8, 0x75, 0x2A)
FILM = RGBColor(0x2B, 0x6C, 0xB0)
CONTACT = RGBColor(0xB0, 0x3A, 0x2E)
UPDATED = RGBColor(0xFF, 0xF2, 0xCC)
HEADER = RGBColor(0xE7, 0xEA, 0xEE)
WHITE = RGBColor(0xFF, 0xFF, 0xFF)
VANE = RGBColor(0x70, 0x30, 0xA0)  # user choice, 2026-10-02

LATIN, HANGUL, MATH = "Arial", "맑은 고딕", "Times New Roman"

M_NS = "http://schemas.openxmlformats.org/officeDocument/2006/math"
A14_NS = "http://schemas.microsoft.com/office/drawing/2010/main"
MC_NS = "http://schemas.openxmlformats.org/markup-compatibility/2006"


# =============================================================================================
# Geometry frame and native shapes
# =============================================================================================


class Frame:
    """Model millimetres (y up) to slide EMU (y down) about a slide point, at a scale."""

    def __init__(
        self,
        origin_in: tuple[float, float],
        scale_in_per_mm: float,
        anchor_mm: tuple[float, float] = (0.0, 0.0),
    ) -> None:
        self.origin = origin_in
        self.scale = scale_in_per_mm
        self.anchor = anchor_mm

    def emu(self, x_mm: float, y_mm: float) -> tuple[int, int]:
        return (
            int(Inches(self.origin[0] + self.scale * (x_mm - self.anchor[0]))),
            int(Inches(self.origin[1] - self.scale * (y_mm - self.anchor[1]))),
        )

    def inches(self, x_mm: float, y_mm: float) -> tuple[float, float]:
        return (
            self.origin[0] + self.scale * (x_mm - self.anchor[0]),
            self.origin[1] - self.scale * (y_mm - self.anchor[1]),
        )


def polar(radius_mm, angle_deg, centre=(0.0, 0.0)):
    """Point ``angle_deg`` from +y toward +x (the crank-angle sense), PHYSICS.md section 3."""

    a = math.radians(angle_deg)
    return centre[0] + radius_mm * math.sin(a), centre[1] + radius_mm * math.cos(a)


def arc_mm(radius_mm, start_deg, end_deg, steps=48, centre=(0.0, 0.0)):
    return [
        polar(radius_mm, start_deg + (end_deg - start_deg) * k / steps, centre)
        for k in range(steps + 1)
    ]


def _line_ends(shape, head, tail, size):
    ln = shape.line._get_or_add_ln()
    for tag, on in (("a:headEnd", head), ("a:tailEnd", tail)):
        for old in ln.findall(qn(tag)):
            ln.remove(old)
        if on:
            end = etree.SubElement(ln, qn(tag))
            end.set("type", "triangle")
            end.set("w", size)
            end.set("len", size)


def style(
    shape,
    *,
    fill=None,
    line=BLACK,
    width=1.0,
    dash=None,
    head=False,
    tail=False,
    arrow="sm",
    name=None,
):
    if hasattr(shape, "fill"):
        if fill is None:
            shape.fill.background()
        else:
            shape.fill.solid()
            shape.fill.fore_color.rgb = fill
    if line is None:
        shape.line.fill.background()
    else:
        shape.line.color.rgb = line
        shape.line.width = Pt(width)
        if dash is not None:
            shape.line.dash_style = dash
        if head or tail:
            _line_ends(shape, head, tail, arrow)
    if name:
        shape.name = name
    if hasattr(shape, "shadow"):
        shape.shadow.inherit = False
    return shape


def freeform(slide, fr, points_mm, *, closed, **kw):
    pts = [fr.emu(x, y) for x, y in points_mm]
    builder = slide.shapes.build_freeform(pts[0][0], pts[0][1], scale=1.0)
    builder.add_line_segments(pts[1:], close=closed)
    return style(builder.convert_to_shape(), **kw)


def seg(slide, fr, p0, p1, **kw):
    (x0, y0), (x1, y1) = fr.emu(*p0), fr.emu(*p1)
    return style(slide.shapes.add_connector(1, x0, y0, x1, y1), **kw)


def seg_in(slide, p0, p1, **kw):
    """A straight line between two slide points given in inches."""

    return style(
        slide.shapes.add_connector(
            1, int(Inches(p0[0])), int(Inches(p0[1])), int(Inches(p1[0])), int(Inches(p1[1]))
        ),
        **kw,
    )


def circle(slide, fr, centre_mm, radius_mm, **kw):
    x0, y0 = fr.emu(centre_mm[0] - radius_mm, centre_mm[1] + radius_mm)
    size = int(Inches(2.0 * radius_mm * fr.scale))
    return style(slide.shapes.add_shape(MSO_SHAPE.OVAL, x0, y0, size, size), **kw)


def box_in(slide, x, y, w, h, *, shape=MSO_SHAPE.RECTANGLE, **kw):
    return style(
        slide.shapes.add_shape(
            shape, int(Inches(x)), int(Inches(y)), int(Inches(w)), int(Inches(h))
        ),
        **kw,
    )


def clip_polygon(points, xmin, xmax, ymin, ymax):
    """Sutherland-Hodgman clip of a closed polygon to an axis-aligned window."""

    def clip(pts, inside, cross):
        out = []
        for i, cur in enumerate(pts):
            prev = pts[i - 1]
            if inside(cur):
                if not inside(prev):
                    out.append(cross(prev, cur))
                out.append(cur)
            elif inside(prev):
                out.append(cross(prev, cur))
        return out

    def at_x(xc):
        return lambda p, q: (xc, p[1] + (q[1] - p[1]) * (xc - p[0]) / (q[0] - p[0]))

    def at_y(yc):
        return lambda p, q: (p[0] + (q[0] - p[0]) * (yc - p[1]) / (q[1] - p[1]), yc)

    pts = list(points)
    for inside, cross in (
        (lambda p: p[0] >= xmin, at_x(xmin)),
        (lambda p: p[0] <= xmax, at_x(xmax)),
        (lambda p: p[1] >= ymin, at_y(ymin)),
        (lambda p: p[1] <= ymax, at_y(ymax)),
    ):
        if not pts:
            break
        pts = clip(pts, inside, cross)
    return pts


def clip_polyline(points, xmin, xmax, ymin, ymax):
    """Runs of consecutive points inside the window (enough at the resolutions used here)."""

    runs, current = [], []
    for p in points:
        if xmin <= p[0] <= xmax and ymin <= p[1] <= ymax:
            current.append(p)
        elif current:
            runs.append(current)
            current = []
    if current:
        runs.append(current)
    return [r for r in runs if len(r) > 1]


# =============================================================================================
# Text: plain runs (symbols as text, per the template) and native equations (OMML, m:nor)
# =============================================================================================


def _font(run, family, size, *, italic=False, bold=False, color=BLACK, baseline=None):
    run.font.size = Pt(size)
    run.font.italic = italic
    run.font.bold = bold
    run.font.color.rgb = color
    rpr = run._r.get_or_add_rPr()
    for tag in ("a:latin", "a:ea", "a:cs"):
        for old in rpr.findall(qn(tag)):
            rpr.remove(old)
    for tag in ("a:latin", "a:ea", "a:cs"):
        etree.SubElement(rpr, qn(tag)).set("typeface", family)
    if baseline is not None:
        rpr.set("baseline", str(baseline))


#: Run kinds: ko (Korean), en (Arial), var (italic symbol), up (upright symbol),
#: vec (bold italic vector), sub/rsub (italic/upright subscript), sup (superscript).
def fill_runs(paragraph, runs, size, color=BLACK):
    for text, kind in runs:
        run = paragraph.add_run()
        run.text = text
        if kind == "ko":
            _font(run, HANGUL, size, color=color)
        elif kind == "en":
            _font(run, LATIN, size, color=color)
        elif kind == "var":
            _font(run, MATH, size, italic=True, color=color)
        elif kind == "up":
            _font(run, MATH, size, color=color)
        elif kind == "vec":
            _font(run, MATH, size, italic=True, bold=True, color=color)
        elif kind == "sub":
            _font(run, MATH, size, italic=True, color=color, baseline=-25000)
        elif kind == "rsub":
            _font(run, MATH, size, color=color, baseline=-25000)
        elif kind == "sup":
            _font(run, MATH, size, color=color, baseline=30000)
        else:
            raise ValueError(kind)


def text_box_in(
    slide,
    x,
    y,
    w,
    h,
    lines,
    *,
    size=14,
    align=PP_ALIGN.LEFT,
    name=None,
    anchor=MSO_ANCHOR.TOP,
    color=BLACK,
    spacing=None,
):
    box = slide.shapes.add_textbox(int(Inches(x)), int(Inches(y)), int(Inches(w)), int(Inches(h)))
    frame = box.text_frame
    frame.margin_left = frame.margin_right = frame.margin_top = frame.margin_bottom = 0
    frame.word_wrap = True
    frame.vertical_anchor = anchor
    for k, runs in enumerate(lines):
        para = frame.paragraphs[0] if k == 0 else frame.add_paragraph()
        para.alignment = align
        if spacing:
            para.space_after = Pt(spacing)
        fill_runs(para, runs, size, color)
    if name:
        box.name = name
    return box


def label(slide, fr, centre_mm, runs, *, size=16, w=0.5, h=0.32, name=None, color=BLACK):
    cx, cy = fr.inches(*centre_mm)
    box = text_box_in(
        slide,
        cx - w / 2,
        cy - h / 2,
        w,
        h,
        [runs],
        size=size,
        align=PP_ALIGN.CENTER,
        anchor=MSO_ANCHOR.MIDDLE,
        name=name,
        color=color,
    )
    box.text_frame.word_wrap = False
    return box


class E:
    """An OMML fragment with its linear-text form (used for the fallback branch)."""

    def __init__(self, els, lin):
        self.els, self.lin = els, lin


_EQ_SIZE = [16.0]


def _mr(text, *, italic, bold=False):
    r = etree.Element(f"{{{M_NS}}}r")
    rpr = etree.SubElement(r, f"{{{M_NS}}}rPr")
    etree.SubElement(rpr, f"{{{M_NS}}}nor")
    a = etree.SubElement(r, qn("a:rPr"))
    a.set("lang", "en-US")
    a.set("sz", str(int(_EQ_SIZE[0] * 100)))
    a.set("i", "1" if italic else "0")
    a.set("b", "1" if bold else "0")
    for tag in ("a:latin", "a:cs"):
        etree.SubElement(a, qn(tag)).set("typeface", MATH)
    t = etree.SubElement(r, f"{{{M_NS}}}t")
    t.text = text
    t.set("{http://www.w3.org/XML/1998/namespace}space", "preserve")
    return r


def v(text):
    return E([_mr(text, italic=True)], text)


def u(text):
    return E([_mr(text, italic=False)], text)


def bv(text):
    return E([_mr(text, italic=True, bold=True)], text)


def cat(*parts):
    return E([e for p in parts for e in p.els], "".join(p.lin for p in parts))


def _m(tag, parent=None):
    return (
        etree.Element(f"{{{M_NS}}}{tag}")
        if parent is None
        else etree.SubElement(parent, f"{{{M_NS}}}{tag}")
    )


def _slot(parent, tag, part):
    node = _m(tag, parent)
    node.extend(part.els)


def sub(base, s):
    el = _m("sSub")
    _slot(el, "e", base)
    _slot(el, "sub", s)
    return E([el], f"{base.lin}_{s.lin}")


def sup(base, s):
    el = _m("sSup")
    _slot(el, "e", base)
    _slot(el, "sup", s)
    return E([el], f"{base.lin}^{s.lin}")


def subsup(base, s, p):
    el = _m("sSubSup")
    _slot(el, "e", base)
    _slot(el, "sub", s)
    _slot(el, "sup", p)
    return E([el], f"{base.lin}_{s.lin}^{p.lin}")


def frac(num, den):
    el = _m("f")
    _slot(el, "num", num)
    _slot(el, "den", den)
    return E([el], f"({num.lin})/({den.lin})")


def sqrt(body):
    el = _m("rad")
    pr = _m("radPr", el)
    _m("degHide", pr).set(f"{{{M_NS}}}val", "1")
    _m("deg", el)
    _slot(el, "e", body)
    return E([el], f"sqrt({body.lin})")


def paren(body, left="(", right=")"):
    el = _m("d")
    pr = _m("dPr", el)
    _m("begChr", pr).set(f"{{{M_NS}}}val", left)
    _m("endChr", pr).set(f"{{{M_NS}}}val", right)
    _slot(el, "e", body)
    return E([el], f"{left}{body.lin}{right}")


def nary(char, body, lower=None, upper=None, under=False):
    el = _m("nary")
    pr = _m("naryPr", el)
    _m("chr", pr).set(f"{{{M_NS}}}val", char)
    _m("limLoc", pr).set(f"{{{M_NS}}}val", "undOvr" if under else "subSup")
    if lower is None:
        _m("subHide", pr).set(f"{{{M_NS}}}val", "1")
    if upper is None:
        _m("supHide", pr).set(f"{{{M_NS}}}val", "1")
    _slot(el, "sub", lower or E([], ""))
    _slot(el, "sup", upper or E([], ""))
    _slot(el, "e", body)
    lo = f"_{lower.lin}" if lower else ""
    return E([el], f"{char}{lo} {body.lin}")


def acc(body, char="̇"):
    el = _m("acc")
    pr = _m("accPr", el)
    _m("chr", pr).set(f"{{{M_NS}}}val", char)
    _slot(el, "e", body)
    mark = "'" if char == "̇" else "''"
    return E([el], f"{body.lin}{mark}")


def dot(body):
    return acc(body, "̇")


def ddot(body):
    return acc(body, "̈")


def _a14m(expr, display):
    holder = etree.Element(f"{{{A14_NS}}}m", nsmap={"a14": A14_NS})
    if display:
        para = _m("oMathPara", holder)
        _m("jc", _m("oMathParaPr", para)).set(f"{{{M_NS}}}val", "left")
        omath = _m("oMath", para)
    else:
        omath = _m("oMath", holder)
    omath.extend(expr.els)
    return holder


def math_box_in(slide, x, y, w, h, lines, *, size=16, name=None, spacing=4):
    """A text box whose paragraphs mix text runs and native equations.

    ``lines`` items are lists of parts; a part is ``("t", runs)`` for plain runs or
    ``("m", builder)`` for an equation, where ``builder`` is a zero-argument callable returning
    an :class:`E` (called with the box's equation size in force). A line that holds one equation
    and nothing else is laid out as a display equation.
    """

    box = slide.shapes.add_textbox(int(Inches(x)), int(Inches(y)), int(Inches(w)), int(Inches(h)))
    if name:
        box.name = name
    frame = box.text_frame
    frame.word_wrap = True
    frame.margin_left = frame.margin_right = frame.margin_top = frame.margin_bottom = 0
    fallback_lines = []
    _EQ_SIZE[0] = size
    for k, parts in enumerate(lines):
        para = frame.paragraphs[0] if k == 0 else frame.add_paragraph()
        para.space_after = Pt(spacing)
        display = len(parts) == 1 and parts[0][0] == "m"
        flat = []
        for kind, item in parts:
            if kind == "t":
                fill_runs(para, item, size)
                flat.append(("t", "".join(text for text, _ in item)))
            else:
                expr = item()
                para._p.append(_a14m(expr, display))
                flat.append(("m", expr.lin))
        fallback_lines.append(flat)
    return box, fallback_lines


def wrap_math(box, fallback_lines):
    """Put the equation box in ``mc:AlternateContent`` with a plain-text fallback, the way
    PowerPoint itself stores Equation-tool text (template slide 7)."""

    sp = box._element
    parent = sp.getparent()
    index = parent.index(sp)
    fallback = copy.deepcopy(sp)
    body = fallback.find(qn("p:txBody"))
    for p in body.findall(qn("a:p")):
        body.remove(p)
    for flat in fallback_lines:
        p = etree.SubElement(body, qn("a:p"))
        for _kind, text in flat:
            r = etree.SubElement(p, qn("a:r"))
            rpr = etree.SubElement(r, qn("a:rPr"))
            rpr.set("lang", "en-US")
            etree.SubElement(rpr, qn("a:latin")).set("typeface", MATH)
            etree.SubElement(r, qn("a:t")).text = text
    alt = etree.Element(f"{{{MC_NS}}}AlternateContent", nsmap={"mc": MC_NS})
    choice = etree.SubElement(alt, f"{{{MC_NS}}}Choice", nsmap={"a14": A14_NS})
    choice.set("Requires", "a14")
    parent.remove(sp)
    choice.append(sp)
    etree.SubElement(alt, f"{{{MC_NS}}}Fallback").append(fallback)
    parent.insert(index, alt)


# =============================================================================================
# Symbols (docs/notation.md)
# =============================================================================================

SYM = {
    "R_cyl": [("R", "var"), ("cyl", "rsub")],
    "R_r": [("R", "var"), ("r", "sub")],
    "R_j": [("R", "var"), ("j", "sub")],
    "c_j": [("c", "var"), ("j", "sub")],
    "R_g": [("R", "var"), ("g", "sub")],
    "R_p": [("R", "var"), ("p", "sub")],
    "t_p": [("t", "var"), ("p", "sub")],
    "d_f": [("d", "var"), ("f", "sub")],
    "w_v": [("w", "var"), ("v", "sub")],
    "H_b": [("H", "var"), ("b", "sub")],
    "H": [("H", "var")],
    "c_c": [("c", "var"), ("c", "sub")],
    "c_f": [("c", "var"), ("f", "sub")],
    "e": [("e", "var")],
    "l_g": [("ℓ", "var"), ("g", "sub")],
    "O": [("O", "var")],
    "O_j": [("O", "var"), ("j", "sub")],
    "O_g": [("O", "var"), ("g", "sub")],
    "O_p": [("O", "var"), ("p", "sub")],
    "theta": [("θ", "var")],
    "theta_s": [("θ", "var"), ("s", "rsub")],
    "theta_c": [("θ", "var"), ("c", "rsub")],
    "dtheta_d": [("Δ", "up"), ("θ", "var"), ("d", "rsub")],
    "theta_r": [("θ", "var"), ("r", "rsub")],
}


# =============================================================================================
# The machine drawing
# =============================================================================================


class Machine:
    def __init__(self, theta_deg: float = 0.0) -> None:
        self.geo = RotaryGeometry.default()
        self.bush = SwingBush()
        theta = math.radians(theta_deg)
        state = prescribed_state(self.geo, theta)
        self.state = state
        self.bore = self.geo.cylinder_radius_m / MM
        self.roller = self.geo.rotor_radius_m / MM
        self.e = self.geo.eccentricity_m / MM
        self.lever = self.geo.cutout_offset_m / MM
        self.pin = (state.rotor_center_m[0] / MM, state.rotor_center_m[1] / MM)
        self.groove = (state.cutout_center_m[0] / MM, state.cutout_center_m[1] / MM)
        self.tip_y = state.vane_tip_m[1] / MM
        self.half_vane = 0.5 * self.geo.vane_width_m / MM
        self.r_pin = JOURNAL_RADIUS_M / MM
        self.c_j = JOURNAL_CLEARANCE_M / MM
        self.r_groove = self.geo.cutout_radius_m / MM
        self.r_piece = self.bush.piece_outer_radius_m / MM
        self.d_f = self.bush.flat_offset_m / MM
        self.shift = self.bush.piece_shift_m / MM
        contour = rotor_contour(self.geo, theta)
        self.material = [(x / MM, y / MM) for x, y in contour.material]
        self.edges = [
            [(x / MM, y / MM) for x, y in edge]
            for edge in (contour.od_arc, contour.inlet_flat, contour.mouth_path)
        ]
        self.pieces = []
        for side in (1.0, -1.0):
            xs, ys = bush_piece_outline_mm(
                self.geo.cutout_radius_m * 0
                + state.cutout_center_m[0]
                + side * self.bush.piece_shift_m,
                state.cutout_center_m[1],
                side,
            )
            self.pieces.append(list(zip(xs, ys, strict=True)))
        xs, ys = vane_outline_mm(self.geo, state.vane_tip_m[1], close_bore_arc=True)
        self.vane = list(zip(xs, ys, strict=True))
        g = self.geo
        self.a_s, self.a_c = g.suction_seal_angle_deg, g.compression_start_angle_deg
        self.a_r, self.a_d = g.recompression_angle_deg, g.discharge_port_span_deg
        self.dis_open, self.dis_shut = -(self.a_r + self.a_d), -self.a_r

    def draw(self, slide, fr, *, line_width=1.75):
        """Rotor, crank pin, bush pieces, bore, vane, ports, centre lines and points."""

        freeform(slide, fr, self.material, closed=True, fill=ROTOR_FILL, line=None, name="롤러")
        for edge, name in zip(
            self.edges, ("롤러 외경", "롤러 흡입측 컷", "롤러 챔버 쪽 개구·홈"), strict=True
        ):
            freeform(slide, fr, edge, closed=False, width=line_width, name=name)
        # The crank pin fills the roller bore; the 11 um clearance is far below the scale.
        circle(
            slide,
            fr,
            self.pin,
            self.r_pin + self.c_j,
            fill=WHITE,
            line=BLACK,
            width=1.0,
            name="롤러 보어",
        )
        circle(
            slide, fr, self.pin, self.r_pin, fill=PIN_FILL, line=BLACK, width=1.25, name="크랭크 핀"
        )
        for points, name in zip(self.pieces, ("부시 조각 IN", "부시 조각 OUT"), strict=True):
            freeform(
                slide, fr, points, closed=True, fill=BUSH_FILL, line=BUSH_LINE, width=1.0, name=name
            )
        circle(slide, fr, (0.0, 0.0), self.bore, width=2.0, name="실린더 보어")
        freeform(slide, fr, self.vane, closed=True, fill=VANE, width=line_width, name="베인")
        freeform(
            slide,
            fr,
            arc_mm(self.bore, self.a_s, self.a_c),
            closed=False,
            line=SUCTION,
            width=5.0,
            name="흡입 포트",
        )
        freeform(
            slide,
            fr,
            arc_mm(self.bore, self.dis_open, self.dis_shut, 16),
            closed=False,
            line=DISCHARGE,
            width=5.0,
            name="토출 포트",
        )

    def centre_lines(self, slide, fr, *, top=53.0):
        cl = {"line": GREY, "width": 0.75, "dash": MSO_LINE_DASH_STYLE.LONG_DASH_DOT}
        seg(slide, fr, (0.0, -9.0), (0.0, top), name="보조선 베인 중심선", **cl)
        seg(slide, fr, (-12.5, 0.0), (8.0, 0.0), name="보조선 O 수평", **cl)
        seg(slide, fr, (-17.0, self.pin[1]), (22.0, self.pin[1]), name="보조선 Oj 수평", **cl)
        seg(slide, fr, (-11.0, self.groove[1]), (22.0, self.groove[1]), name="보조선 Og 수평", **cl)

    def points(self, slide, fr, *, size=16, radius=0.7):
        for centre, name in (((0.0, 0.0), "점 O"), (self.pin, "점 Oj"), (self.groove, "점 Og")):
            circle(slide, fr, centre, radius, fill=BLACK, line=None, name=name)


DIM = {"line": BLACK, "width": 1.0, "head": True, "tail": True, "arrow": "sm"}
RADIUS = {"line": BLACK, "width": 1.0, "tail": True, "arrow": "sm"}
EXT = {"line": BLACK, "width": 0.5}


def sym_label(slide, fr, key, centre, **kw):
    kw.setdefault("name", f"기호 {key}")
    return label(slide, fr, centre, SYM[key], **kw)


# =============================================================================================
# Slides
# =============================================================================================


def _title(slide, title_runs, subtitle_runs):
    fill_runs(slide.shapes.title.text_frame.paragraphs[0], title_runs, 28)
    body = next(ph for ph in slide.placeholders if ph.placeholder_format.idx == 1)
    body.left, body.top, body.width, body.height = (
        Inches(0.22),
        Inches(0.74),
        Inches(12.89),
        Inches(0.5),
    )
    fill_runs(body.text_frame.paragraphs[0], subtitle_runs, 20)


def _summary(slide, runs, y=6.62):
    box = text_box_in(slide, 0.5, y, 12.3, 0.42, [runs], size=18, name="요약 문장")
    box.text_frame.word_wrap = True


def _table(slide, x, y, widths, rows, *, header, size=12, row_h=0.27, highlight=()):
    shape = slide.shapes.add_table(
        len(rows) + 1,
        len(widths),
        int(Inches(x)),
        int(Inches(y)),
        int(Inches(sum(widths))),
        int(Inches(row_h * (len(rows) + 1))),
    )
    table = shape.table
    for col, w in enumerate(widths):
        table.columns[col].width = int(Inches(w))
    for r in range(len(rows) + 1):
        table.rows[r].height = int(Inches(row_h))
    for col, text in enumerate(header):
        cell = table.cell(0, col)
        cell.fill.solid()
        cell.fill.fore_color.rgb = HEADER
        cell.text_frame.text = ""
        para = cell.text_frame.paragraphs[0]
        para.alignment = PP_ALIGN.CENTER
        fill_runs(para, [(text, "ko")], size)
        para.runs[0].font.bold = True
    for r, row in enumerate(rows, start=1):
        for col, runs in enumerate(row):
            cell = table.cell(r, col)
            cell.fill.solid()
            cell.fill.fore_color.rgb = UPDATED if (r - 1) in highlight else WHITE
            cell.margin_top = cell.margin_bottom = int(Inches(0.02))
            cell.text_frame.text = ""
            cell.vertical_anchor = MSO_ANCHOR.MIDDLE
            para = cell.text_frame.paragraphs[0]
            para.alignment = PP_ALIGN.CENTER if col != 1 else PP_ALIGN.LEFT
            fill_runs(para, runs, size)
    return shape


def draw_lengths(slide, mc: Machine, fr: Frame, inset_box) -> None:
    """The dimensioned machine at ``fr`` and the groove/bush inset in ``inset_box``
    (x, y, w, h in inches): radii, e, l_g, c_j on the machine; R_g, R_p, t_p, d_f, w_v in
    the inset. ``inset_box=None`` draws the machine only."""

    mc.draw(slide, fr)
    mc.centre_lines(slide, fr, top=41.0)
    mc.points(slide, fr)

    # Radii, each from its own centre.
    end = polar(mc.bore, 300.0)
    seg(slide, fr, (0.0, 0.0), end, name="치수 R_cyl", **RADIUS)
    sym_label(slide, fr, "R_cyl", polar(mc.bore + 5.0, 300.0), w=0.55)
    end = polar(mc.roller, 125.0, mc.pin)
    seg(slide, fr, mc.pin, end, name="치수 R_r", **RADIUS)
    sym_label(slide, fr, "R_r", polar(0.72 * mc.roller, 118.0, mc.pin), w=0.45)
    end = polar(mc.r_pin, 160.0, mc.pin)
    seg(slide, fr, mc.pin, end, name="치수 R_j", **RADIUS)
    sym_label(slide, fr, "R_j", polar(0.62 * mc.r_pin, 145.0, mc.pin), w=0.45)
    # Pin clearance: too small to draw, so a leader to the pin edge.
    edge = polar(mc.r_pin, 215.0, mc.pin)
    seg(
        slide,
        fr,
        (edge[0] - 9.0, edge[1] - 6.0),
        edge,
        line=BLACK,
        width=0.75,
        tail=True,
        name="지시선 c_j",
    )
    sym_label(slide, fr, "c_j", (edge[0] - 11.5, edge[1] - 7.5), w=0.4)
    # Eccentricity and lever, along the vane centre line.
    seg(slide, fr, (-15.5, 0.0), (-15.5, mc.pin[1]), name="치수 e", **DIM)
    sym_label(slide, fr, "e", (-18.0, 0.5 * mc.pin[1]), w=0.3)
    seg(slide, fr, (-12.5, 0.0), (-16.5, 0.0), **EXT)
    seg(slide, fr, (19.5, mc.pin[1]), (19.5, mc.groove[1]), name="치수 ℓg", **DIM)
    sym_label(slide, fr, "l_g", (22.5, 0.5 * (mc.pin[1] + mc.groove[1])), w=0.4)
    sym_label(slide, fr, "O", (-3.0, -2.8), size=14, w=0.3)
    sym_label(slide, fr, "O_j", (3.4, mc.pin[1] - 2.6), size=14, w=0.4)

    if inset_box is None:  # the caller draws its own inset
        return
    # Zoom frame on the groove, and the inset.
    win = (-10.5, 10.5, mc.groove[1] - 9.5, mc.groove[1] + 9.5)
    zoom = [(win[0], win[2]), (win[1], win[2]), (win[1], win[3]), (win[0], win[3])]
    freeform(
        slide,
        fr,
        zoom,
        closed=True,
        line=GREY,
        width=1.0,
        dash=MSO_LINE_DASH_STYLE.DASH,
        name="확대 영역",
    )
    box_in(slide, *inset_box, fill=WHITE, line=GREY, width=1.0, name="확대 틀")
    corner_main = fr.inches(win[1], win[3])
    seg_in(
        slide,
        corner_main,
        (inset_box[0], inset_box[1]),
        line=GREY,
        width=0.75,
        dash=MSO_LINE_DASH_STYLE.DASH,
        name="확대 연결선",
    )
    corner_main = fr.inches(win[1], win[2])
    seg_in(
        slide,
        corner_main,
        (inset_box[0], inset_box[1] + inset_box[3]),
        line=GREY,
        width=0.75,
        dash=MSO_LINE_DASH_STYLE.DASH,
        name="확대 연결선",
    )

    zx, zy = mc.groove
    zf = Frame(
        (inset_box[0] + inset_box[2] / 2, inset_box[1] + inset_box[3] / 2),
        0.122,
        anchor_mm=(zx, zy),
    )
    zwin = (zx - 11.5, zx + 11.5, zy - 10.5, zy + 10.5)
    freeform(
        slide,
        zf,
        clip_polygon(mc.material, *zwin),
        closed=True,
        fill=ROTOR_FILL,
        line=None,
        name="확대 롤러",
    )
    for edge in mc.edges:
        for run in clip_polyline(edge, *zwin):
            freeform(slide, zf, run, closed=False, width=1.5, name="확대 롤러 윤곽")
    circle(
        slide,
        zf,
        mc.groove,
        mc.r_groove,
        line=GREY,
        width=0.75,
        dash=MSO_LINE_DASH_STYLE.SQUARE_DOT,
        name="확대 홈 원",
    )
    for points, name in zip(mc.pieces, ("확대 조각 IN", "확대 조각 OUT"), strict=True):
        freeform(
            slide, zf, points, closed=True, fill=BUSH_FILL, line=BUSH_LINE, width=1.0, name=name
        )
    freeform(
        slide,
        zf,
        clip_polygon(mc.vane, *zwin),
        closed=True,
        fill=VANE,
        line=None,
        name="확대 베인 채움",
    )
    for run in clip_polyline(mc.vane, *zwin):
        freeform(slide, zf, run, closed=False, width=1.5, name="확대 베인")
    circle(slide, zf, mc.groove, 0.35, fill=BLACK, line=None, name="확대 점 Og")
    cl = {"line": GREY, "width": 0.75, "dash": MSO_LINE_DASH_STYLE.LONG_DASH_DOT}
    seg(slide, zf, (zx - 10.0, zy), (zx + 10.0, zy), name="확대 보조선", **cl)
    seg(slide, zf, (zx, zy - 10.0), (zx, zy + 10.0), name="확대 보조선", **cl)

    # Inset dimensions: groove radius, piece radius, piece thickness, flat offset, vane width.
    end = polar(mc.r_groove, 148.0, mc.groove)
    seg(slide, zf, mc.groove, end, name="치수 R_g", **RADIUS)
    sym_label(slide, zf, "R_g", (zx + 6.6, zy - 7.9), size=14, w=0.4)
    centre_in = (zx + mc.shift, zy)
    end = polar(mc.r_piece, 62.0, centre_in)
    seg(slide, zf, centre_in, end, name="치수 R_p", **RADIUS)
    sym_label(slide, zf, "R_p", (zx + 5.6, zy + 4.6), size=14, w=0.4)
    y_t = zy - 1.8
    flat_x = zx + mc.shift + mc.d_f
    arc_x = zx + mc.shift + math.sqrt(mc.r_piece**2 - 1.8**2)
    seg(slide, zf, (flat_x, y_t), (arc_x, y_t), name="치수 t_p", **DIM)
    sym_label(slide, zf, "t_p", (0.5 * (flat_x + arc_x), y_t - 1.5), size=14, w=0.35)
    y_d = zy - 1.8
    seg(slide, zf, (zx - mc.shift, y_d), (zx - mc.shift - mc.d_f, y_d), name="치수 d_f", **DIM)
    sym_label(slide, zf, "d_f", (zx - 2.0, y_d - 1.5), size=14, w=0.35)
    y_w = zy + 8.0
    seg(slide, zf, (zx - mc.half_vane, y_w), (zx + mc.half_vane, y_w), name="치수 w_v", **DIM)
    sym_label(slide, zf, "w_v", (zx, y_w + 1.5), size=14, w=0.4)
    sym_label(slide, zf, "O_g", (zx + 1.7, zy + 1.3), size=12, w=0.35)
    text_box_in(
        slide,
        inset_box[0] + 0.05,
        inset_box[1] + inset_box[3] - 0.28,
        1.6,
        0.25,
        [[("홈·부시 확대 (", "ko"), ("×2.3", "en"), (")", "ko")]],
        size=11,
        name="설명 확대",
    )


def slide_lengths(prs, layout, mc: Machine):
    slide = prs.slides.add_slide(layout)
    _title(
        slide,
        [("크랭크각 ", "ko"), ("0°", "en"), ("의 압축기 형상 — 길이 치수", "ko")],
        [
            ("실린더, 롤러, 크랭크 핀과 클리어런스, 홈과 부시 (", "ko"),
            ("2026-10-01", "en"),
            (" 도면 반영)", "ko"),
        ],
    )

    fr = Frame((2.62, 4.18), 0.052)
    draw_lengths(slide, mc, fr, (5.05, 1.45, 2.85, 2.6))

    # The note box under the inset was removed by the user (2026-10-02).

    g = mc.geo
    flat_gap, _ = film_thicknesses_m(g, mc.bush)
    rows = [
        ("R_cyl", "실린더 내경 반지름", f"{mc.bore:.1f} mm (Ø{2 * mc.bore:.1f})"),
        ("R_r", "롤러 외경 반지름", f"{mc.roller:.1f} mm (Ø{2 * mc.roller:.1f})"),
        (
            "e",
            [("크랭크축 ", "ko")]
            + SYM["O"]
            + [(" – 핀 중심 ", "ko")]
            + SYM["O_j"]
            + [(" 편심", "ko")],
            f"{mc.e:.1f} mm",
        ),
        ("l_g", [("롤러 보어 중심 – 홈 중심 ", "ko")] + SYM["O_g"], f"{mc.lever:.1f} mm"),
        ("R_j", "크랭크 핀 반지름", f"{mc.r_pin:.3f} mm (Ø{2 * mc.r_pin:.3f})"),
        ("c_j", "핀–롤러 반경 클리어런스", f"{mc.c_j * 1e3:.0f} µm"),
        ("R_g", "롤러 홈 반지름", f"{mc.r_groove:.4f} mm (Ø{2 * mc.r_groove:.3f})"),
        ("R_p", "부시 곡면 반지름", f"{mc.r_piece:.3f} mm (Ø{2 * mc.r_piece:.3f})"),
        (
            "t_p",
            [("부시 폭 (조각 두께 ", "ko")]
            + SYM["R_p"]
            + [(" − ", "up")]
            + SYM["d_f"]
            + [(")", "ko")],
            f"{mc.r_piece - mc.d_f:.3f} mm",
        ),
        ("d_f", "조각 중심 – 평면", f"{mc.d_f:.3f} mm"),
        ("w_v", "베인 두께", f"{g.vane_width_m / MM:.1f} mm"),
        (
            "H_b",
            "부시 높이 (축 방향)",
            f"{(g.cylinder_height_m - 2 * AXIAL_CLEARANCE_M) / MM:.3f} mm",
        ),
        ("H", "실린더 높이", f"{g.cylinder_height_m / MM:.1f} mm"),
        (
            "c_c",
            [("곡면 공칭 간극 ", "ko")] + SYM["R_g"] + [(" − ", "up")] + SYM["R_p"],
            f"{(mc.r_groove - mc.r_piece) * 1e3:.1f} µm",
        ),
        ("c_f", "평면 간극 (기준 위치)", f"{flat_gap * 1e6:.0f} µm"),
    ]
    updated = {4, 5, 6, 7, 9, 13, 14}
    _table(
        slide,
        8.1,
        1.42,
        (0.7, 2.75, 1.7),
        [(SYM[k], m if isinstance(m, list) else [(m, "ko")], [(val, "en")]) for k, m, val in rows],
        header=("기호", "의미", "값"),
        size=12,
        row_h=0.31,
        highlight=updated,
    )

    # Summary sentence removed by the user on this slide (2026-10-02).
    return slide


def matrix(rows):
    """An OMML matrix (``m:m``) from rows of :class:`E` cells."""

    el = _m("m")
    for row in rows:
        mr = _m("mr", el)
        for cell in row:
            _slot(mr, "e", cell)
    lin = "; ".join(", ".join(c.lin for c in row) for row in rows)
    return E([el], f"[{lin}]")


def _rot(p, angle_rad, centre=(0.0, 0.0)):
    c, s = math.cos(angle_rad), math.sin(angle_rad)
    x, y = p[0] - centre[0], p[1] - centre[1]
    return centre[0] + c * x - s * y, centre[1] + s * x + c * y


def schematic_piece(centre, radius, flat, side, tilt_deg, steps=40):
    """A half-moon piece (no fillets) for a schematic: arc of ``radius`` cut by a chord ``flat``
    from its centre on the vane side, mirrored by ``side`` and turned by ``tilt_deg``."""

    half = math.acos(flat / radius)
    local = [
        (
            radius * math.cos(-half + 2.0 * half * k / steps),
            radius * math.sin(-half + 2.0 * half * k / steps),
        )
        for k in range(steps + 1)
    ]
    local += [(flat, radius * math.sin(half)), (flat, -radius * math.sin(half))]
    pts = [(centre[0] - side * x, centre[1] + y) for x, y in local]  # flat faces the vane
    return [_rot(p, math.radians(tilt_deg), centre) for p in pts]


def slide_dof(prs, layout):
    theta_deg = 60.0
    mc = Machine(theta_deg)
    slide = prs.slides.add_slide(layout)
    _title(
        slide,
        [("9", "en"), ("자유도의 연결 — 압축기 위에서", "ko")],
        [
            ("θ", "var"),
            (" = 60°", "up"),
            (" 예시: 점들을 잇는 선이 강체·처방 운동이고, 그 사이의 간극에 힘 요소가 걸린다", "ko"),
        ],
    )

    pt_o = (0.0, 0.0)
    pt_j = mc.pin
    pt_g = mc.groove
    axis = ((pt_g[0] - pt_j[0]) / mc.lever, (pt_g[1] - pt_j[1]) / mc.lever)
    pt_c = polar(mc.bore, theta_deg)  # roller-cylinder contact, on the ray through O_j

    # ---- main drawing -----------------------------------------------------------------------
    fr = Frame((2.45, 4.12), 0.05)
    mc.draw(slide, fr, line_width=1.25)
    circle(
        slide,
        fr,
        pt_o,
        mc.e,
        line=GREY,
        width=0.75,
        dash=MSO_LINE_DASH_STYLE.DASH,
        name="보조선 핀 중심 궤적",
    )
    seg(
        slide,
        fr,
        pt_o,
        polar(44.0, 0.0),
        line=GREY,
        width=0.75,
        dash=MSO_LINE_DASH_STYLE.LONG_DASH_DOT,
        name="보조선 베인 중심선",
    )
    seg(slide, fr, pt_o, pt_j, line=BLACK, width=2.5, name="링크 크랭크 pt_o–Oj")
    seg(slide, fr, pt_j, pt_g, line=BLACK, width=2.5, name="링크 롤러 강체 pt_b–Og")
    seg(
        slide,
        fr,
        pt_j,
        pt_c,
        line=CONTACT,
        width=2.0,
        dash=MSO_LINE_DASH_STYLE.DASH,
        name="링크 시일 법선 pt_b–C",
    )
    for centre, name in ((pt_o, "점 O"), (pt_j, "점 Oj"), (pt_g, "점 Og"), (pt_c, "점 C")):
        circle(
            slide, fr, centre, 0.9, fill=BLACK if name != "점 C" else CONTACT, line=None, name=name
        )
    sym_label(slide, fr, "O", (-3.6, -2.0), size=14, w=0.3)
    label(
        slide,
        fr,
        (pt_j[0] + 8.5, pt_j[1] - 4.5),
        SYM["O_j"] + [(" ≈ ", "up"), ("O", "var"), ("b", "sub")],
        size=14,
        w=0.9,
        name="기호 O_j O_b",
    )
    sym_label(slide, fr, "O_g", (pt_g[0] - 4.0, pt_g[1] + 2.2), size=14, w=0.4)
    label(
        slide,
        fr,
        (pt_c[0] + 3.6, pt_c[1] + 2.4),
        [("C", "var")],
        size=14,
        w=0.3,
        color=CONTACT,
        name="기호 C",
    )
    label(
        slide,
        fr,
        (-6.5, 5.0),
        [("e", "var"), (", ", "up"), ("θ", "var")],
        size=12,
        w=0.5,
        name="설명 크랭크",
    )
    label(
        slide,
        fr,
        (0.5 * (pt_j[0] + pt_g[0]) - 7.5, 0.5 * (pt_j[1] + pt_g[1]) - 2.0),
        SYM["l_g"],
        size=14,
        w=0.35,
        name="설명 롤러 강체",
    )
    mid = (0.55 * pt_j[0] + 0.45 * pt_c[0], 0.55 * pt_j[1] + 0.45 * pt_c[1])
    label(
        slide,
        fr,
        (mid[0] + 1.5, mid[1] - 3.2),
        [("F", "vec"), ("seal", "rsub")],
        size=13,
        w=0.5,
        color=CONTACT,
        name="설명 시일",
    )
    label(
        slide,
        fr,
        polar(29.0, 235.0),
        [("압축실 ", "ko"), ("p", "var"), ("c", "rsub"), ("(θ)", "up")],
        size=11,
        w=1.1,
        color=DISCHARGE,
        name="설명 압축실",
    )
    label(
        slide,
        fr,
        polar(45.5, 30.0),
        [("흡입실 ", "ko"), ("p", "var"), ("s", "rsub"), ("(θ)", "up")],
        size=11,
        w=1.1,
        color=SUCTION,
        name="설명 흡입실",
    )
    seg(
        slide,
        fr,
        polar(42.5, 30.0),
        polar(37.6, 30.0),
        line=SUCTION,
        width=0.75,
        tail=True,
        name="지시선 흡입실",
    )

    # Zoom frames on the main drawing.
    def zoom_frame(centre, half_w, half_h, name):
        pts = [
            (centre[0] - half_w, centre[1] - half_h),
            (centre[0] + half_w, centre[1] - half_h),
            (centre[0] + half_w, centre[1] + half_h),
            (centre[0] - half_w, centre[1] + half_h),
        ]
        freeform(
            slide,
            fr,
            pts,
            closed=True,
            line=GREY,
            width=1.0,
            dash=MSO_LINE_DASH_STYLE.DASH,
            name=name,
        )
        return pts

    za = zoom_frame(pt_j, 17.0, 17.0, "확대 영역 A")
    zb = zoom_frame(pt_g, 10.5, 9.0, "확대 영역 B")
    label(
        slide,
        fr,
        (za[0][0] + 2.4, za[0][1] + 2.2),
        [("A", "en")],
        size=12,
        w=0.25,
        color=GREY,
        name="표지 A",
    )
    label(
        slide,
        fr,
        (zb[3][0] + 2.0, zb[3][1] - 2.0),
        [("B", "en")],
        size=12,
        w=0.25,
        color=GREY,
        name="표지 B",
    )

    # ---- inset A: crank pin and roller bore (clearance and offsets exaggerated) ---------------
    ax0, ay0, aw, ah = 4.75, 1.4, 3.35, 2.45
    box_in(slide, ax0, ay0, aw, ah, fill=WHITE, line=GREY, width=1.0, name="확대 틀 A")
    seg_in(
        slide,
        fr.inches(*za[2]),
        (ax0, ay0),
        line=GREY,
        width=0.75,
        dash=MSO_LINE_DASH_STYLE.DASH,
        name="확대 연결선 A",
    )
    fa = Frame((ax0 + 1.45, ay0 + ah / 2 + 0.1), 0.062, anchor_mm=pt_j)
    wa = (pt_j[0] - 23.0, pt_j[0] + 15.0, pt_j[1] - 18.5, pt_j[1] + 17.5)
    clearance_ex = 2.6
    e_j_ex = (1.5, -1.1)
    pt_b = (pt_j[0] + e_j_ex[0], pt_j[1] + e_j_ex[1])
    body = [
        (
            pt_b[0] + 40.0 * math.cos(2 * math.pi * k / 120),
            pt_b[1] + 40.0 * math.sin(2 * math.pi * k / 120),
        )
        for k in range(120)
    ]
    freeform(
        slide, fa, clip_polygon(body, *wa), closed=True, fill=ROTOR_FILL, line=None, name="A 롤러"
    )
    circle(
        slide,
        fa,
        pt_b,
        mc.r_pin + clearance_ex,
        fill=WHITE,
        line=BLACK,
        width=1.25,
        name="A 롤러 보어",
    )
    circle(slide, fa, pt_j, mc.r_pin, fill=PIN_FILL, line=BLACK, width=1.25, name="A 크랭크 핀")
    # Roller axis: reference direction (dashed) and the deviated one, about O_b.
    dphi_ex = math.radians(8.0)
    ref_dir = axis
    dev_dir = _rot(axis, dphi_ex)
    length = 15.5
    seg(
        slide,
        fa,
        pt_b,
        (pt_b[0] + length * ref_dir[0], pt_b[1] + length * ref_dir[1]),
        line=GREY,
        width=1.0,
        dash=MSO_LINE_DASH_STYLE.DASH,
        name="A 기준 자세",
    )
    seg(
        slide,
        fa,
        pt_b,
        (pt_b[0] + length * dev_dir[0], pt_b[1] + length * dev_dir[1]),
        line=BLACK,
        width=2.0,
        tail=True,
        name="A 실제 자세 (pt_g 방향)",
    )
    a0 = math.atan2(ref_dir[1], ref_dir[0])
    arc = [
        (
            pt_b[0] + 11.0 * math.cos(a0 + dphi_ex * k / 16),
            pt_b[1] + 11.0 * math.sin(a0 + dphi_ex * k / 16),
        )
        for k in range(17)
    ]
    freeform(slide, fa, arc, closed=False, line=BLACK, width=1.0, tail=True, name="A δφr 호")
    seg(slide, fa, pt_j, pt_b, line=FILM, width=1.75, tail=True, name="A e_j 벡터")
    circle(slide, fa, pt_j, 0.55, fill=BLACK, line=None, name="A 점 Oj")
    circle(slide, fa, pt_b, 0.55, fill=FILM, line=None, name="A 점 Ob")
    sym_label(slide, fa, "O_j", (pt_j[0] - 3.0, pt_j[1] + 2.0), size=13, w=0.35)
    label(
        slide,
        fa,
        (pt_b[0] + 1.6, pt_b[1] - 2.4),
        [("O", "var"), ("b", "sub")],
        size=13,
        w=0.35,
        color=FILM,
        name="기호 O_b",
    )
    label(
        slide,
        fa,
        (pt_j[0] - 5.2, pt_j[1] - 3.0),
        [("e", "vec"), ("j", "sub")],
        size=13,
        w=0.35,
        color=FILM,
        name="기호 e_j",
    )
    label(
        slide,
        fa,
        (
            pt_b[0] + 2.0 + 12.5 * math.cos(a0 + dphi_ex / 2) - 0.5,
            pt_b[1] + 12.5 * math.sin(a0 + dphi_ex / 2) + 0.6,
        ),
        [("δφ", "var"), ("r", "sub")],
        size=13,
        w=0.4,
        name="기호 δφ_r",
    )
    label(
        slide,
        fa,
        (pt_b[0] + length * dev_dir[0] + 3.4, pt_b[1] + length * dev_dir[1] - 0.5),
        [("→ ", "up"), ("O", "var"), ("g", "sub")],
        size=12,
        w=0.45,
        name="설명 pt_g 방향",
    )
    text_box_in(
        slide,
        ax0 + 2.42,
        ay0 + 0.08,
        0.9,
        2.3,
        [
            [("A  핀–보어", "ko")],
            [
                ("자유도 ", "ko"),
                ("e", "var"),
                ("jx", "sub"),
                (", ", "up"),
                ("e", "var"),
                ("jy", "sub"),
                (", ", "up"),
                ("δφ", "var"),
                ("r", "sub"),
            ],
            [("저널 유막", "ko")],
            [("F", "vec"), ("j", "sub"), (", ", "up"), ("M", "var"), ("fric,j", "rsub")],
            [("간극·편차 과장", "ko")],
        ],
        size=10,
        spacing=3,
        color=BLACK,
        name="설명 A",
    )

    # ---- inset B: groove and bush (clearances and offsets exaggerated) -----------------------
    bx0, by0, bw, bh = 4.75, 4.0, 3.35, 2.5
    box_in(slide, bx0, by0, bw, bh, fill=WHITE, line=GREY, width=1.0, name="확대 틀 B")
    seg_in(
        slide,
        fr.inches(*zb[1]),
        (bx0, by0),
        line=GREY,
        width=0.75,
        dash=MSO_LINE_DASH_STYLE.DASH,
        name="확대 연결선 B",
    )
    fb = Frame((bx0 + 1.22, by0 + bh / 2 + 0.05), 0.135, anchor_mm=pt_g)
    wb = (pt_g[0] - 8.9, pt_g[0] + 8.9, pt_g[1] - 8.9, pt_g[1] + 8.9)
    freeform(
        slide,
        fb,
        clip_polygon(mc.material, *wb),
        closed=True,
        fill=ROTOR_FILL,
        line=None,
        name="B 롤러",
    )
    for edge in mc.edges:
        for run in clip_polyline(edge, *wb):
            freeform(slide, fb, run, closed=False, width=1.25, name="B 롤러 윤곽")
    freeform(
        slide, fb, clip_polygon(mc.vane, *wb), closed=True, fill=VANE, line=None, name="B 베인 채움"
    )
    for xv in (-mc.half_vane, mc.half_vane):
        seg(slide, fb, (xv, wb[2]), (xv, wb[3]), line=BLACK, width=1.5, name="B 베인 면")
    pieces = {
        "IN": ((pt_g[0] + 0.75, pt_g[1] + 0.45), 1.0, 5.0),
        "OUT": ((pt_g[0] - 0.55, pt_g[1] - 0.35), -1.0, -3.0),
    }
    for key, (centre, side, tilt) in pieces.items():
        freeform(
            slide,
            fb,
            schematic_piece(centre, mc.r_groove - 1.0, 3.85, -side, tilt),
            closed=True,
            fill=BUSH_FILL,
            line=BUSH_LINE,
            width=1.0,
            name=f"B 조각 {key}",
        )
        seg(slide, fb, pt_g, centre, line=FILM, width=1.75, tail=True, name=f"B e_c {key}")
        circle(slide, fb, centre, 0.22, fill=FILM, line=None, name=f"B 점 Op {key}")
    circle(slide, fb, pt_g, 0.25, fill=BLACK, line=None, name="B 점 Og")
    sym_label(slide, fb, "O_g", (pt_g[0] - 1.4, pt_g[1] + 1.0), size=12, w=0.35)
    cin, cout = pieces["IN"][0], pieces["OUT"][0]
    label(
        slide,
        fb,
        (cin[0] + 1.9, cin[1] + 1.2),
        [("O", "var"), ("p,IN", "rsub")],
        size=12,
        w=0.55,
        color=FILM,
        name="기호 O_p,IN",
    )
    label(
        slide,
        fb,
        (cout[0] - 2.0, cout[1] - 1.3),
        [("O", "var"), ("p,OUT", "rsub")],
        size=12,
        w=0.6,
        color=FILM,
        name="기호 O_p,OUT",
    )
    label(
        slide,
        fb,
        (pt_g[0] + 2.3, pt_g[1] - 2.0),
        [("e", "vec"), ("c,", "rsub"), ("k", "sub")],
        size=12,
        w=0.45,
        color=FILM,
        name="기호 e_c,k",
    )
    label(
        slide,
        fb,
        (pt_g[0] + 5.2, pt_g[1] + 6.6),
        [("φ", "var"), ("IN", "rsub")],
        size=12,
        w=0.4,
        name="기호 φ_IN",
    )
    text_box_in(
        slide,
        bx0 + 2.47,
        by0 + 0.08,
        0.85,
        2.35,
        [
            [("B  홈–부시", "ko")],
            [
                ("자유도 ", "ko"),
                ("x", "var"),
                ("p,", "rsub"),
                ("k", "sub"),
                (", ", "up"),
                ("y", "var"),
                ("p,", "rsub"),
                ("k", "sub"),
                (", ", "up"),
                ("φ", "var"),
                ("k", "sub"),
            ],
            [("곡면 유막 ", "ko"), ("F", "vec"), ("c,", "rsub"), ("k", "sub")],
            [
                ("평면 유막 ", "ko"),
                ("N", "var"),
                ("f,", "rsub"),
                ("k", "sub"),
                (", ", "up"),
                ("M", "var"),
                ("f,", "rsub"),
                ("k", "sub"),
            ],
            [("조각끼리는 직접 연결 없음", "ko")],
        ],
        size=10,
        spacing=3,
        name="설명 B",
    )

    # ---- equations: the coupled rigid-body form the code solves ---------------------------
    def F(tag_, idx=None):
        s = u(tag_) if idx is None else cat(u(tag_ + ","), v(idx))
        return sub(bv("F"), s)

    def M(tag_, idx=None):
        s = u(tag_) if idx is None else cat(u(tag_ + ","), v(idx))
        return sub(v("M"), s)

    def f_tot():
        return subsup(bv("F"), cat(u("c,"), v("k")), u("tot"))

    def rx():
        return sub(v("r"), v("x"))

    def ry():
        return sub(v("r"), v("y"))

    def big_eq():
        mtx = paren(
            matrix(
                [
                    [v("m"), u("0"), cat(u("−"), v("m"), ry())],
                    [u("0"), v("m"), cat(v("m"), rx())],
                    [cat(u("−"), v("m"), ry()), cat(v("m"), rx()), sub(v("I"), v("P"))],
                ]
            ),
            "[",
            "]",
        )
        acc_ = paren(
            matrix([[sub(v("a"), u("P,x"))], [sub(v("a"), u("P,y"))], [ddot(v("φ"))]]), "[", "]"
        )
        rhs = paren(
            matrix(
                [
                    [cat(sub(v("F"), v("x")), u(" + "), v("m"), sup(dot(v("φ")), u("2")), rx())],
                    [cat(sub(v("F"), v("y")), u(" + "), v("m"), sup(dot(v("φ")), u("2")), ry())],
                    [sub(v("M"), v("P"))],
                ]
            ),
            "[",
            "]",
        )
        return cat(mtx, acc_, u(" = "), rhs)

    lines = [
        [
            (
                "t",
                [
                    ("세 물체 모두: 기준점 ", "ko"),
                    ("P", "var"),
                    (" 에 대해 쓴 강체 식 (", "ko"),
                    ("r", "vec"),
                    (" = ", "up"),
                    ("G", "var"),
                    (" − ", "up"),
                    ("P", "var"),
                    (", 질량중심 ", "ko"),
                    ("G", "var"),
                    (")", "ko"),
                ],
            )
        ],
        [("m", big_eq)],
        [
            (
                "t",
                [
                    ("롤러  ", "ko"),
                    ("P", "var"),
                    (" = ", "up"),
                    ("O", "var"),
                    ("b", "sub"),
                    (",  |", "up"),
                    ("r", "vec"),
                    ("| = 2.13 mm", "up"),
                ],
            )
        ],
        [
            (
                "m",
                lambda: cat(
                    bv("F"),
                    u(" = "),
                    F("gas"),
                    u(" + "),
                    sub(bv("F"), v("j")),
                    u(" − "),
                    nary("∑", f_tot(), v("k"), None, True),
                    u(" + "),
                    F("seal"),
                ),
            )
        ],
        [
            (
                "m",
                lambda: cat(
                    sub(v("M"), v("P")),
                    u(" = "),
                    M("gas"),
                    u(" + "),
                    M("fric,j"),
                    u(" + "),
                    M("seal"),
                    u(" − "),
                    nary("∑", M("sh", "k"), v("k"), None, True),
                ),
            )
        ],
        [
            (
                "m",
                lambda: cat(
                    u("          + "),
                    nary(
                        "∑",
                        sub(
                            paren(
                                cat(
                                    paren(cat(sub(v("O"), v("g")), u(" − "), sub(v("O"), v("b")))),
                                    u(" × "),
                                    paren(cat(u("−"), f_tot())),
                                ),
                                "[",
                                "]",
                            ),
                            v("z"),
                        ),
                        v("k"),
                        None,
                        True,
                    ),
                ),
            )
        ],
        [
            ("t", [("→ 상태는 처방 운동에서의 편차:  ", "ko")]),
            (
                "m",
                lambda: cat(
                    ddot(sub(bv("e"), v("j"))),
                    u(" = "),
                    sub(bv("a"), sub(v("O"), v("b"))),
                    u(" + "),
                    sup(v("ω"), u("2")),
                    sub(v("O"), v("j")),
                    u(",   "),
                    ddot(sub(v("δφ"), v("r"))),
                    u(" = "),
                    ddot(v("φ")),
                    u(" − "),
                    sub(ddot(v("φ")), u("ref")),
                    u("(θ)"),
                ),
            ),
        ],
        [
            (
                "t",
                [
                    ("조각 ", "ko"),
                    ("k", "var"),
                    ("  ", "up"),
                    ("P", "var"),
                    (" = ", "up"),
                    ("O", "var"),
                    ("p,", "rsub"),
                    ("k", "sub"),
                    (",  |", "up"),
                    ("r", "vec"),
                    ("| = 5.63 mm,  상태 = 절대 좌표", "ko"),
                ],
            )
        ],
        [
            (
                "m",
                lambda: cat(
                    bv("F"),
                    u(" = "),
                    F("c", "k"),
                    u(" + "),
                    F("asp,c", "k"),
                    u(" + "),
                    paren(
                        cat(
                            sub(v("N"), cat(u("f,"), v("k"))),
                            u(" + "),
                            sub(v("F"), cat(u("asp,f,"), v("k"))),
                        )
                    ),
                    sub(bv("û"), v("k")),
                    u(" + "),
                    F("gas,p", "k"),
                    u(" + "),
                    F("fric", "k"),
                ),
            )
        ],
        [
            (
                "m",
                lambda: cat(
                    sub(v("M"), v("P")),
                    u(" = "),
                    M("f", "k"),
                    u(" + "),
                    M("asp", "k"),
                    u(" + "),
                    M("gas,p", "k"),
                    u(" + "),
                    M("fric", "k"),
                ),
            )
        ],
    ]
    box, fbk = math_box_in(slide, 8.3, 1.4, 4.85, 5.1, lines, size=11, name="운동방정식", spacing=3)
    wrap_math(box, fbk)

    _summary(
        slide,
        [
            ("롤러는 식 ", "ko"),
            ("3", "en"),
            ("개(병진 ", "ko"),
            ("2", "en"),
            (" + 회전 ", "ko"),
            ("1", "en"),
            (")를 한 번에 풀고 처방 운동을 빼서 편차 ", "ko"),
            ("e", "vec"),
            ("j", "sub"),
            (", ", "up"),
            ("δφ", "var"),
            ("r", "sub"),
            ("를 적분한다. 조각은 절대 좌표 그대로 푼다.", "ko"),
        ],
    )
    return slide


def slide_ports(prs, layout, mc: Machine):
    slide = prs.slides.add_slide(layout)
    _title(
        slide,
        [("포트 각도, 챔버 체적과 압력", "ko")],
        [
            ("흡입·토출 포트 각도 ", "ko"),
            ("4", "en"),
            ("개, 크랭크각별 체적 공식과 포트 시간 압력 규칙", "ko"),
        ],
    )

    fr = Frame((2.4, 3.08), 0.03)
    mc.draw(slide, fr, line_width=1.0)
    radial = {"line": GREY, "width": 0.75, "dash": MSO_LINE_DASH_STYLE.DASH}
    seg(
        slide,
        fr,
        (0.0, 0.0),
        (0.0, 53.0),
        line=GREY,
        width=0.75,
        dash=MSO_LINE_DASH_STYLE.LONG_DASH_DOT,
        name="보조선 베인 중심선",
    )
    for angle, name in ((mc.a_s, "θs"), (mc.a_c, "θc"), (mc.dis_shut, "θr"), (mc.dis_open, "Δθd")):
        seg(slide, fr, polar(20.0, angle), polar(52.0, angle), name=f"보조선 {name}", **radial)

    def angle_dim(radius, start, end, colour, name):
        freeform(
            slide,
            fr,
            arc_mm(radius, start, end, 32),
            closed=False,
            line=colour,
            width=1.25,
            head=True,
            tail=True,
            arrow="sm",
            name=name,
        )

    angle_dim(42.0, 0.0, mc.a_s, SUCTION, "치수 θs")
    angle_dim(50.0, 0.0, mc.a_c, SUCTION, "치수 θc")
    angle_dim(42.0, mc.dis_shut, 0.0, DISCHARGE, "치수 θr")
    angle_dim(50.0, mc.dis_open, mc.dis_shut, DISCHARGE, "치수 Δθd")
    sym_label(slide, fr, "theta_s", polar(46.5, 0.5 * mc.a_s), size=13, w=0.33, color=SUCTION)
    sym_label(slide, fr, "theta_c", polar(56.5, 0.5 * mc.a_c), size=13, w=0.33, color=SUCTION)
    sym_label(
        slide, fr, "theta_r", polar(46.5, 0.5 * mc.dis_shut), size=13, w=0.33, color=DISCHARGE
    )
    sym_label(
        slide,
        fr,
        "dtheta_d",
        polar(57.0, 0.5 * (mc.dis_open + mc.dis_shut)),
        size=13,
        w=0.45,
        color=DISCHARGE,
    )
    label(
        slide,
        fr,
        polar(49.0, 45.0),
        [("흡입", "ko")],
        size=12,
        w=0.5,
        color=SUCTION,
        name="설명 흡입 포트",
    )
    label(
        slide,
        fr,
        polar(49.0, -42.0),
        [("토출", "ko")],
        size=12,
        w=0.5,
        color=DISCHARGE,
        name="설명 토출 포트",
    )
    freeform(
        slide,
        fr,
        arc_mm(24.0, 155.0, 205.0, 24),
        closed=False,
        line=BLACK,
        width=1.0,
        tail=True,
        name="회전 방향",
    )
    sym_label(slide, fr, "theta", (0.0, -18.0), size=13, w=0.3)

    if GIF.exists():
        width = 4.1
        top = 4.55
        text_box_in(
            slide,
            0.3,
            top - 0.24,
            4.1,
            0.22,
            [
                [
                    ("크랭크각에 따른 챔버 압력 (", "ko"),
                    ("results/rotor_motion/mechanism.gif", "en"),
                    (")", "ko"),
                ]
            ],
            size=10,
            name="캡션 애니메이션",
        )
        pic = slide.shapes.add_picture(
            str(GIF), int(Inches(0.3)), int(Inches(top)), width=int(Inches(width))
        )
        pic.name = "챔버 압력 애니메이션"

    def Rc():
        return sub(v("R"), u("cyl"))

    def Rr():
        return sub(v("R"), v("r"))

    vol = [
        [
            (
                "t",
                [
                    (
                        "① 모델이 쓰는 체적: 실제 윤곽(롤러 챔버 쪽 개구·부시·베인)의 격자 적분, ",
                        "ko",
                    ),
                    ("k", "var"),
                    (" ∈ {s, c}", "up"),
                ],
            )
        ],
        [
            (
                "m",
                lambda: cat(
                    sub(v("V"), v("k")),
                    u("(θ) = "),
                    nary(
                        "∬",
                        cat(
                            sub(v("h"), u("ax")), u("("), v("x"), u(", "), v("y"), u(") d"), v("A")
                        ),
                        cat(sub(v("A"), v("k")), u("(θ)")),
                    ),
                ),
            )
        ],
        [("t", [("② 원형 롤러 근사 (해석식, 참고; 총 체적 차이 −2.3 %)", "ko")])],
        [
            (
                "m",
                lambda: cat(
                    sub(v("A"), u("s")),
                    u("(θ) = "),
                    v("F"),
                    u("(θ) − "),
                    subsup(v("A"), u("strip"), u("+")),
                    u(",    "),
                    sub(v("A"), u("c")),
                    u("(θ) = π"),
                    paren(cat(sup(Rc(), u("2")), u(" − "), sup(Rr(), u("2")))),
                    u(" − "),
                    v("F"),
                    u("(θ) − "),
                    subsup(v("A"), u("strip"), u("−")),
                ),
            )
        ],
        [
            (
                "m",
                lambda: cat(
                    v("F"),
                    u("(ψ) = "),
                    frac(u("1"), u("2")),
                    paren(cat(sup(Rc(), u("2")), u(" − "), sup(Rr(), u("2")))),
                    v("ψ"),
                    u(" − "),
                    frac(u("1"), u("4")),
                    sup(v("e"), u("2")),
                    u("sin 2"),
                    v("ψ"),
                    u(" − "),
                    frac(u("1"), u("2")),
                    v("e"),
                    u(" sin "),
                    v("ψ"),
                    sqrt(
                        cat(
                            sup(Rr(), u("2")),
                            u(" − "),
                            sup(v("e"), u("2")),
                            sup(u("sin"), u("2")),
                            v("ψ"),
                        )
                    ),
                    u(" − "),
                    frac(u("1"), u("2")),
                    sup(Rr(), u("2")),
                    u("arcsin"),
                    paren(frac(cat(v("e"), u(" sin "), v("ψ")), Rr())),
                ),
            )
        ],
    ]
    box, fb = math_box_in(slide, 4.65, 1.38, 8.5, 1.95, vol, size=13, name="체적 공식", spacing=2)
    wrap_math(box, fb)

    def Vs(arg):
        return cat(sub(v("V"), u("s")), u(f"({arg})"))

    def Vc(arg):
        return cat(sub(v("V"), u("c")), u(f"({arg})"))

    def poly(p, num, den):
        return cat(p, sup(paren(frac(num, den), "[", "]"), v("n")))

    def P(tag_):
        return sub(v("p"), u(tag_))

    def iv(name, lo, hi):
        """Phase name in Korean, then its crank-angle interval typeset as mathematics."""

        return (
            "t",
            [(name + "  ", "ko"), ("[", "up")]
            + lo
            + [(", ", "up")]
            + hi
            + [(")", "up"), (":   ", "up")],
        )

    th = [("θ", "var")]
    two_pi = [("2π", "up")]

    def ang(tag_):
        return th + [(tag_, "rsub")]

    def minus(*parts):
        return two_pi + [(" − ", "up")] + list(parts)

    pres = [
        [
            (
                "t",
                [
                    ("포트 시간 압력 규칙 (", "ko"),
                    ("θ", "var"),
                    (" ∈ [0, 2π)", "up"),
                    (", 절대압)", "ko"),
                ],
            )
        ],
        [
            (
                "t",
                ang("s")
                + [(f" = {mc.a_s:.1f}°, ", "up")]
                + ang("c")
                + [(f" = {mc.a_c:.1f}°, ", "up"), ("Δ", "up")]
                + ang("d")
                + [(f" = {mc.a_d:.1f}°, ", "up")]
                + ang("r")
                + [(f" = {mc.a_r:.1f}°, ", "up"), ("α", "var"), ("so", "rsub"), (" = 5.96°", "up")],
            )
        ],
        [
            (
                "t",
                [
                    ("p", "var"),
                    ("suc", "rsub"),
                    (" = 0.82 MPa, ", "up"),
                    ("p", "var"),
                    ("dis", "rsub"),
                    (" = 3.24 MPa, ", "up"),
                    ("n", "var"),
                    (" = 1.07, ", "up"),
                    ("f", "var"),
                    ("v", "sub"),
                    (" = 0.05  →  ", "up"),
                ]
                + ang("vo")
                + [
                    (" ≈ 227°, ", "up"),
                    ("p", "var"),
                    ("0", "rsub"),
                    (" ≈ 10 MPa", "up"),
                    (" (누설 무시 상한), 간극 체적 0.165 cm³", "ko"),
                ],
            )
        ],
        [
            iv("재팽창", [("0", "up")], ang("s")),
            (
                "m",
                lambda: cat(
                    P("s"),
                    u(" = max"),
                    paren(cat(P("suc"), u(", "), poly(P("0"), Vc("2π − α_so"), Vs("θ"))), "[", "]"),
                ),
            ),
        ],
        [iv("흡입", ang("s"), two_pi), ("m", lambda: cat(P("s"), u(" = "), P("suc")))],
        [
            iv("압축", ang("c"), ang("vo")),
            ("m", lambda: cat(P("c"), u(" = "), poly(P("suc"), Vc("θ_c"), Vc("θ")))),
        ],
        [iv("토출", ang("vo"), minus(*ang("r"))), ("m", lambda: cat(P("c"), u(" = "), P("dis")))],
        [
            iv("재압축", minus(*ang("r")), minus(("α", "var"), ("so", "rsub"))),
            ("m", lambda: cat(P("c"), u(" = "), poly(P("dis"), Vc("2π − θ_r"), Vc("θ")))),
        ],
        [
            ("t", [("밸브 개방각 ", "ko")] + ang("vo") + [(" (이분법):   ", "ko")]),
            (
                "m",
                lambda: cat(
                    poly(P("suc"), Vc("θ_c"), Vc("θ_vo")),
                    u(" = "),
                    P("open"),
                    u(" = (1 + "),
                    sub(v("f"), v("v")),
                    u(")"),
                    P("dis"),
                ),
            ),
        ],
        [
            ("t", [("잔류 압력:   ", "ko")]),
            ("m", lambda: cat(P("0"), u(" = "), poly(P("dis"), Vc("2π − θ_r"), Vc("2π − α_so")))),
        ],
    ]
    box, fb = math_box_in(slide, 4.65, 3.4, 8.5, 3.15, pres, size=11, name="압력 규칙", spacing=1)
    wrap_math(box, fb)

    _summary(
        slide,
        [
            (
                "체적은 실제 윤곽에서 격자로 적분하고, 압력은 포트가 열리고 닫히는 각도에서 "
                "단계가 바뀌며 각 단계 안에서는 폴리트로프 ",
                "ko",
            ),
            ("pV", "var"),
            ("n", "sup"),
            (" = const", "en"),
            ("를 따른다.", "ko"),
        ],
    )
    return slide


def _drop_template_slides(prs) -> None:
    id_list = prs.slides._sldIdLst
    for slide_id in list(id_list):
        prs.part.drop_rel(slide_id.rId)
        id_list.remove(slide_id)


def build() -> Path:
    prs = Presentation(str(TEMPLATE))
    _drop_template_slides(prs)
    layout = next(lay for lay in prs.slide_layouts if lay.name == "Title Subtitle Content")
    mc = Machine()
    slide_lengths(prs, layout, mc)
    slide_dof(prs, layout)
    slide_ports(prs, layout, mc)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    try:
        prs.save(str(OUT))
        return OUT
    except PermissionError:
        # The deck is open in PowerPoint (Windows locks it); write beside it instead.
        alt = OUT.with_name(OUT.stem + "_new.pptx")
        prs.save(str(alt))
        return alt


def main() -> int:
    print(f"wrote {build()}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
