"""Build the model-overview deck on the lab template: the theoretical model, then the numerical one.

The request was an overview that explains *building the theoretical model* and *building the
numerical (analysis) model* separately. They are the same model at two levels: the first fixes
what is solved -- bodies, assumptions, governing equations, boundary conditions, force laws --
and the second fixes how it is solved -- state form, time integration, spatial discretisation,
force assembly, verification. The deck keeps the two in separate parts.

Content comes from ``PHYSICS.md``, ``docs/workflow.md``, ``docs/discretization.md``,
``docs/contact_models.md``, ``docs/notation.md``, ``docs/explicit_integrator_study_2026-10.md``
and ``CHANGES.md``; symbols follow ``docs/notation.md``. Format follows
``Lab_Presentation_format_New_20240509.pptx`` (title-slide layout, then "Title Subtitle Content"
slides, Arial / 맑은 고딕 text, symbols in Times New Roman, longer equations as Equation-tool
objects, each slide closing on a summary sentence). Helpers come from ``make_geometry_deck`` and
``make_integrator_deck``.

Usage::

    python scripts/make_model_overview_deck.py
"""

from __future__ import annotations

import re
import sys
from pathlib import Path

from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.shapes import MSO_SHAPE
from pptx.enum.text import MSO_ANCHOR, PP_ALIGN
from pptx.util import Inches, Pt

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

from make_geometry_deck import (  # noqa: E402
    BLACK,
    CONTACT,
    DISCHARGE,
    FILM,
    GREY,
    TEMPLATE,
    WHITE,
    Frame,
    Machine,
    _drop_template_slides,
    _summary,
    _table,
    _title,
    box_in,
    bv,
    cat,
    ddot,
    dot,
    fill_runs,
    frac,
    nary,
    paren,
    seg_in,
    sqrt,
    sub,
    subsup,
    sup,
    text_box_in,
    u,
    v,
)
from make_integrator_deck import LAB, equations, matrix, panel  # noqa: E402

OUT = ROOT / "docs" / "decks" / "model_overview_2026-10.pptx"

THEORY = LAB  # the template's speaker colour
NUMERIC = RGBColor(0xB4, 0x5F, 0x06)
THEORY_TINT = RGBColor(0xE3, 0xF0, 0xF4)
NUMERIC_TINT = RGBColor(0xFA, 0xEE, 0xE0)
GAS = RGBColor(0xC9, 0x8A, 0x1C)
GAS_TINT = RGBColor(0xFB, 0xF3, 0xE2)
FILM_TINT = RGBColor(0xE4, 0xEE, 0xF8)
CONTACT_TINT = RGBColor(0xF7, 0xE6, 0xE3)
BODY_TINT = RGBColor(0xE9, 0xEC, 0xEF)
EOM_TINT = RGBColor(0xE4, 0xF1, 0xE8)
EOM = RGBColor(0x2E, 0x7D, 0x4F)

_HANGUL = re.compile(r"[ᄀ-ᇿ㄰-㆏가-힣]")
#: Capital Greek is set upright, as in LaTeX.
_UPRIGHT_GREEK = set("ΓΔΘΛΞΠΣΦΨΩ")
#: Multi-letter subscripts that are products of variables, not words (docs/notation.md).
_VARIABLE_SUBS = {"jx", "jy"}


def _sub_runs(body: str):
    """A subscript split at commas: single letters italic, words upright (notation.md §8)."""

    runs = []
    for k, token in enumerate(body.split(",")):
        if k:
            runs.append((",", "rsub"))
        italic = (len(token) == 1 and token.isalpha()) or token in _VARIABLE_SUBS
        runs.append((token, "sub" if italic else "rsub"))
    return runs


#: LaTeX names written in the slide text, turned into the characters the slide shows.
_MACROS = (
    ("\\dot{\\b{s}}", "\\b{ṡ}"),
    ("\\dot\\varepsilon", "ε̇"),
    ("\\ddot\\varphi", "φ̈"),
    ("\\dot\\varphi", "φ̇"),
    ("\\dot\\omega", "ω̇"),
    ("\\dot y", "ẏ"),
    ("\\sum", "∑"),
    ("\\nabla", "∇"),
    ("\\kappa", "κ"),
    ("\\epsilon", "ε"),
    ("\\rho", "ρ"),
    ("\\tau", "τ"),
    ("\\hat u", "û"),
    ("\\max", "\\r{max}"),
    ("\\min", "\\r{min}"),
    ("\\gamma", "γ"),
    ("\\psi", "ψ"),
    ("\\ell", "ℓ"),
    ("\\pm", "±"),
    ("\\to", " → "),
    ("\\varepsilon", "ε"),
    ("\\varphi", "φ"),
    ("\\theta", "θ"),
    ("\\omega", "ω"),
    ("\\Omega", "Ω"),
    ("\\Lambda", "Λ"),
    ("\\Delta", "Δ"),
    ("\\delta", "δ"),
    ("\\sigma", "σ"),
    ("\\alpha", "α"),
    ("\\beta", "β"),
    ("\\eta", "η"),
    ("\\mu", "μ"),
    ("\\xi", "ξ"),
    ("\\cos", "\\r{cos }"),
    ("\\sin", "\\r{sin }"),
    ("\\approx", " ≈ "),
    ("\\times", "×"),
    ("\\le", " ≤ "),
    ("\\ge", " ≥ "),
    ("\\,", " "),
)


def _expand(math: str) -> str:
    for name, char in _MACROS:
        math = math.replace(name, char)
    return math


def rich(text: str):
    """Plain runs from light markup: ``$...$`` is mathematics, the rest is prose.

    Inside ``$``: letters italic, everything else upright; ``_{..}`` / ``_x`` subscript (split
    at commas, single letters italic), ``^{..}`` / ``^x`` superscript, ``\\b{..}`` bold italic
    (vectors), ``\\r{..}`` upright text, and the LaTeX names in ``_MACROS``. Outside ``$``:
    Hangul in 맑은 고딕, the rest in Arial.
    """

    runs: list[tuple[str, str]] = []
    for k, part in enumerate(text.split("$")):
        if not part:
            continue
        if k % 2 == 1:
            part = _expand(part)
        if k % 2 == 0:
            for chunk in re.findall(
                r"[ᄀ-ᇿ㄰-㆏가-힣\s]+|[^ᄀ-ᇿ"
                r"㄰-㆏가-힣]+",
                part,
            ):
                runs.append((chunk, "ko" if _HANGUL.search(chunk) else "en"))
            continue
        i = 0
        while i < len(part):
            ch = part[i]
            if ch in "_^":
                if part[i + 1] == "{":
                    j = part.index("}", i)
                    body = part[i + 2 : j]
                    i = j + 1
                else:
                    body = part[i + 1]
                    i += 2
                if ch == "^":
                    runs.append((body, "sup"))
                else:
                    runs.extend(_sub_runs(body))
                continue
            if part.startswith("\\b{", i) or part.startswith("\\r{", i):
                j = part.index("}", i)
                runs.append((part[i + 3 : j], "vec" if part[i + 1] == "b" else "up"))
                i = j + 1
                continue
            runs.append((ch, "var" if ch.isalpha() and ch not in _UPRIGHT_GREEK else "up"))
            i += 1
    merged: list[tuple[str, str]] = []
    for text_, kind in runs:
        if merged and merged[-1][1] == kind and kind in ("up", "ko", "en"):
            merged[-1] = (merged[-1][0] + text_, kind)
        else:
            merged.append((text_, kind))
    return merged


# ---- layout helpers ----------------------------------------------------------------------------


def prose(slide, x, y, w, h, items, *, size=16, name=None, spacing=5):
    """``items``: ``("h", text)`` heading (bold, +2 pt), ``("p", text)`` body, ``("w", text)``
    warning (orange), ``("b", text)`` bullet body."""

    box = text_box_in(
        slide, x, y, w, h, [rich(t) for _, t in items], size=size, name=name, spacing=spacing
    )
    for para, (kind, _) in zip(box.text_frame.paragraphs, items, strict=True):
        if kind == "b":
            _bullet(para)
        for run in para.runs:
            if kind == "h":
                run.font.bold = True
                run.font.size = Pt(size + 2)
            elif kind == "w":
                run.font.color.rgb = DISCHARGE
    return box


def _bullet(para, char="•"):
    from lxml import etree
    from pptx.oxml.ns import qn

    ppr = para._p.get_or_add_pPr()
    ppr.set("marL", str(int(Inches(0.22))))
    ppr.set("indent", str(-int(Inches(0.22))))
    for tag in ("a:buNone", "a:buChar", "a:buAutoNum"):
        for old in ppr.findall(qn(tag)):
            ppr.remove(old)
    etree.SubElement(ppr, qn("a:buFont")).set("typeface", "Arial")
    etree.SubElement(ppr, qn("a:buChar")).set("char", char)


def card(
    slide,
    x,
    y,
    w,
    h,
    head,
    lines=(),
    *,
    fill=BODY_TINT,
    edge=GREY,
    size=14,
    head_size=None,
    head_color=None,
    align=PP_ALIGN.LEFT,
    anchor=MSO_ANCHOR.TOP,
    name=None,
):
    """A rounded box whose own text frame carries a bold heading and body lines."""

    shape = box_in(
        slide,
        x,
        y,
        w,
        h,
        shape=MSO_SHAPE.ROUNDED_RECTANGLE,
        fill=fill,
        line=edge,
        width=1.25,
        name=name or f"상자 {head[:12]}",
    )
    shape.adjustments[0] = 0.08
    frame = shape.text_frame
    frame.word_wrap = True
    frame.vertical_anchor = anchor
    frame.margin_left = frame.margin_right = int(Inches(0.12))
    frame.margin_top = frame.margin_bottom = int(Inches(0.07))
    para = frame.paragraphs[0]
    para.alignment = align
    fill_runs(para, rich(head), head_size or size + 2)
    for run in para.runs:
        run.font.bold = True
        if head_color is not None:
            run.font.color.rgb = head_color
    for line in lines:
        p = frame.add_paragraph()
        p.alignment = align
        p.space_before = Pt(2)
        fill_runs(p, rich(line), size)
    return shape


def arrow(slide, p0, p1, *, color=GREY, width=1.5, name="화살표"):
    return seg_in(slide, p0, p1, line=color, width=width, tail=True, arrow="med", name=name)


def chip(slide, part):
    """The part marker in the top-right corner of every content slide."""

    text, colour = ("이론 모델", THEORY) if part == 1 else ("수치해석 모델", NUMERIC)
    shape = box_in(
        slide,
        11.15,
        0.2,
        1.95,
        0.4,
        shape=MSO_SHAPE.ROUNDED_RECTANGLE,
        fill=colour,
        line=None,
        name="부분 표시",
    )
    shape.adjustments[0] = 0.5
    frame = shape.text_frame
    frame.margin_top = frame.margin_bottom = 0
    frame.vertical_anchor = MSO_ANCHOR.MIDDLE
    para = frame.paragraphs[0]
    para.alignment = PP_ALIGN.CENTER
    fill_runs(para, [(text, "ko")], 14, color=WHITE)
    para.runs[0].font.bold = True


def content_slide(prs, layout, part, title, subtitle):
    slide = prs.slides.add_slide(layout)
    _title(slide, rich(title), rich(subtitle))
    chip(slide, part)
    return slide


def source(slide, text, *, y=6.3):
    text_box_in(
        slide,
        6.6,
        y,
        6.55,
        0.28,
        [rich(text)],
        size=11,
        align=PP_ALIGN.RIGHT,
        color=GREY,
        name="출처",
    )


# ---- equation shorthand (docs/notation.md) -----------------------------------------------------


def F(*subs):
    return sub(bv("F"), _osub(*subs))


def M(*subs):
    return sub(v("M"), _osub(*subs))


def _osub(*parts):
    """An equation subscript: single letters italic, words upright, joined by commas."""

    out = []
    for k, p in enumerate(parts):
        if k:
            out.append(u(","))
        out.append(v(p) if len(p) == 1 or p in _VARIABLE_SUBS else u(p))
    return cat(*out)


def d_dx(body, var="ξ"):
    return cat(frac(u("d"), cat(u("d"), v(var))), paren(body))


# ---- slides --------------------------------------------------------------------------------------


def title_slide(prs):
    slide = prs.slides.add_slide(prs.slide_layouts[1])  # "Blank", as the template's title slides
    box_in(
        slide,
        0.0,
        0.0,
        13.333,
        3.87,
        shape=MSO_SHAPE.RECTANGLE,
        fill=RGBColor(0xF4, 0xF6, 0xF8),
        line=None,
        name="표지 그림 영역",
    )
    Machine(0.0).draw(slide, Frame((10.6, 1.98), 0.042), line_width=1.0)
    for k, (head, colour, tint) in enumerate(
        (
            ("이론 모델: 무엇을 푸는가", THEORY, THEORY_TINT),
            ("수치해석 모델: 어떻게 푸는가", NUMERIC, NUMERIC_TINT),
        )
    ):
        card(
            slide,
            0.67 + 4.25 * k,
            1.5,
            3.85,
            0.75,
            head,
            fill=tint,
            edge=colour,
            size=16,
            head_color=colour,
            anchor=MSO_ANCHOR.MIDDLE,
            align=PP_ALIGN.CENTER,
            name=f"표지 구분 {k + 1}",
        )
    arrow(slide, (4.55, 1.875), (4.89, 1.875), color=GREY, width=2.0, name="표지 화살표")
    text_box_in(
        slide,
        0.67,
        4.12,
        12.0,
        0.8,
        [[("롤러–스윙 부시 연성 모델의 구축", "ko")]],
        size=36,
        name="표지 제목",
    )
    text_box_in(
        slide,
        0.67,
        4.95,
        11.5,
        0.5,
        [rich("이론 모델(지배방정식·경계조건·힘 법칙)과 수치해석 모델(이산화·적분·검증)")],
        size=18,
        name="표지 부제",
    )
    box = text_box_in(slide, 0.67, 5.58, 6.0, 0.4, [[("이름", "ko")]], size=18, name="발표자")
    for run in box.text_frame.paragraphs[0].runs:
        run.font.bold = True
        run.font.underline = True
        run.font.color.rgb = LAB
    text_box_in(
        slide,
        0.67,
        6.0,
        6.5,
        0.7,
        [[("Applied Fluid Mechanics Lab", "en")], [("Mechanical Engineering, KAIST", "en")]],
        size=16,
        name="소속",
    )
    text_box_in(
        slide,
        7.17,
        6.3,
        5.5,
        0.5,
        [[("mochi 모델 개요 | 2026-10-04", "ko")]],
        size=16,
        align=PP_ALIGN.RIGHT,
        name="행사와 날짜",
    )


def slide_two_levels(prs, layout):
    slide = prs.slides.add_slide(layout)
    _title(
        slide,
        rich("모델 구축의 두 단계"),
        rich("같은 모델을 두 층위로 나눈다: 무엇을 푸는가, 그리고 어떻게 푸는가"),
    )
    columns = (
        (
            "이론 모델 구축",
            THEORY,
            THEORY_TINT,
            [
                "해석 대상과 가정: 물체, 범위, 단순화",
                "자유도와 기준 운동: 9-DOF, 처방 크랭크각",
                "하중 경로: 어떤 힘이 어느 물체에 걸리는가",
                "챔버 압력과 가스 하중",
                "유막: 1-D Reynolds, 경계조건, 캐비테이션",
                "접촉과 마찰: Greenwood–Tripp, Hertz",
                "운동방정식",
            ],
            "산출물: 연속 방정식계 (미분·적분 방정식)",
        ),
        (
            "수치해석 모델 구축",
            NUMERIC,
            NUMERIC_TINT,
            [
                "상태방정식: 18상태 1차 ODE, 사전 계산 표",
                "시간 적분: 가변 차수·가변 스텝 BDF(NDF)",
                "공간 이산화: 유한체적 1-D Reynolds",
                "압력장에서 힘으로: 구적과 폐형식",
                "우변 한 번의 계산 순서",
                "검증과 수렴",
            ],
            "산출물: 계산 가능한 이산계와 코드, 수렴이 확인된 결과",
        ),
    )
    for k, (head, colour, tint, items, product) in enumerate(columns):
        x = 0.5 + 6.5 * k
        card(
            slide,
            x,
            1.45,
            5.85,
            0.6,
            head,
            fill=colour,
            edge=colour,
            size=20,
            head_color=WHITE,
            anchor=MSO_ANCHOR.MIDDLE,
            align=PP_ALIGN.CENTER,
            name=f"단계 제목 {k + 1}",
        )
        box_in(
            slide,
            x,
            2.15,
            5.85,
            3.55,
            shape=MSO_SHAPE.ROUNDED_RECTANGLE,
            fill=tint,
            line=None,
            name=f"단계 패널 {k + 1}",
        ).adjustments[0] = 0.04
        prose(
            slide,
            x + 0.25,
            2.3,
            5.4,
            3.3,
            [("b", t) for t in items],
            size=16,
            name=f"단계 목록 {k + 1}",
            spacing=6,
        )
        text_box_in(
            slide,
            x,
            5.82,
            5.85,
            0.4,
            [rich(product)],
            size=16,
            color=colour,
            name=f"단계 산출물 {k + 1}",
        )
    arrow(slide, (6.38, 3.9), (6.97, 3.9), color=GREY, width=2.5, name="단계 화살표")
    text_box_in(
        slide,
        6.0,
        3.35,
        1.35,
        0.5,
        [[("이산화", "ko")]],
        size=12,
        align=PP_ALIGN.CENTER,
        color=GREY,
        name="화살표 설명",
    )
    _summary(
        slide,
        rich(
            "같은 모델이다. 이론 모델이 방정식을 정하고, "
            "수치해석 모델이 그것을 계산 가능한 형태로 바꾼다."
        ),
    )


def divider(prs, part, title, lead, topics):
    slide = prs.slides.add_slide(prs.slide_layouts[1])
    colour, tint = (THEORY, THEORY_TINT) if part == 1 else (NUMERIC, NUMERIC_TINT)
    box_in(
        slide,
        0.0,
        0.0,
        13.333,
        3.4,
        shape=MSO_SHAPE.RECTANGLE,
        fill=tint,
        line=None,
        name="구분 배경",
    )
    text_box_in(
        slide,
        0.67,
        0.9,
        6.0,
        0.6,
        [[(f"Part {part}", "en")]],
        size=24,
        color=colour,
        name="구분 번호",
    )
    box = text_box_in(slide, 0.67, 1.5, 12.0, 0.9, [rich(title)], size=40, name="구분 제목")
    for run in box.text_frame.paragraphs[0].runs:
        run.font.bold = True
        run.font.color.rgb = colour
    text_box_in(slide, 0.67, 2.5, 12.0, 0.6, [rich(lead)], size=20, name="구분 설명")
    n = len(topics)
    gap = 0.25
    w = (12.0 - gap * (n - 1)) / n
    for k, (head, body) in enumerate(topics):
        card(
            slide,
            0.67 + k * (w + gap),
            4.0,
            w,
            1.45,
            head,
            [body],
            fill=WHITE,
            edge=colour,
            size=14,
            head_size=16,
            head_color=colour,
            name=f"구분 주제 {k + 1}",
        )


def slide_scope(prs, layout):
    slide = content_slide(
        prs, layout, 1, "해석 대상과 가정", "고정 베인 회전 압축기의 롤러와 홈 속 부시 조각 두 개"
    )
    mc = Machine(0.0)
    fr = Frame((3.75, 4.05), 0.056)
    mc.draw(slide, fr, line_width=1.25)

    def tag(text, at_mm, label_in, *, align=PP_ALIGN.LEFT, w=1.75):
        px, py = fr.inches(*at_mm)
        lx, ly = label_in
        seg_in(
            slide,
            (lx if align == PP_ALIGN.LEFT else lx + w, ly + 0.16),
            (px, py),
            line=GREY,
            width=0.75,
            name=f"지시선 {text[:6]}",
        )
        text_box_in(
            slide, lx, ly, w, 0.32, [rich(text)], size=14, align=align, name=f"라벨 {text[:8]}"
        )

    def name_in(text, at_mm, w=1.3):
        cx, cy = fr.inches(*at_mm)
        text_box_in(
            slide,
            cx - w / 2,
            cy - 0.16,
            w,
            0.32,
            [rich(text)],
            size=14,
            align=PP_ALIGN.CENTER,
            name=f"라벨 {text[:8]}",
        )

    tag("베인 (실린더 고정)", (2.0, 36.0), (5.4, 1.4))
    tag("부시 조각 IN", (6.5, 29.0), (5.75, 2.0))
    tag("부시 조각 OUT", (-6.5, 29.0), (0.4, 2.0), align=PP_ALIGN.RIGHT)
    tag("실린더 보어", (27.2, -27.2), (5.6, 5.9))
    name_in("롤러", (-18.0, -14.0))
    name_in("크랭크핀", (0.0, 4.5))
    text_box_in(
        slide,
        0.9,
        6.25,
        5.7,
        0.3,
        [rich("$\\theta = 0$ (상사점), 실제 윤곽")],
        size=12,
        color=GREY,
        align=PP_ALIGN.CENTER,
        name="그림 설명",
    )
    prose(
        slide,
        7.75,
        1.45,
        5.35,
        4.9,
        [
            ("h", "모델에 넣은 가정"),
            ("b", "평면 강체 운동, 실린더와 베인은 고정"),
            ("b", "크랭크 각속도 일정: $\\theta = \\omega t$, $f$ = 30 Hz"),
            ("b", "윤활유 점도 $\\mu$ = 0.010 Pa·s 일정 (등온)"),
            ("b", "부시 유막은 축 방향 균일 (1-D)"),
            ("b", "챔버 압력은 크랭크각의 함수로 처방: 부시 거동이 압력에 되먹임하지 않음"),
            ("b", "압력은 절대압, 리세스(크랭크실) $p_{rec}$ = 4.0 MPa"),
            ("h", "모델에 넣지 않은 것"),
            ("b", "누설, 밸브 동역학, 열전달, 탄성 변형"),
            ("b", "크랭크핀 저널의 접촉 (유막만)"),
        ],
        size=16,
    )
    _summary(
        slide,
        rich("이론 모델의 첫 단계는 무엇을 물체로, 무엇을 처방된 경계로 둘지 정하는 것이다."),
    )


def slide_dof(prs, layout):
    slide = content_slide(
        prs, layout, 1, "자유도와 기준 운동", "모든 자유도는 처방 운동학에 대한 편차다"
    )
    rows = [
        [rich("롤러"), rich("저널 편심 (보어 − 핀)"), rich("$e_{jx}$, $e_{jy}$"), rich("2")],
        [rich("롤러"), rich("자세 편차"), rich("$\\delta\\varphi_r$"), rich("1")],
        [
            rich("부시 조각 IN"),
            rich("중심 위치, 자세"),
            rich("$x_{p,IN}$, $y_{p,IN}$, $\\varphi_{IN}$"),
            rich("3"),
        ],
        [
            rich("부시 조각 OUT"),
            rich("중심 위치, 자세"),
            rich("$x_{p,OUT}$, $y_{p,OUT}$, $\\varphi_{OUT}$"),
            rich("3"),
        ],
        [rich("크랭크"), rich("처방 (자유도 아님)"), rich("$\\theta = \\omega t$"), rich("0")],
    ]
    _table(
        slide,
        0.5,
        1.5,
        [1.75, 2.75, 2.6, 0.75],
        rows,
        header=["물체", "자유도", "기호", "개수"],
        size=14,
        row_h=0.46,
    )
    card(
        slide,
        0.5,
        4.45,
        7.85,
        0.75,
        "합계 9자유도 → 위치·자세 9개 + 속도 9개 = 18상태",
        fill=THEORY_TINT,
        edge=THEORY,
        size=16,
        head_color=THEORY,
        anchor=MSO_ANCHOR.MIDDLE,
        name="자유도 합계",
    )
    prose(
        slide,
        8.75,
        1.45,
        4.35,
        4.9,
        [
            ("h", "기준 운동은 롤러에서"),
            (
                "p",
                "$\\theta$ 가 핀 중심 $O_j$, 홈 중심 $O_g$, 자세 $\\varphi_{ref}$ 를 정한다. "
                "편차가 모두 0 이면 공칭 유막이 그대로 나온다.",
            ),
            ("h", "세 물체는 힘으로만 연결"),
            ("p", "기구 구속식이 없다. 유막과 접촉이 물체 사이의 유일한 연결이다."),
            ("h", "기준점은 질량중심이 아니다"),
            (
                "p",
                "롤러는 $O_b$, 조각은 $O_p$ 에 대해 쓴다. 오프셋 $\\b{r} = G − P$ "
                "(롤러 2.13 mm, 조각 5.63 mm)가 병진과 회전을 3×3 으로 묶는다.",
            ),
        ],
        size=15,
    )
    source(slide, "PHYSICS.md §4.13–4.14, rotor_bush_dynamics", y=5.4)
    _summary(
        slide,
        rich("크랭크각은 처방하고, 롤러와 두 조각의 편차 9개만 운동방정식으로 푼다."),
    )


def slide_loads(prs, layout):
    slide = content_slide(
        prs, layout, 1, "하중 경로", "물체 사이의 모든 연결은 유막, 접촉, 가스압 중 하나다"
    )
    # bodies
    cyl = (0.5, 4.75, 2.3, 0.8)
    pin = (0.5, 2.65, 2.3, 0.8)
    rot = (4.7, 3.55, 2.5, 1.0)
    pin_in = (8.8, 2.3, 1.7, 0.75)
    pin_out = (8.8, 4.55, 1.7, 0.75)
    vane = (11.6, 3.4, 1.55, 0.8)
    gas = (4.7, 1.45, 2.5, 0.75)
    for (x, y, w, h), head, fill, edge, name in (
        (cyl, "실린더 (고정)", BODY_TINT, GREY, "실린더"),
        (pin, "크랭크핀 (처방)", BODY_TINT, GREY, "크랭크핀"),
        (rot, "롤러", EOM_TINT, EOM, "롤러"),
        (pin_in, "조각 IN", EOM_TINT, EOM, "조각 IN"),
        (pin_out, "조각 OUT", EOM_TINT, EOM, "조각 OUT"),
        (vane, "베인 (고정)", BODY_TINT, GREY, "베인"),
        (gas, "챔버 가스 (처방)", GAS_TINT, GAS, "챔버 가스"),
    ):
        card(
            slide,
            x,
            y,
            w,
            h,
            head,
            fill=fill,
            edge=edge,
            size=16,
            anchor=MSO_ANCHOR.MIDDLE,
            align=PP_ALIGN.CENTER,
            name=f"물체 {name}",
        )

    def link(p0, p1, colour, text, w, *, both=True, h=0.6):
        """A connection with its force law in a white tag centred on the line."""

        seg_in(
            slide,
            p0,
            p1,
            line=colour,
            width=2.5,
            head=both,
            tail=True,
            arrow="med",
            name=f"연결 {text[:8]}",
        )
        mx, my = 0.5 * (p0[0] + p1[0]), 0.5 * (p0[1] + p1[1])
        card(
            slide,
            mx - w / 2,
            my - h / 2,
            w,
            h,
            text.split("\n")[0],
            text.split("\n")[1:],
            fill=WHITE,
            edge=colour,
            size=12,
            head_size=12,
            head_color=colour,
            anchor=MSO_ANCHOR.MIDDLE,
            align=PP_ALIGN.CENTER,
            name=f"연결 설명 {text[:8]}",
        )

    link((2.8, 3.05), (4.7, 3.85), FILM, "저널 유막\nOcvirk 단축", 1.45)
    link((2.8, 5.15), (4.7, 4.35), CONTACT, "시일 접촉\nHertz + Coulomb", 1.6)
    link((7.2, 3.8), (8.8, 2.68), FILM, "곡면 유막\n+ G–T 접촉", 1.35)
    link((7.2, 4.3), (8.8, 4.92), FILM, "곡면 유막\n+ G–T 접촉", 1.35)
    link((10.5, 2.68), (11.6, 3.6), FILM, "평면 유막\n+ G–T", 1.0)
    link((10.5, 4.92), (11.6, 4.0), FILM, "평면 유막\n+ G–T", 1.0)
    link((5.95, 2.2), (5.95, 3.55), GAS, "$\\b{F}_{gas}$, $M_{gas}$", 1.35, both=False, h=0.38)
    link((7.2, 1.82), (9.65, 2.3), GAS, "가스 스트립 $\\b{F}_{gas,p}$", 1.9, both=False, h=0.38)
    # legend
    for k, (colour, text) in enumerate(
        (
            (EOM, "운동방정식을 푸는 물체"),
            (FILM, "유막 (Reynolds)"),
            (CONTACT, "접촉"),
            (GAS, "처방 가스압"),
        )
    ):
        x = 0.6 + 3.1 * k
        box_in(
            slide,
            x,
            6.12,
            0.22,
            0.22,
            shape=MSO_SHAPE.ROUNDED_RECTANGLE,
            fill=colour,
            line=None,
            name=f"범례 색 {k + 1}",
        )
        text_box_in(slide, x + 0.32, 6.08, 2.7, 0.3, [rich(text)], size=13, name=f"범례 {k + 1}")
    _summary(
        slide,
        rich("하중 경로를 먼저 그려야 어느 연결에 어떤 힘 법칙이 필요한지 정해진다."),
    )


def slide_gas(prs, layout):
    slide = content_slide(
        prs,
        layout,
        1,
        "챔버 압력과 가스 하중",
        "포트 타이밍 5상 규칙으로 압력을 크랭크각의 함수로 처방한다",
    )
    rows = [
        [rich("재팽창"), rich("잔류 가스 $p_0$ → $p_{suc}$"), rich("~ $\\theta_s$ = 10.4°")],
        [rich("흡입"), rich("$p = p_{suc}$ = 0.82 MPa"), rich("$\\theta_s$ – $\\theta_c$ = 27.7°")],
        [
            rich("압축"),
            rich("폴리트로픽, $n$ = 1.07 (R410A)"),
            rich("$\\theta_c$ – $\\theta_{vo}$"),
        ],
        [
            rich("토출"),
            rich("$p_{open} = (1 + f_v)\\,p_{dis}$ → $p_{dis}$ = 3.24 MPa"),
            rich("$\\theta_{vo}$ – 346.8°"),
        ],
        [rich("재압축"), rich("토출 포트 닫힘 뒤 갇힌 가스"), rich("$\\theta_r$ = 13.2° 전부터")],
    ]
    _table(
        slide,
        0.5,
        1.5,
        [1.2, 4.0, 2.4],
        rows,
        header=["상", "압력", "크랭크각"],
        size=14,
        row_h=0.45,
    )
    panel(slide, 0.5, 4.45, 7.6, 1.05)
    equations(
        slide,
        0.7,
        4.57,
        7.3,
        0.85,
        [
            [
                (
                    "m",
                    lambda: cat(
                        sub(v("p"), v("c")),
                        paren(v("θ")),
                        u(" = "),
                        sub(v("p"), u("suc")),
                        sup(
                            paren(
                                frac(sub(v("V"), u("0")), cat(sub(v("V"), v("c")), paren(v("θ"))))
                            ),
                            v("n"),
                        ),
                    ),
                )
            ]
        ],
        size=18,
    )
    prose(
        slide,
        8.45,
        1.45,
        4.65,
        4.9,
        [
            ("h", "롤러 가스 하중"),
            (
                "p",
                "실제 윤곽(마우스·홈 포함) 위에서 압력을 적분해 $\\b{F}_{gas}$, $M_{gas}$ "
                "($O_b$ 기준, 최대 약 22 N·m)를 얻는다.",
            ),
            ("h", "체적은 실제 형상으로"),
            (
                "p",
                "원형 롤러 근사는 재압축 체적을 0 으로 보내 발산하므로, 롤러 윤곽·부시·단차 베인을 "
                "넣어 면적을 적분한다.",
            ),
            ("h", "단순화"),
            (
                "p",
                "누설과 밸브 동역학은 빼고, 재압축 압력은 상한으로 쓴다. 누설과 리드 밸브는 별도의 "
                "병렬 모델로 둔다.",
            ),
        ],
        size=15,
    )
    source(slide, "PHYSICS.md §3.2, §3.4, §4.5", y=5.6)
    _summary(
        slide, rich("가스는 물체가 아니라 처방된 압력 경계이고, 롤러와 조각에 하중으로만 들어간다.")
    )


def slide_film(prs, layout):
    slide = content_slide(
        prs, layout, 1, "유막 모델", "부시 두 유막은 1-D Reynolds, 크랭크핀 저널은 단축 베어링 폐형"
    )
    panel(slide, 0.5, 1.45, 12.3, 0.95)
    equations(
        slide,
        0.75,
        1.55,
        11.9,
        0.8,
        [
            [
                (
                    "m",
                    lambda: cat(
                        d_dx(
                            cat(sup(v("h"), u("3")), frac(cat(u("d"), v("p")), cat(u("d"), v("ξ"))))
                        ),
                        u(" = 6"),
                        v("μ"),
                        v("U"),
                        frac(cat(u("d"), v("h")), cat(u("d"), v("ξ"))),
                        u(" + 12"),
                        v("μ"),
                        frac(cat(u("∂"), v("h")), cat(u("∂"), v("t"))),
                        u(",      "),
                        v("p"),
                        u(" ≥ "),
                        sub(v("p"), u("cav")),
                        u(" = 0"),
                    ),
                )
            ]
        ],
        size=18,
    )
    rows = [
        [
            rich("유막 두께"),
            rich("$h_c(\\beta) = c_c − (e_x\\cos\\beta + e_y\\sin\\beta)$"),
            rich("$h_f(s) = (c_f − \\delta_k) + s\\,\\varphi_k$"),
            rich("편심비 $\\varepsilon_j$, $\\dot\\varepsilon_j$"),
        ],
        [
            rich("영역"),
            rich("실링 랜드 ∩ 조각면 (닫힌 구간 제외)"),
            rich("베인 직선 플랭크 위 젖은 길이"),
            rich("축 방향 포물선 압력"),
        ],
        [
            rich("끝 압력"),
            rich("리세스 채널 4.0 MPa / 마우스 챔버압"),
            rich("리세스 4.0 MPa / 자기 챔버압"),
            rich("양 끝 4.0 MPa"),
        ],
        [rich("공칭 간극"), rich("$c_c$ = 28.5 µm"), rich("$c_f$ = 12 µm"), rich("$c_j$ = 11 µm")],
        [rich("풀이"), rich("수치 (격자)"), rich("수치 (격자)"), rich("폐형 (Ocvirk)")],
    ]
    _table(
        slide,
        0.5,
        2.65,
        [1.5, 4.0, 3.6, 3.2],
        rows,
        header=["", "곡면 (조각 ↔ 롤러 홈)", "평면 (조각 ↔ 베인)", "크랭크핀 저널"],
        size=14,
        row_h=0.5,
    )
    prose(
        slide,
        0.5,
        5.75,
        12.3,
        0.6,
        [
            (
                "p",
                "캐비테이션은 Gümbel (절대 총압을 $p_{cav}$ 에서 자름). "
                "질량 보존형(JFO/Elrod)은 아니다. "
                "끝 압력 사이의 가스압 차이가 Poiseuille 흐름을 만든다.",
            )
        ],
        size=14,
    )
    _summary(slide, rich("유막 모델은 간극 식, 영역, 끝 압력, 캐비테이션 조건 네 가지로 정해진다."))


def slide_contact(prs, layout):
    slide = content_slide(
        prs, layout, 1, "접촉과 마찰", "부시는 돌기 접촉(혼합윤활), 롤러–실린더는 탄성 선접촉"
    )
    for k, (head, colour, tint, eq, lines) in enumerate(
        (
            (
                "Greenwood–Tripp: 부시 곡면·평면",
                CONTACT,
                CONTACT_TINT,
                lambda: cat(
                    sub(v("p"), u("asp")),
                    u(" = "),
                    v("K"),
                    v("E"),
                    u("′"),
                    sqrt(frac(v("σ"), sub(v("β"), v("a")))),
                    sub(v("F"), u("5/2")),
                    paren(frac(v("h"), v("σ"))),
                ),
                [
                    "돌기 높이 분포에서 접촉 압력을 주고, 유막과 하중을 나눠 진다.",
                    "$\\sigma$ = 0.53 µm, $\\beta_a$ = 10 µm, $\\eta = 10^{10}$ m$^{−2}$",
                    "$\\Lambda = h/\\sigma \\approx 1.8$ 부터 돌기가 하중을 받는다.",
                    "유막과 같은 간극 $h$ 를 보되 음수(침투)도 허용한다.",
                ],
            ),
            (
                "Hertz 선접촉 + Coulomb: 롤러 ↔ 실린더",
                CONTACT,
                CONTACT_TINT,
                [
                    lambda: cat(
                        sub(v("N"), v("c")),
                        u(" = "),
                        sup(
                            paren(
                                frac(
                                    cat(sub(v("δ"), v("s")), sup(v("L"), u("0.8"))),
                                    sub(v("C"), v("P")),
                                )
                            ),
                            u("1/0.9"),
                        ),
                    ),
                    lambda: cat(
                        sub(bv("F"), u("seal")),
                        u(" = −"),
                        sub(v("N"), v("c")),
                        bv("û"),
                        u(" − "),
                        v("μ"),
                        sub(v("N"), v("c")),
                        u(" sgn("),
                        v("v"),
                        u(") "),
                        bv("t̂"),
                    ),
                ],
                [
                    "침투 $\\delta_s = |O_b| − e$ 에서 법선력 (Palmgren 선접촉).",
                    "마찰은 Coulomb $\\mu$ = 0.10, 모멘트 $M_{seal} = −R_r\\mu N_c$.",
                    "원심력 $m_r\\omega^2 e$ 가 항상 롤러를 보어로 민다.",
                    "평균 약 300 N, 최대 약 1.5 kN.",
                ],
            ),
        )
    ):
        x = 0.5 + 6.3 * k
        card(
            slide,
            x,
            1.45,
            6.0,
            0.5,
            head,
            fill=tint,
            edge=colour,
            size=16,
            head_color=colour,
            anchor=MSO_ANCHOR.MIDDLE,
            name=f"접촉 제목 {k + 1}",
        )
        eqs = eq if isinstance(eq, list) else [eq]
        panel(slide, x, 2.05, 6.0, 1.35)
        equations(slide, x + 0.2, 2.15, 5.7, 1.2, [[("m", e)] for e in eqs], size=17)
        prose(slide, x + 0.1, 3.55, 5.8, 1.8, [("b", t) for t in lines], size=15)
    prose(
        slide,
        0.5,
        5.45,
        12.3,
        0.9,
        [
            (
                "p",
                "경계마찰: 돌기 하중에 $\\mu_b$ = 0.10 을 곱해 활주·스윙 반대 방향으로 건다. "
                "유막 전단(Couette + Poiseuille)과 함께 조각의 마찰 힘·모멘트가 된다.",
            ),
            ("p", "크랭크핀 저널에는 접촉 모델을 넣지 않는다 (유막만)."),
        ],
        size=14,
    )
    _summary(
        slide,
        rich(
            "접촉 모델은 접촉의 종류로 고른다: 거칠기가 지배하면 G–T, 형상 탄성이 지배하면 Hertz."
        ),
    )


def slide_eom(prs, layout):
    slide = content_slide(
        prs, layout, 1, "운동방정식", "곡면 랜드의 힘은 조각에 걸리고, 그 반작용이 롤러에 걸린다"
    )
    fc_tot = lambda: subsup(bv("F"), _osub("c", "k"), u("tot"))  # noqa: E731
    panel(slide, 0.5, 1.45, 12.3, 1.75)
    text_box_in(
        slide,
        0.7,
        1.52,
        3.0,
        0.3,
        [rich("롤러 (3자유도)")],
        size=14,
        color=EOM,
        name="롤러 식 제목",
    )
    equations(
        slide,
        0.7,
        1.85,
        11.9,
        1.3,
        [
            [
                (
                    "m",
                    lambda: cat(
                        sub(v("m"), v("r")),
                        sub(ddot(bv("e")), v("j")),
                        u(" = "),
                        F("gas"),
                        u(" + "),
                        F("j"),
                        u(" + "),
                        nary("∑", cat(u("−"), fc_tot()), v("k"), under=True),
                        u(" + "),
                        F("seal"),
                        u(" + "),
                        sub(v("m"), v("r")),
                        sup(v("ω"), u("2")),
                        sub(v("O"), v("j")),
                    ),
                )
            ],
            [
                (
                    "m",
                    lambda: cat(
                        sub(v("I"), v("r")),
                        u(" "),
                        sub(ddot(cat(u("δ"), v("φ"))), v("r")),
                        u(" = "),
                        M("gas"),
                        u(" + "),
                        M("fric", "j"),
                        u(" + "),
                        nary(
                            "∑",
                            sub(
                                paren(
                                    cat(
                                        paren(
                                            cat(sub(v("O"), v("g")), u(" − "), sub(v("O"), v("b")))
                                        ),
                                        u(" × "),
                                        paren(cat(u("−"), fc_tot())),
                                    ),
                                    "[",
                                    "]",
                                ),
                                v("z"),
                            ),
                            v("k"),
                            under=True,
                        ),
                        u(" − "),
                        nary("∑", M("sh", "k"), v("k"), under=True),
                        u(" + "),
                        M("seal"),
                        u(" − "),
                        sub(v("I"), v("r")),
                        sub(ddot(v("φ")), u("ref")),
                    ),
                )
            ],
        ],
        size=16,
    )
    panel(slide, 0.5, 3.35, 12.3, 1.55)
    text_box_in(
        slide,
        0.7,
        3.42,
        4.0,
        0.3,
        [rich("조각 $k$ = IN, OUT (각 3자유도)")],
        size=14,
        color=EOM,
        name="조각 식 제목",
    )
    equations(
        slide,
        0.7,
        3.75,
        11.9,
        1.1,
        [
            [
                (
                    "m",
                    lambda: cat(
                        sub(v("m"), v("p")),
                        sub(ddot(v("O")), _osub("p", "k")),
                        u(" = "),
                        F("c", "k"),
                        u(" + "),
                        F("asp", "c", "k"),
                        u(" + "),
                        paren(
                            cat(
                                sub(v("N"), _osub("f", "k")),
                                u(" + "),
                                sub(v("F"), _osub("asp", "f", "k")),
                            )
                        ),
                        sub(v("û"), v("k")),
                        u(" + "),
                        F("gas", "p", "k"),
                        u(" + "),
                        F("fric", "k"),
                    ),
                )
            ],
            [
                (
                    "m",
                    lambda: cat(
                        sub(v("I"), v("p")),
                        sub(ddot(v("φ")), v("k")),
                        u(" = "),
                        M("f", "k"),
                        u(" + "),
                        M("asp", "k"),
                        u(" + "),
                        M("gas", "p", "k"),
                        u(" + "),
                        M("fric", "k"),
                    ),
                )
            ],
        ],
        size=16,
    )
    prose(
        slide,
        0.5,
        5.05,
        12.3,
        1.3,
        [
            (
                "p",
                "$\\b{F}^{tot}_{c,k}$: 곡면 랜드가 조각에 주는 힘 전부 (유막 + 돌기 접촉 + 전단 + "
                "경계마찰). 평면 쪽 힘은 고정된 베인이 받으므로 롤러로 가지 않는다.",
            ),
            (
                "p",
                "$m_r\\omega^2 O_j$, "
                "$−I_r\\ddot\\varphi_{ref}$: 처방 운동에 대한 편차로 쓴 데서 오는 "
                "보정. 질량중심 오프셋에 의한 결합항은 식에서 생략해 표기했다.",
            ),
        ],
        size=14,
    )
    _summary(
        slide,
        rich(
            "이론 모델의 최종 산출물은 9개의 2차 상미분방정식이며, 힘 항은 앞 장의 모델들이 채운다."
        ),
    )


def slide_state(prs, layout):
    slide = content_slide(
        prs,
        layout,
        2,
        "연속 모델에서 상태방정식으로",
        "2차 방정식 9개를 18상태 1차 ODE 하나로 펼친다",
    )
    panel(slide, 0.5, 1.45, 12.3, 1.25)
    equations(
        slide,
        0.75,
        1.55,
        11.9,
        1.1,
        [
            [
                (
                    "m",
                    lambda: cat(
                        bv("s"),
                        u(" = "),
                        paren(matrix([[v("q")], [dot(v("q"))]]), "[", "]"),
                        u(" ∈ "),
                        sup(u("ℝ"), u("18")),
                        u(",      "),
                        dot(bv("s")),
                        u(" = "),
                        bv("f"),
                        paren(cat(v("t"), u(", "), bv("s"))),
                        u(" = "),
                        paren(
                            matrix(
                                [
                                    [dot(v("q"))],
                                    [
                                        cat(
                                            sup(v("M"), u("−1")),
                                            paren(v("q")),
                                            bv("F"),
                                            paren(
                                                cat(
                                                    v("q"),
                                                    u(", "),
                                                    dot(v("q")),
                                                    u(", "),
                                                    v("ω"),
                                                    v("t"),
                                                )
                                            ),
                                        )
                                    ],
                                ]
                            ),
                            "[",
                            "]",
                        ),
                    ),
                )
            ]
        ],
        size=18,
    )
    for k, (head, lines) in enumerate(
        (
            (
                "크랭크각은 시간에 묶인다",
                [
                    "$\\theta = \\omega t$ 이므로 $t$ 가 독립변수다.",
                    "$M(q)$ 는 물체별 3×3 블록이라 $\\b{f}$ 안에서 세 번 역산하고 끝난다.",
                ],
            ),
            (
                "미리 계산해 두는 표",
                [
                    "가스 하중, 챔버압: 180점 크랭크각 격자, 적분 중에는 선형 보간",
                    "챔버 체적: 121점",
                    "→ 적분 중 압력장을 다시 풀지 않는다.",
                ],
            ),
            (
                "초기 조건과 구간",
                [
                    "롤러 편차 0, 조각은 홈 중심과 홈 속도에서 출발",
                    "평면 유막은 $h = 1.5\\sigma$ 에서 시작",
                    "4회전 적분, 마지막 1회전만 결과로 남긴다.",
                ],
            ),
        )
    ):
        x = 0.5 + 4.15 * k
        card(
            slide,
            x,
            2.95,
            4.0,
            2.7,
            head,
            lines,
            fill=NUMERIC_TINT,
            edge=NUMERIC,
            size=16,
            head_size=18,
            head_color=NUMERIC,
            name=f"상태 상자 {k + 1}",
        )
    _summary(
        slide,
        rich(
            "적분기에는 $\\dot{\\b{s}} = \\b{f}(t, \\b{s})$ 하나만 넘어간다. "
            "유막과 접촉은 모두 $\\b{f}$ 안에 있다."
        ),
    )


def slide_time(prs, layout):
    slide = content_slide(
        prs, layout, 2, "시간 적분", "가변 차수·가변 스텝 BDF(NDF), 뉴턴 보정, 유한차분 자코비안"
    )
    steps = [
        ("예측", "과거 점의 다항식을 외삽"),
        ("뉴턴 보정", "새 시각에서 $\\b{f}$ 와 정합"),
        ("오차 검사", "허용오차 대비 국소오차"),
        ("채택·차수 조절", "실패 시 $\\Delta t$ 축소"),
    ]
    w, gap = 2.75, 0.43
    for k, (head, body) in enumerate(steps):
        x = 0.5 + k * (w + gap)
        card(
            slide,
            x,
            1.45,
            w,
            0.95,
            head,
            [body],
            fill=NUMERIC_TINT,
            edge=NUMERIC,
            size=13,
            head_size=16,
            head_color=NUMERIC,
            align=PP_ALIGN.CENTER,
            name=f"적분 단계 {k + 1}",
        )
        if k:
            arrow(
                slide,
                (x - gap + 0.04, 1.92),
                (x - 0.04, 1.92),
                color=NUMERIC,
                width=2.0,
                name=f"적분 화살표 {k}",
            )
    panel(slide, 0.5, 2.6, 7.3, 1.8)
    equations(
        slide,
        0.7,
        2.7,
        7.0,
        1.65,
        [
            [
                (
                    "m",
                    lambda: cat(
                        subsup(bv("s"), u("n+1"), u("*")),
                        u(" = "),
                        nary("∑", sup(bv("D"), v("j")), cat(v("j"), u("=0")), v("q")),
                    ),
                )
            ],
            [
                (
                    "m",
                    lambda: cat(
                        paren(cat(v("I"), u(" − "), v("c"), v("J"))),
                        u("Δ"),
                        bv("d"),
                        u(" = "),
                        v("c"),
                        bv("f"),
                        paren(
                            cat(
                                sub(v("t"), u("n+1")),
                                u(", "),
                                subsup(bv("s"), u("n+1"), u("*")),
                                u(" + "),
                                bv("d"),
                            )
                        ),
                        u(" − "),
                        bv("ψ"),
                        u(" − "),
                        bv("d"),
                        u(",   "),
                        v("c"),
                        u(" = "),
                        frac(cat(u("Δ"), v("t")), sub(v("α"), v("q"))),
                    ),
                )
            ],
            [
                (
                    "m",
                    lambda: cat(
                        paren(cat(sub(v("C"), _osub("err", "q")), bv("d")), "‖", "‖"),
                        u(" ≤ 1,   "),
                        sub(u("scale"), v("i")),
                        u(" = "),
                        sub(u("atol"), v("i")),
                        u(" + rtol |"),
                        sub(v("s"), v("i")),
                        u("|"),
                    ),
                )
            ],
        ],
        size=16,
    )
    rows = [
        [rich("방법"), rich("SciPy BDF = NDF, 차수 1–5")],
        [rich("자코비안 $J$"), rich("전진 유한차분, 18열")],
        [rich("선형계"), rich("$I − cJ$ 의 LU, 재사용")],
        [rich("rtol"), rich("$10^{−5}$")],
        [rich("atol"), rich("위치 $10^{−10}$, 속도 $10^{−6}$")],
        [rich("출력"), rich("180점/회전, 보간 (스텝과 무관)")],
    ]
    _table(slide, 8.1, 2.6, [1.55, 3.15], rows, header=["항목", "설정"], size=13, row_h=0.42)
    prose(
        slide,
        0.5,
        4.55,
        7.3,
        1.95,
        [
            ("h", "왜 음함수인가"),
            (
                "p",
                "스퀴즈 막의 고유시간이 약 $3\\times10^{−8}$ s 로 강성이 크다. 고전 RK4 는 "
                "$\\Delta t \\le 5.3\\times10^{−11}$ s, 1회전에 $6\\times10^{8}$ 스텝이 필요하다.",
            ),
            ("p", "실측 차수는 1–3 에 머물고, 1회전에 약 6 700 스텝, 48 s 가 든다 (2026-09-30)."),
        ],
        size=14,
    )
    _summary(
        slide,
        rich("강성 때문에 음함수 적분이 필요하고, 그 비용은 대부분 유한차분 자코비안이 차지한다."),
    )


def slide_space(prs, layout):
    slide = content_slide(
        prs,
        layout,
        2,
        "공간 이산화",
        "1-D Reynolds 를 보존형 유한체적으로, 삼중대각 계를 Thomas 알고리즘으로 푼다",
    )
    # stencil sketch
    y0 = 2.15
    seg_in(slide, (0.8, y0), (6.6, y0), line=BLACK, width=1.25, name="격자 선")
    labels = ["$i−1$", "$i$", "$i+1$"]
    xs = [1.9, 3.7, 5.5]
    for x, lab in zip(xs, labels, strict=True):
        box_in(
            slide,
            x - 0.09,
            y0 - 0.09,
            0.18,
            0.18,
            shape=MSO_SHAPE.OVAL,
            fill=NUMERIC,
            line=None,
            name=f"노드 {lab}",
        )
        text_box_in(
            slide,
            x - 0.5,
            y0 + 0.15,
            1.0,
            0.32,
            [rich(f"$p_{{{lab[1:-1]}}}$")],
            size=15,
            align=PP_ALIGN.CENTER,
            name=f"노드 라벨 {lab}",
        )
    for x, lab in ((2.8, "$i−1/2$"), (4.6, "$i+1/2$")):
        seg_in(slide, (x, y0 - 0.35), (x, y0 + 0.35), line=GREY, width=1.25, name=f"셀 면 {lab}")
        text_box_in(
            slide,
            x - 0.8,
            y0 - 0.68,
            1.6,
            0.32,
            [rich(f"$h_{{{lab[1:-1]}}}$")],
            size=14,
            align=PP_ALIGN.CENTER,
            color=GREY,
            name=f"면 라벨 {lab}",
        )
    text_box_in(
        slide,
        0.8,
        2.7,
        5.8,
        0.3,
        [rich("셀 면의 $h$ 는 이웃 노드의 산술평균, 유막은 노드에서 해석식으로")],
        size=12,
        color=GREY,
        name="격자 설명",
    )
    panel(slide, 0.5, 3.1, 6.4, 3.25)
    equations(
        slide,
        0.7,
        3.2,
        6.1,
        3.1,
        [
            [
                (
                    "m",
                    lambda: cat(
                        sup(sub(v("h"), u("i−1/2")), u("3")),
                        sub(v("p"), u("i−1")),
                        u(" − "),
                        paren(
                            cat(
                                sup(sub(v("h"), u("i−1/2")), u("3")),
                                u(" + "),
                                sup(sub(v("h"), u("i+1/2")), u("3")),
                            )
                        ),
                        sub(v("p"), v("i")),
                        u(" + "),
                        sup(sub(v("h"), u("i+1/2")), u("3")),
                        sub(v("p"), u("i+1")),
                    ),
                )
            ],
            [("m", lambda: cat(u("        = Δ"), sup(v("ξ"), u("2")), sub(v("g"), v("i"))))],
            [
                (
                    "m",
                    lambda: cat(
                        sub(v("p"), u("gas")),
                        paren(v("ξ")),
                        u(" = "),
                        sub(v("p"), u("start")),
                        u(" + "),
                        paren(cat(sub(v("p"), u("end")), u(" − "), sub(v("p"), u("start")))),
                        frac(cat(v("C"), paren(v("ξ"))), cat(v("C"), paren(v("L")))),
                    ),
                )
            ],
            [
                (
                    "m",
                    lambda: cat(
                        v("C"),
                        paren(v("ξ")),
                        u(" = "),
                        nary(
                            "∫", cat(sup(v("h"), u("−3")), u(" d"), v("ξ"), u("′")), u("0"), v("ξ")
                        ),
                    ),
                )
            ],
            [
                (
                    "m",
                    lambda: cat(
                        v("p"),
                        u(" ← max("),
                        sub(v("p"), u("hydro")),
                        u(" + "),
                        sub(v("p"), u("gas")),
                        u(", "),
                        sub(v("p"), u("cav")),
                        u(")"),
                    ),
                )
            ],
        ],
        size=16,
    )
    rows = [
        [rich("곡면"), rich("$\\beta$"), rich("$N_\\beta$ = 121")],
        [rich("평면"), rich("$s$"), rich("$N_s$ = 81")],
    ]
    _table(
        slide,
        7.3,
        1.5,
        [1.5, 1.6, 2.7],
        rows,
        header=["유막", "좌표", "균일 격자"],
        size=14,
        row_h=0.42,
    )
    prose(
        slide,
        7.3,
        2.95,
        5.8,
        3.4,
        [
            ("b", "내부 노드마다 3점 식 → 삼중대각 계, $O(N)$ 으로 풀이 (LAPACK gtsv)."),
            ("b", "Reynolds 가 $p$ 에 선형이므로 끝 압력은 $h^{−3}$ 누적 적분으로 따로 더한다."),
            ("b", "캐비테이션은 총압에 점별로 건다."),
            ("b", "곡면은 $h \\ge h_{min}$ = 0.05 µm 인 구간만 남기고 그 위에 격자를 다시 깐다."),
            ("b", "돌기 접촉 압력은 같은 노드, 같은 $h_i$ 에서 폐형식으로 평가한다."),
        ],
        size=15,
    )
    _summary(
        slide, rich("유막만 격자를 쓰고, 저널·시일·가스 스트립은 폐형식이라 공간 격자가 없다.")
    )


def slide_assembly(prs, layout):
    slide = content_slide(
        prs,
        layout,
        2,
        "압력장에서 힘으로",
        "같은 노드, 같은 사다리꼴 구적으로 힘·모멘트·손실을 함께 낸다",
    )
    panel(slide, 0.5, 1.45, 12.3, 1.2)
    equations(
        slide,
        0.75,
        1.55,
        11.9,
        1.05,
        [
            [
                (
                    "m",
                    lambda: cat(
                        F("c"),
                        u(" = −"),
                        sub(v("R"), v("p")),
                        sub(v("H"), v("b")),
                        nary(
                            "∫",
                            cat(v("p"), u(" (cos "), v("β"), u(", sin "), v("β"), u(") d"), v("β")),
                            None,
                            None,
                        ),
                        u(",      "),
                        sub(v("N"), v("f")),
                        u(" = "),
                        sub(v("H"), v("b")),
                        nary("∫", cat(v("p"), u(" d"), v("s")), None, None),
                        u(",      "),
                        sub(v("M"), v("f")),
                        u(" = "),
                        sub(v("H"), v("b")),
                        nary("∫", cat(v("p"), u(" "), v("s"), u(" d"), v("s")), None, None),
                    ),
                )
            ]
        ],
        size=18,
    )
    items = [
        ("곡면 유막", "반경 압력 → $\\b{F}_c$, 전단 → $\\b{F}_{sh}$, $M_{sh}$", FILM, FILM_TINT),
        ("평면 유막", "$N_f$, $M_f$ 를 $\\hat u_k$ 로 월드에 돌린다", FILM, FILM_TINT),
        ("돌기 접촉", "같은 구적, 랜드 전체에서 적분", CONTACT, CONTACT_TINT),
        ("가스 스트립", "균일 압력 → 끝점 공식으로 정확히 닫힘", GAS, GAS_TINT),
        ("저널·시일", "폐형식 (Ocvirk, Palmgren)", GREY, BODY_TINT),
    ]
    w, gap = 2.3, 0.2
    for k, (head, body, edge, fill) in enumerate(items):
        card(
            slide,
            0.5 + k * (w + gap),
            2.85,
            w,
            1.35,
            head,
            [body],
            fill=fill,
            edge=edge,
            size=13,
            head_size=15,
            head_color=edge,
            name=f"조립 {k + 1}",
        )
    prose(
        slide,
        0.5,
        4.4,
        12.3,
        1.95,
        [
            ("h", "구현이 지키는 일관성 규칙"),
            ("b", "유막과 접촉은 같은 노드에서 같은 간극 $h_i$ 를 본다 (유막만 바닥값을 둔다)."),
            (
                "b",
                "힘, 모멘트, 마찰 손실이 같은 구적에서 나온다. 힘 법칙과 에너지가 갈라지지 않는다.",
            ),
            ("b", "조각 표면은 닫혀 있어, 균일 압력이면 순힘이 정확히 0 이다 (테스트로 확인)."),
            ("b", "곡면 쪽 힘 전부의 반작용을 홈 중심 $O_g$ 에서 롤러에 되돌린다."),
        ],
        size=15,
    )
    _summary(
        slide, rich("힘 조립은 구적 한 가지로 통일해, 힘과 손실이 같은 압력장에서 나오게 한다.")
    )


def slide_rhs(prs, layout):
    slide = content_slide(
        prs, layout, 2, "우변 한 번의 계산 순서", "롤러 자세 → 저널 → 두 조각 → 시일 → 롤러 가속도"
    )
    top = [
        ("1 롤러 자세·홈 중심", "$\\varphi$, $O_b$, $O_g$"),
        ("2 가스 하중 보간", "$\\b{F}_{gas}$, $M_{gas}$, $p_s$, $p_c$"),
        ("3 저널 유막", "Ocvirk → $\\b{F}_j$"),
    ]
    for k, (head, body) in enumerate(top):
        x = 0.5 + k * 4.2
        card(
            slide,
            x,
            1.45,
            3.75,
            0.85,
            head,
            [body],
            fill=BODY_TINT,
            edge=GREY,
            size=14,
            head_size=15,
            name=f"우변 {k + 1}",
        )
        if k:
            arrow(slide, (x - 0.43, 1.87), (x - 0.03, 1.87), name=f"우변 화살표 {k}")
    box_in(
        slide,
        0.5,
        2.6,
        12.3,
        2.05,
        shape=MSO_SHAPE.ROUNDED_RECTANGLE,
        fill=WHITE,
        line=GREY,
        width=1.0,
        dash=None,
        name="조각 반복 틀",
    ).adjustments[0] = 0.04
    text_box_in(
        slide,
        0.7,
        2.67,
        8.0,
        0.3,
        [rich("4 조각 $k$ = IN, 그다음 OUT")],
        size=15,
        name="조각 반복 제목",
    )
    inner = [
        ("곡면 유막", FILM, FILM_TINT),
        ("곡면 접촉", CONTACT, CONTACT_TINT),
        ("평면 유막", FILM, FILM_TINT),
        ("평면 접촉·마찰", CONTACT, CONTACT_TINT),
        ("가스 스트립", GAS, GAS_TINT),
        ("조각 가속도 3개", EOM, EOM_TINT),
    ]
    w, gap = 1.8, 0.23
    for k, (head, edge, fill) in enumerate(inner):
        x = 0.75 + k * (w + gap)
        card(
            slide,
            x,
            3.08,
            w,
            0.7,
            head,
            fill=fill,
            edge=edge,
            size=13,
            head_size=14,
            head_color=edge,
            anchor=MSO_ANCHOR.MIDDLE,
            align=PP_ALIGN.CENTER,
            name=f"조각 단계 {k + 1}",
        )
        if k:
            arrow(slide, (x - gap + 0.02, 3.43), (x - 0.02, 3.43), name=f"조각 화살표 {k}")
    text_box_in(
        slide,
        0.75,
        3.95,
        11.8,
        0.6,
        [rich("반작용: 곡면 랜드가 조각에 준 힘 전부의 부호를 바꿔 $O_g$ 에서 롤러로 넘긴다.")],
        size=14,
        color=CONTACT,
        name="반작용 설명",
    )
    bottom = [
        ("5 시일 접촉", "Hertz + Coulomb → $\\b{F}_{seal}$", CONTACT_TINT, CONTACT),
        ("6 롤러 가속도 3개", "반작용을 모두 모은 뒤 닫힌다", EOM_TINT, EOM),
        ("7 출력", "가속도 9개 → 적분기", NUMERIC_TINT, NUMERIC),
    ]
    for k, (head, body, fill, edge) in enumerate(bottom):
        x = 0.5 + k * 4.2
        card(
            slide,
            x,
            4.95,
            3.75,
            0.85,
            head,
            [body],
            fill=fill,
            edge=edge,
            size=14,
            head_size=15,
            head_color=edge,
            name=f"우변 하단 {k + 1}",
        )
        if k:
            arrow(slide, (x - 0.43, 5.37), (x - 0.03, 5.37), name=f"우변 하단 화살표 {k}")
    arrow(slide, (6.65, 2.3), (6.65, 2.6), name="상단 → 조각")
    arrow(slide, (2.375, 4.65), (2.375, 4.95), name="조각 → 시일")
    source(slide, "rotor_bush_dynamics.evaluate, docs/workflow.md §2", y=5.95)
    _summary(
        slide,
        rich(
            "9자유도는 한 ODE 로 동시에 전진한다. "
            "순서는 의존 방향일 뿐, 부품을 따로 수렴시키지 않는다."
        ),
    )


def slide_verify(prs, layout):
    slide = content_slide(
        prs, layout, 2, "검증과 수렴", "솔버 단위 검증은 끝났고, 시간 수렴과 실험 비교가 남아 있다"
    )
    rows = [
        [
            rich("1-D 유막 솔버"),
            rich("폐형해 비교: 곡면 ↔ Sommerfeld, 평면 ↔ 경사 슬라이더, 저널 ↔ Ocvirk"),
            rich("오차 $\\le 10^{−4}$"),
        ],
        [
            rich("공간 격자"),
            rich("$N_\\beta$, $N_s$ 세분 (Richardson 차수 1.31)"),
            rich("손실은 수렴, 분리값은 $N_\\beta \\ge 481$ 필요"),
        ],
        [rich("출력 구적"), rich("180 샘플/회전 평균"), rich("곡면 손실 극한 대비 0.07 %")],
        [
            rich("시간 적분"),
            rich("rtol $10^{−5}$ 대 $10^{−7}$, 고정 스텝 RKC 와 비교"),
            rich("곡면 $h_c$ 최대 22 % 오차 → rtol $10^{−7}$ 이면 2 % 이하"),
        ],
        [
            rich("실험 (J08 시험기)"),
            rich("측정 유막 파형과 비교 (부시 유막 모듈만)"),
            rich("90–105° 구간에서 측정보다 3.4–3.5 µm 얇음"),
        ],
    ]
    _table(
        slide,
        0.5,
        1.5,
        [2.0, 5.5, 4.8],
        rows,
        header=["대상", "방법", "결과"],
        size=14,
        row_h=0.55,
        highlight=(3, 4),
    )
    prose(
        slide,
        0.5,
        5.0,
        12.3,
        1.2,
        [
            (
                "w",
                "노란 행이 아직 열린 항목이다. 생산 모델의 rtol 은 근거가 기록되지 않은 값이고, "
                "시험기 모델은 흡입측 조각을 막는 힘이 없어 방정식 자체가 발산한다.",
            ),
            ("p", "시간 적분 비교는 도면 치수 반영(2026-10-01) 이전 형상의 수치다."),
        ],
        size=14,
    )
    source(
        slide,
        "docs/discretization.md §4, explicit_integrator_study_2026-10.md, "
        "reference_bush_validation.md",
        y=6.22,
    )
    _summary(
        slide,
        rich("검증은 솔버 → 격자 → 시간 → 실험 순서로 올라가며, 지금은 시간 수렴 단계에 있다."),
    )


def slide_close(prs, layout):
    slide = prs.slides.add_slide(layout)
    _title(slide, rich("정리와 남은 과제"), rich("두 단계에 각각 남은 결정이 다르다"))
    columns = (
        (
            "이론 모델",
            THEORY,
            THEORY_TINT,
            [
                ("h", "정해진 것"),
                ("p", "9자유도, 하중 경로, 유막·접촉·가스 모델, 운동방정식"),
                ("h", "남은 결정"),
                ("b", "캐비테이션 바닥압: 용해도 모델 필요 (손실 6.2–48.7 W 로 민감)"),
                ("b", "G–T 표면 파라미터 $\\beta_a$, $\\eta$: 표면 측정 필요"),
                ("b", "유막 누설 처리"),
                ("b", "신뢰할 기준 케이스 확보"),
            ],
        ),
        (
            "수치해석 모델",
            NUMERIC,
            NUMERIC_TINT,
            [
                ("h", "정해진 것"),
                ("p", "18상태 BDF, 유한체적 Reynolds, 구적 조립, 솔버 검증"),
                ("h", "남은 과제"),
                ("b", "시간 수렴 확인: rtol 강화 스윕"),
                ("b", "조각 상태를 공칭 위치의 편차로 바꿔 atol 이 실제로 작동하게"),
                ("b", "해석적 자코비안 (FVM 감도, G–T 미분)"),
                ("b", "시험기 모델이 멈추는 원인 정리"),
            ],
        ),
    )
    for k, (head, colour, tint, items) in enumerate(columns):
        x = 0.5 + 6.3 * k
        card(
            slide,
            x,
            1.45,
            6.0,
            0.55,
            head,
            fill=colour,
            edge=colour,
            size=18,
            head_color=WHITE,
            anchor=MSO_ANCHOR.MIDDLE,
            align=PP_ALIGN.CENTER,
            name=f"정리 제목 {k + 1}",
        )
        box_in(
            slide,
            x,
            2.1,
            6.0,
            4.15,
            shape=MSO_SHAPE.ROUNDED_RECTANGLE,
            fill=tint,
            line=None,
            name=f"정리 패널 {k + 1}",
        ).adjustments[0] = 0.04
        prose(slide, x + 0.25, 2.3, 5.5, 3.85, items, size=16, name=f"정리 목록 {k + 1}", spacing=7)
    _summary(
        slide,
        rich(
            "이론 모델의 남은 과제는 측정이 필요한 입력이고, "
            "수치해석 모델의 남은 과제는 수렴 확인이다."
        ),
    )


def build() -> Path:
    prs = Presentation(str(TEMPLATE))
    _drop_template_slides(prs)
    layout = next(lay for lay in prs.slide_layouts if lay.name == "Title Subtitle Content")
    title_slide(prs)
    slide_two_levels(prs, layout)
    divider(
        prs,
        1,
        "이론적 모델 구축",
        "무엇을 푸는가: 물체, 가정, 지배방정식, 경계조건, 힘 법칙",
        [
            ("대상과 가정", "평면 강체, 처방 크랭크, 등온 유막"),
            ("자유도", "롤러 3 + 조각 3×2 = 9"),
            ("하중 경로", "유막, 접촉, 가스압"),
            ("가스 하중", "포트 타이밍 5상"),
            ("유막", "1-D Reynolds, Ocvirk"),
            ("접촉", "G–T, Hertz"),
            ("운동방정식", "2차 ODE 9개"),
        ],
    )
    slide_scope(prs, layout)
    slide_dof(prs, layout)
    slide_loads(prs, layout)
    slide_gas(prs, layout)
    slide_film(prs, layout)
    slide_contact(prs, layout)
    slide_eom(prs, layout)
    divider(
        prs,
        2,
        "수치해석 모델 구축",
        "어떻게 푸는가: 상태방정식, 이산화, 적분, 조립, 검증",
        [
            ("상태방정식", "18상태 1차 ODE"),
            ("시간 적분", "BDF(NDF), 뉴턴"),
            ("공간 이산화", "유한체적, 삼중대각"),
            ("힘 조립", "사다리꼴 구적, 폐형식"),
            ("계산 순서", "우변 한 번의 흐름"),
            ("검증", "솔버, 격자, 시간, 실험"),
        ],
    )
    slide_state(prs, layout)
    slide_time(prs, layout)
    slide_space(prs, layout)
    slide_assembly(prs, layout)
    slide_rhs(prs, layout)
    slide_verify(prs, layout)
    slide_close(prs, layout)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    try:
        prs.save(str(OUT))
        return OUT
    except PermissionError:
        alt = OUT.with_name(OUT.stem + "_new.pptx")
        prs.save(str(alt))
        return alt


def main() -> int:
    print(f"wrote {build()}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
