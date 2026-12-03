"""Assemble the swing-bush project deck (docs/SWING_BUSH_PPT_SPEC.md) on the user's skeleton.

Reads ``docs/decks/resulting file.pptx`` (never modified) and writes
``docs/decks/resulting_file.pptx``: the skeleton's cover, contents, background and KPI slides
kept, the empty "형상" slide filled, and sections 3-7 plus appendices A-D added after them in
the skeleton's own layout. Section 5 is Part B of the spec condensed to five slides.

Numbers come from the code and from runs made for this deck:

* ``scripts/predict_speed_sweep.py <rpm>`` (1800/3600/5400/7200) -> results/data/speed_sweep/
* ``scripts/make_stage5_figures.py`` -> results/stage5/ (window views, sweep plots)

Usage::

    python scripts/make_swing_bush_deck.py
"""

# Slide text is Korean prose kept one sentence per string so it reads as it will on the slide.
# ruff: noqa: E501

from __future__ import annotations

import copy
import csv
import math
import sys
from pathlib import Path

import numpy as np
from lxml import etree
from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.dml import MSO_LINE_DASH_STYLE
from pptx.enum.shapes import MSO_SHAPE
from pptx.enum.text import MSO_ANCHOR, PP_ALIGN
from pptx.oxml.ns import qn
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

import mathtype_ole  # noqa: E402
from make_geometry_deck import (  # noqa: E402
    _EQ_SIZE,  # noqa: E402
    BLACK,
    BUSH_FILL,
    BUSH_LINE,
    DIM,
    RADIUS,
    ROTOR_FILL,
    VANE,
    Frame,
    Machine,
    arc_mm,
    circle,
    clip_polygon,
    clip_polyline,
    draw_lengths,
    freeform,
    polar,
    seg,
    seg_in,
)
from make_model_overview_deck import (  # noqa: E402
    BODY_TINT,
    CONTACT,
    CONTACT_TINT,
    EOM,
    EOM_TINT,
    FILM,
    FILM_TINT,
    GAS,
    GREY,
    NUMERIC,
    NUMERIC_TINT,
    THEORY,
    WHITE,
    F,
    M,
    _osub,
    _summary,
    _table,
    _title,
    arrow,
    box_in,
    bv,
    card,
    cat,
    d_dx,
    ddot,
    dot,
    equations,
    fill_runs,
    frac,
    nary,
    panel,
    paren,
    prose,
    rich,
    sqrt,
    sub,
    subsup,
    sup,
    text_box_in,
    u,
    v,
)

from mochi.common.geometry import bush_piece_outline_mm  # noqa: E402

_omml_equations = equations
#: Equations go in as MathType objects (user, 2026-10-05). MathML of any equation not yet in the
#: MathType cache is collected here; main() converts the batch in Word and builds again.
MATHTYPE = True
PENDING: list[str] = []
USED: set[str] = set()


def equations(slide, x, y, w, h, lines, *, size=16, name="수식"):
    """Display equations as MathType OLE objects stacked from (x, y); OMML until converted."""

    if not MATHTYPE:
        return _omml_equations(slide, x, y, w, h, lines, size=size, name=name)
    gap = 0.06
    yy = y
    for parts in lines:
        if len(parts) != 1 or parts[0][0] != "m":  # mixed text + math: keep Office math
            _omml_equations(slide, x, yy, w, h - (yy - y), [parts], size=size, name=name)
            yy += size / 72.0 * 1.6
            continue
        _EQ_SIZE[0] = size
        mml = mathtype_ole.mathml(parts[0][1]().els)
        USED.add(mathtype_ole.key_of(mml))
        entry = mathtype_ole.cached(mml)
        if entry is None:
            PENDING.append(mml)
            _omml_equations(slide, x, yy, w, size / 72.0 * 1.8, [parts], size=size, name=name)
            yy += size / 72.0 * 1.8 + gap
            continue
        width = entry["w_pt"] * size / mathtype_ole.MT_BASE_PT / 72.0
        fit = min(size, size * w / width) if width > w else size  # never wider than the box
        _, h_in = mathtype_ole.add_equation(slide, entry, x, yy, fit, name=name)
        yy += h_in + gap
    return None


SKELETON = ROOT / "docs" / "decks" / "resulting file.pptx"
OUT = ROOT / "docs" / "decks" / "resulting_file.pptx"
ASSETS = ROOT / "docs" / "decks" / "swing_bush_work" / "assets"
FIGS = ROOT / "results" / "stage5"
SWEEP = ROOT / "results" / "data" / "speed_sweep"
GIFS = ROOT / "docs" / "decks" / "swing_bush_work" / "figs"  # make_deck_gifs.py
VERSION, DATE, STAGE = "v1.8", "2026-10-05", "5장 가시화 시험 방법론 구축 (본 시험 전)"
RPMS = (1800, 3600, 5400, 7200)

BADGE = {
    "완료": RGBColor(0x2E, 0x7D, 0x4F),
    "진행 중": RGBColor(0xB4, 0x5F, 0x06),
    "예정": RGBColor(0x8A, 0x90, 0x99),
}
PRED = RGBColor(0x1F, 0x4E, 0x79)  # analysis prediction (A6-2: prediction vs measurement)
MEAS = RGBColor(0x9C, 0x27, 0x27)  # measurement


# ---- slide plumbing --------------------------------------------------------------------------


def new_slide(prs, layout, title, subtitle, *, source=None):
    slide = prs.slides.add_slide(layout)
    _title(slide, rich(title), rich(subtitle))
    number = next(ph for ph in layout.placeholders if ph.placeholder_format.idx == 12)
    slide.shapes.clone_placeholder(number)
    ph = next(p for p in slide.placeholders if p.placeholder_format.idx == 12)
    para = ph.text_frame.paragraphs[0]._p
    fld = etree.SubElement(para, qn("a:fld"))
    fld.set("id", "{6AFCD9D1-E6D8-47F2-B1AB-1FA8E8F7F8DC}")
    fld.set("type", "slidenum")
    etree.SubElement(fld, qn("a:rPr")).set("lang", "en-US")
    etree.SubElement(fld, qn("a:t")).text = "‹#›"
    if source:
        slide.notes_slide.notes_text_frame.text = source
    return slide


def badge(slide, status):
    shape = box_in(
        slide,
        9.25,
        0.16,
        1.35,
        0.4,
        shape=MSO_SHAPE.ROUNDED_RECTANGLE,
        fill=BADGE[status],
        line=None,
        name="상태 배지",
    )
    shape.adjustments[0] = 0.5
    frame = shape.text_frame
    frame.margin_top = frame.margin_bottom = 0
    frame.vertical_anchor = MSO_ANCHOR.MIDDLE
    para = frame.paragraphs[0]
    para.alignment = PP_ALIGN.CENTER
    fill_runs(para, [(status, "ko")], 14, color=WHITE)
    para.runs[0].font.bold = True


def picture(slide, path, x, y, *, w=None, h=None, name=None):
    pic = slide.shapes.add_picture(
        str(path),
        Inches(x),
        Inches(y),
        width=Inches(w) if w else None,
        height=Inches(h) if h else None,
    )
    if name:
        pic.name = name
    return pic


def caption(slide, x, y, w, text, *, size=12, color=GREY):
    return text_box_in(
        slide,
        x,
        y,
        w,
        0.3,
        [rich(text)],
        size=size,
        color=color,
        align=PP_ALIGN.CENTER,
        name="그림 설명",
    )


def note_line(slide, text, y=6.3):
    text_box_in(slide, 0.3, y, 12.75, 0.3, [rich(text)], size=11, color=GREY, name="근거")


def white_titles(slide):
    """Slide titles sit on the layout's dark band: white Arial bold on every slide (user, 2026-10-04)."""

    title = slide.shapes.title
    if title is None or not title.has_text_frame:
        return
    for para in title.text_frame.paragraphs:
        for run in para.runs:
            run.font.bold = True
            run.font.color.rgb = WHITE
            rpr = run._r.get_or_add_rPr()
            for tag in ("a:latin", "a:ea", "a:cs"):
                for old in rpr.findall(qn(tag)):
                    rpr.remove(old)
            for tag in ("a:latin", "a:ea", "a:cs"):
                etree.SubElement(rpr, qn(tag)).set("typeface", "Arial")


GLYPH_FONT = {"∇": "Cambria Math", "≫": "Cambria Math"}


def fix_glyphs(slide):
    """Runs holding a glyph Times New Roman / Arial lack get a font that has it (∇ → Cambria Math)."""

    for shape in slide.shapes:
        frames = []
        if shape.has_text_frame:
            frames.append(shape.text_frame)
        if getattr(shape, "has_table", False) and shape.has_table:
            frames += [cell.text_frame for row in shape.table.rows for cell in row.cells]
        for frame in frames:
            for para in frame.paragraphs:
                for run in para.runs:
                    face = next((f for g, f in GLYPH_FONT.items() if g in run.text), None)
                    if face is None:
                        continue
                    rpr = run._r.get_or_add_rPr()
                    for tag in ("a:latin", "a:ea", "a:cs", "a:sym"):
                        for old in rpr.findall(qn(tag)):
                            rpr.remove(old)
                    for tag in ("a:latin", "a:ea", "a:cs"):
                        etree.SubElement(rpr, qn(tag)).set("typeface", face)


def move_slide(prs, slide, index):
    ids = prs.slides._sldIdLst
    for el in ids:
        if prs.part.related_part(el.rId) is slide.part:
            ids.remove(el)
            ids.insert(index, el)
            return
    raise ValueError("slide not found")


# ---- data ------------------------------------------------------------------------------------


def sweep_rows():
    out = {}
    for rpm in RPMS:
        with open(SWEEP / f"prediction_{rpm}rpm.csv", encoding="utf-8") as handle:
            handle.readline()
            rows = list(csv.DictReader(handle))
        d = {k: np.array([float(r[k]) for r in rows]) for k in rows[0]}
        z = np.load(ROOT / "results" / "cache" / "speed_sweep" / f"orbit_{rpm}rpm.npz")
        deep = d["out_curved_sep_um"] < 0.53
        th = d["theta_deg"]
        # the longest run of deep (Lambda < 1) contact on the OUT curved film
        runs, start, prev = [], None, None
        for t, f in zip(th, deep, strict=True):
            if f and start is None:
                start = t
            if not f and start is not None:
                runs.append((start, prev))
                start = None
            prev = t
        if start is not None:
            runs.append((start, prev))
        longest = max(runs, key=lambda r: r[1] - r[0]) if runs else None
        out[rpm] = {
            "bush": float(z["bush_friction_power_w"]),
            "curved": float(z["curved_friction_power_w"]),
            "flat": float(z["flat_friction_power_w"]),
            "seal": float(z["seal_contact_friction_power_w"]),
            "journal": float(z["journal_friction_power_w"]),
            "out_c_min": d["out_curved_sep_um"].min(),
            "in_c_min": d["in_curved_sep_um"].min(),
            "flat_min": min(d["out_flat_sep_um"].min(), d["in_flat_sep_um"].min()),
            "out_ec": (d["out_ec_um"].min(), d["out_ec_um"].max()),
            "in_ec": (d["in_ec_um"].min(), d["in_ec_um"].max()),
            "deep": longest,
            "fingerprint": str(z["fingerprint"]),
        }
    return out


# ---- skeleton edits --------------------------------------------------------------------------


def edit_cover(slide):
    text_box_in(
        slide,
        2.28,
        3.75,
        8.77,
        0.4,
        [rich(f"{VERSION} · {DATE} · 현 단계: {STAGE}")],
        size=16,
        align=PP_ALIGN.CENTER,
        name="버전·날짜·단계",
    )


def edit_contents(slide):
    box = next(sh for sh in slide.shapes if sh.has_text_frame and "연구 배경" in sh.text_frame.text)
    body = box.text_frame._txBody
    paras = body.findall(qn("a:p"))
    template = copy.deepcopy(paras[0])
    for p in paras:
        body.remove(p)
    items = [
        ("연구 배경 및 구조 검증 필요성", "완료", True),
        ("과제 목표 및 KPI", "완료", True),
        ("스윙 부시 거동·윤활 이론 모델 구축", "완료", True),
        ("수치해석 모델 구축 (시험 전 예측)", "완료", True),
        ("가시화 시험 방법론 구축 및 시험 결과", "진행 중", True),
        ("시험 정합성 확인 및 모델 개선", "예정", True),
        ("과제 활용 범위와 연구결과 총론", "예정", True),
        ("부록 A 이론 모델 상세식 · B 가시화 시험도 · C 원 데이터 · D 입력 물성·형상", "", False),
    ]
    for text, status, numbered in items:
        p = copy.deepcopy(template)
        for r in p.findall(qn("a:r")):
            p.remove(r)
        if not numbered:
            ppr = p.find(qn("a:pPr"))
            for b in ppr.findall(qn("a:buAutoNum")):
                ppr.remove(b)
            etree.SubElement(ppr, qn("a:buNone"))
            ppr.set("marL", "0")
            ppr.set("indent", "0")
        end = p.find(qn("a:endParaRPr"))
        for chunk in (text, f"  [{status}]" if status else ""):
            if not chunk:
                continue
            r = etree.Element(qn("a:r"))
            rpr = etree.SubElement(r, qn("a:rPr"))
            rpr.set("lang", "ko-KR")
            if chunk.startswith("  ["):
                rpr.set("sz", "1400")
                fill = etree.SubElement(rpr, qn("a:solidFill"))
                etree.SubElement(fill, qn("a:srgbClr")).set("val", str(BADGE[status]))
            etree.SubElement(r, qn("a:t")).text = chunk
            if end is not None:
                end.addprevious(r)
            else:
                p.append(r)
        body.append(p)
    box.width = Inches(11.5)


# ---- section 1 (one compact addition) --------------------------------------------------------


def slide_literature(prs, layout):
    s = new_slide(
        prs,
        layout,
        "1. 연구 배경 - 선행 모델링 연구",
        "압축기 마찰·클리어런스 모델링 선행 연구와 본 과제의 위치",
        source="출처: old_ppt p.47–48",
    )
    rows = [
        [
            rich("Zhilong et al., Int. J. Refrig., 2020"),
            rich("스윙 압축기 내부 마찰 저항 분석, 윤활막 압력은 외력으로만 가정"),
        ],
        [
            rich("Xi et al., Case Stud. Therm. Eng., 2022"),
            rich("마찰 저항 총합만 비교, 클리어런스 관측값은 검증에 쓰지 못함"),
        ],
        [
            rich("Dongjun et al., Int. J. Refrig., 2025"),
            rich("로터리 압축기, 다물체 동역학 + Reynolds 식으로 샤프트·베인 클리어런스 모델링"),
        ],
    ]
    _table(s, 0.5, 1.5, [4.2, 8.1], rows, header=["문헌", "내용"], size=14, row_h=0.5)
    prose(
        s,
        0.5,
        3.75,
        12.3,
        1.0,
        [
            (
                "p",
                "본 과제의 위치: 스윙 부시의 9자유도 거동과 유막·접촉을 함께 풀고, 그 결과를 가시화 시험의 "
                "클리어런스 측정과 직접 비교한다.",
            ),
        ],
        size=16,
    )
    _summary(
        s, rich("본 과제는 9자유도 모델 예측을 가시화 시험의 클리어런스 측정과 직접 비교한다.")
    )
    return s


# ---- section 3 -------------------------------------------------------------------------------


def _label_mm(slide, fr, xy_mm, text, *, w=1.2, size=12, color=BLACK, align=PP_ALIGN.CENTER):
    x, y = fr.inches(*xy_mm)
    x0 = x - w / 2 if align == PP_ALIGN.CENTER else (x if align == PP_ALIGN.LEFT else x - w)
    box = text_box_in(
        slide,
        x0,
        y - 0.15,
        w,
        0.3,
        [rich(text)],
        size=size,
        color=color,
        align=align,
        name=f"라벨 {text[:10]}",
    )
    box.text_frame.word_wrap = False
    return box


def _leader(slide, fr, at_mm, label_in, text, *, w=1.1, align=PP_ALIGN.LEFT, size=12):
    """A part name at ``label_in`` (inches, left-middle or right-middle) with a line to ``at_mm``."""

    lx, ly = label_in
    end = (lx, ly) if align == PP_ALIGN.LEFT else (lx + w, ly)
    seg_in(slide, end, fr.inches(*at_mm), line=GREY, width=0.75, name=f"지시선 {text[:6]}")
    box = text_box_in(
        slide,
        lx if align == PP_ALIGN.LEFT else lx,
        ly - 0.15,
        w,
        0.3,
        [rich(text)],
        size=size,
        align=align,
        name=f"부품 {text[:8]}",
    )
    box.text_frame.word_wrap = False


def _arrow_mm(slide, fr, p0, p1, colour):
    seg(slide, fr, p0, p1, line=colour, width=1.75, tail=True, arrow="med", name="자유도 화살표")


def _turn_mm(slide, fr, centre, radius, a0, a1, colour):
    freeform(
        slide,
        fr,
        arc_mm(radius, a0, a1, 24, centre),
        closed=False,
        line=colour,
        width=1.5,
        tail=True,
        arrow="med",
        name="자유도 회전 화살표",
    )


def slide_pred_base(prs, layout, sw):
    r = sw[1800]
    s = new_slide(
        prs,
        layout,
        "4. 수치해석 모델 구축 - 시험 전 예측 (기준 조건)",
        "기준 조건 예측 — 1800 rpm, 흡입 0.82 / 토출 3.24 / 리세스 4.0 MPa abs",
        source=f"출처: scripts/predict_speed_sweep.py 1800, physics {r['fingerprint']}, 2026-10-04",
    )
    # pictures 3.55 in tall (bottom 4.9) so the captions sit BELOW the axis labels (review v2 p.18)
    picture(s, FIGS / "sweep_out_curved_separation.png", 0.55, 1.35, h=3.55)
    picture(s, FIGS / "sweep_out_eccentricity.png", 7.0, 1.35, h=3.55)
    caption(
        s, 0.3, 4.97, 6.4, "$B_D$ 곡면 최소 분리, 점선 $4\\sigma$ 아래는 돌기 하중 > 0", color=PRED
    )
    caption(s, 6.75, 4.97, 6.4, "$B_D$ 곡면 편심 $|\\b{e}_c| = |O_p − O_g|$", color=PRED)
    d = r["deep"]
    prose(
        s,
        0.4,
        5.35,
        12.5,
        0.9,
        [
            (
                "b",
                f"$B_D$ 곡면: 최소 분리 {r['out_c_min']:.2f} µm (침투), $\\Lambda < 1$ 접촉 구간 $\\theta$ ≈ {d[0]:.0f}–{d[1]:.0f}°; "
                f"$B_S$ 곡면 최소 {r['in_c_min']:.2f} µm; 평면 최소 {r['flat_min']:.2f} µm (전 구간 $\\Lambda < 4$)",
            ),
            (
                "b",
                f"편심 범위 $B_D$ {r['out_ec'][0]:.0f}–{r['out_ec'][1]:.0f} µm, $B_S$ {r['in_ec'][0]:.0f}–{r['in_ec'][1]:.0f} µm; 피스 자세각 변화 < 0.003°",
            ),
        ],
        size=13,
    )
    _summary(
        s,
        rich(
            "토출측 피스는 사이클 절반 이상을 곡면 접촉 상태로 지나고, 자세각은 거의 변하지 않는다."
        ),
    )
    return s


def slide_s5_strategy(prs, layout):
    s = new_slide(
        prs,
        layout,
        "5. 가시화 시험 방법론 - 측정 전략과 검증 질문",
        "표면 추적에 의한 간극 재구성 — 측정 전략과 검증 질문",
        source="출처: Part B §5.0–5.2",
    )
    badge(s, "진행 중")
    steps = ["영상", "패치 변위", "몸체 강체 자세", "9자유도", "클리어런스"]
    w, gap = 2.2, 0.38
    for k, t in enumerate(steps):
        x = 0.4 + k * (w + gap)
        card(
            s,
            x,
            1.45,
            w,
            0.55,
            t,
            fill=NUMERIC_TINT,
            edge=NUMERIC,
            size=14,
            head_color=NUMERIC,
            anchor=MSO_ANCHOR.MIDDLE,
            align=PP_ALIGN.CENTER,
        )
        if k:
            arrow(s, (x - gap + 0.04, 1.72), (x - 0.04, 1.72), color=NUMERIC, width=2.0)
    rows = [
        [
            rich("Q1"),
            rich("부시는 크랭크각에 따라 홈 안 어디에, 어떤 자세로 있는가"),
            rich("몸체별 $(u, v, \\theta)$ → 9자유도"),
        ],
        [
            rich("Q2"),
            rich("운전 중 클리어런스는 공칭값과 얼마나 다른가"),
            rich("$C_{meas}$ = 접촉–접촉 법선 상대변위 범위"),
        ],
        [
            rich("Q3"),
            rich("접촉(혼합윤활)은 어느 크랭크각 구간에서 생기는가"),
            rich("상대변위 정체 구간 ↔ 돌기 접촉력 > 0"),
        ],
        [
            rich("Q4"),
            rich("측정으로 판별할 수 없는 간극 하한은 얼마인가"),
            rich("정지 노이즈 바닥 + 알고리즘 바닥"),
        ],
    ]
    _table(
        s,
        0.4,
        2.25,
        [0.6, 6.2, 5.7],
        rows,
        header=["", "검증 질문", "영상에서 얻는 산출량"],
        size=12,
        row_h=0.42,
    )
    prose(
        s,
        0.4,
        4.5,
        12.5,
        1.7,
        [
            (
                "b",
                "장비: Photron FASTCAM Mini UX50 (1280 × 1024, 10 µm 픽셀, 글로벌 셔터, 풀해상도 최대 2,000 fps), 180 mm 망원, 석영 관측창 R 11 mm — 배치·조명은 부록 B",
            ),
            (
                "b",
                "요구사양: 클리어런스 10–28 µm 가정 → 0.46–2.15 px, 10 % 정확도 → 0.046–0.215 px (잠정 13–21.6 µm/px)",
            ),
            (
                "b",
                "스케일 기준은 영상 속 부시 실측 폭 3.980 mm (매 프레임 캘리브레이션); 알고리즘 오차는 합성 영상 벤치로 사전 측정",
            ),
        ],
        size=13,
    )
    _summary(
        s,
        rich(
            "µm급 간극은 픽셀보다 작아 틈으로 보이지 않으므로, 틈의 가시성은 측정의 전제가 아니다."
        ),
    )
    return s


def slide_s5_view(prs, layout):
    s = new_slide(
        prs,
        layout,
        "5. 가시화 시험 방법론 - 예상 촬영 모습",
        "예상 촬영 화면 — 관측창 (0, 29) mm, R 11 mm, 기준 조건 궤도",
        source="출처: Part B §5.4 (R2); scripts/make_stage5_figures.py; old_ppt p.64–65",
    )
    for k, a in enumerate((0, 90, 180, 270)):
        picture(s, FIGS / f"window_view_theta{a:03d}.png", 0.3 + k * 2.6, 1.35, w=2.5)
    picture(s, ASSETS / "deck" / "prelim_bush_photo.jpg", 10.75, 1.45, w=2.35)
    caption(s, 10.65, 2.85, 2.55, "예비 촬영 (보로실리케이트 창)", size=10, color=MEAS)
    prose(
        s,
        0.4,
        4.15,
        12.5,
        2.1,
        [
            (
                "b",
                "몸체·점 기호는 3장 '기준점과 몸체 기호'의 정의를 따른다. 점묘 = 패치 후보 (전 사이클 동안 창 안에 남는 피스 면, 피스당 약 22 mm²)",
            ),
            (
                "b",
                "피스 가시 면적: 최소 57 % ($\\theta$ = 180°, 하사점), $\\theta$ ≈ 0–80°, 280–360° 에서 100 %",
            ),
            (
                "b",
                "로터 끝면 $C$ 는 전 크랭크각에서 창 면적의 11–38 % 를 차지 → 로터 3자유도도 원리적으로 관측 가능 (모델 형상 기준, CAD 재확인 필요)",
            ),
            (
                "b",
                "예비 촬영에서 오른쪽 부시는 가공 텍스처가 보이고, 왼쪽은 포화 영역이 크다 → 조명·편광 개선 대상",
            ),
        ],
        size=13,
    )
    _summary(
        s, rich("가장 불리한 하사점에서도 피스마다 절반 이상이 보이며, 패치는 그 공통 영역에 둔다.")
    )
    return s


def slide_s5_chain(prs, layout):
    s = new_slide(
        prs,
        layout,
        "5. 가시화 시험 방법론 - 영상에서 9자유도·클리어런스까지",
        "영상 처리 흐름 — 다중 패치 강체 피팅 → 해석 상태벡터 → 간극 재구성",
        source="출처: Part B §5.5–5.8, 5.11 (R3, R4); docs/notation.md",
    )
    panel(s, 0.4, 1.45, 6.2, 1.0)
    equations(
        s,
        0.55,
        1.52,
        6.0,
        0.9,
        [
            [
                (
                    "m",
                    lambda: cat(
                        u("min "),
                        nary(
                            "∑",
                            cat(
                                sub(v("w"), v("i")),
                                u(" ‖"),
                                sub(v("q"), v("i")),
                                u(" − ("),
                                v("R"),
                                sub(v("p"), v("i")),
                                u(" + "),
                                v("t"),
                                u(")‖"),
                                sup(u(""), u("2")),
                            ),
                            v("i"),
                            under=True,
                        ),
                    ),
                )
            ],
            [
                (
                    "m",
                    lambda: cat(
                        v("g"),
                        paren(cat(v("s"), u(", "), v("θ"))),
                        u(" = "),
                        sub(v("g"), u("0")),
                        paren(v("s")),
                        u(" + "),
                        bv("δ"),
                        paren(v("θ")),
                        u("·"),
                        bv("n"),
                        paren(v("s")),
                    ),
                )
            ],
        ],
        size=14,
    )
    prose(
        s,
        0.4,
        2.55,
        6.2,
        1.6,
        [
            (
                "b",
                "몸체당 패치 ≥ 3, ZNCC·RANSAC으로 이상 패치 제외 (Horn 1987, Umeyama 1991, Pan 2009)",
            ),
            (
                "b",
                "하우징 패치 출력 = 0 → 영점·진동 상시 감시; 잔차가 커지는 위상 = 변형·면외 운동",
            ),
            (
                "b",
                "$C_{meas} = \\max_\\theta[\\b{δ}·\\b{n}] − \\min_\\theta[\\b{δ}·\\b{n}]$, 절대값은 접촉 이벤트 또는 CMM $g_0(s)$",
            ),
        ],
        size=12,
    )
    rows = [
        [rich("로터 변위·스윙"), rich("$e_{jx}$, $e_{jy}$, $\\delta\\varphi_r$"), rich("$C$ 패치")],
        [
            rich("$B_D$ 위치·자세"),
            rich("$x_d$, $y_d$, $\\varphi_d$"),
            rich("$B_D$ 패치"),
        ],
        [
            rich("$B_S$ 위치·자세"),
            rich("$x_s$, $y_s$, $\\varphi_s$"),
            rich("$B_S$ 패치"),
        ],
        [rich("면외 기울기 $\\gamma$"), rich("코드에 없음"), rich("관측 불가, $s(t)$로 감시")],
    ]
    _table(
        s,
        6.9,
        1.45,
        [1.9, 2.6, 1.6],
        rows,
        header=["관측량", "코드 상태", "출처 패치"],
        size=11,
        row_h=0.4,
    )
    rows2 = [
        [
            rich("곡면 ← $\\b{δ}_{BC}$"),
            rich("$h_c(\\beta) = c_c − (e_x\\cos\\beta + e_y\\sin\\beta)$"),
            rich("$\\beta$: $O_g$ 기준 홈 둘레각, 반시계 +"),
        ],
        [
            rich("평면 ← $\\b{δ}_{BF}$"),
            rich("$h_f(s) = (c_f − \\delta_k) + s\\,\\varphi_k$"),
            rich("$s$: 젖은 패드 중앙 0, 마우스 쪽 +"),
        ],
    ]
    _table(
        s,
        6.9,
        3.65,
        [1.25, 2.95, 1.9],
        rows2,
        header=["막", "코드 h(s) ↔ g(s, θ)", "좌표"],
        size=11,
        row_h=0.45,
    )
    steps = [
        "촬영 (감마 1, raw)",
        "치수 캘리브레이션",
        "몸체 분할",
        "패치 추적",
        "강체 피팅",
        "9자유도",
        "간극·접촉",
        "위상평균",
        "자기검증",
    ]
    w, gap = 1.31, 0.09
    for k, t in enumerate(steps):
        card(
            s,
            0.4 + k * (w + gap),
            5.15,
            w,
            0.6,
            t,
            fill=BODY_TINT,
            edge=GREY,
            size=10,
            head_size=11,
            anchor=MSO_ANCHOR.MIDDLE,
            align=PP_ALIGN.CENTER,
        )
    note_line(
        s,
        "비교 계층: 바닥보다 큰 간극은 궤적 직접 비교, 바닥 근처는 위상평균 후 불확도 구간, 바닥 이하는 상한 진술 (§5.11).",
        y=5.85,
    )
    _summary(
        s,
        rich("면내 3자유도 × 3몸체 = 9자유도가 원리적으로 모두 관측되고, 면외 운동은 감시만 한다."),
    )
    return s


def slide_s5_conditions(prs, layout, sw):
    s = new_slide(
        prs,
        layout,
        "5. 가시화 시험 방법론 - 시험 조건별 예측과 캘리브레이션",
        "조건별 예측값과 캘리브레이션 — 오차는 측정으로 확정",
        source="출처: Part B §5.9–5.10 (R5, R8); old_ppt p.59–62, 65; results/data/speed_sweep",
    )
    rows = [[rich("T0"), rich("정지, 무압"), rich("노이즈 바닥, Go/No-go"), rich("—")]]
    for tid, rpm, purpose in (
        ("T2", 1800, "1차 검증 (기준)"),
        ("T3", 3600, "속도 의존성"),
        ("T3", 5400, "속도 의존성"),
        ("T3", 7200, "속도 의존성"),
    ):
        r = sw[rpm]
        d = r["deep"]
        rows.append(
            [
                rich(tid),
                rich(f"{rpm} rpm, 0.82/3.24 MPa abs"),
                rich(purpose),
                rich(
                    f"곡면 접촉 {d[0]:.0f}–{d[1]:.0f}°, $|e_c|$ {r['out_ec'][0]:.0f}–{r['out_ec'][1]:.0f} µm"
                ),
            ]
        )
    rows.append(
        [
            rich("T1, T4"),
            rich("저속·저차압 / 토출압 변화"),
            rich("점검 / 하중 의존성"),
            rich("TBD (조건 미확정)"),
        ]
    )
    _table(
        s,
        0.4,
        1.45,
        [0.75, 2.6, 1.9, 3.3],
        rows,
        header=["ID", "조건", "목적", "예측 (토출측 피스)"],
        size=11,
        row_h=0.42,
    )
    prose(
        s,
        0.4,
        4.55,
        8.6,
        1.7,
        [
            ("h", "캘리브레이션 (Geng et al., Tribol. Int. 133, 2019 §2.3 절차)"),
            (
                "b",
                "매 프레임 부시 폭 3.980 mm / 영상 픽셀 수 → $s(t)$ [µm/px]; 측정판은 조립 전 왜곡 확인용",
            ),
            (
                "b",
                "실측: 기준 치수 참값, $s(t)$ 반복성, 정지 ≥ 100 프레임 노이즈 바닥 — 합성 벤치: 서브픽셀 바이어스·블러·오염 패치 (TBD)",
            ),
        ],
        size=12,
    )
    rows2 = [
        [rich("Circular Hough"), rich("3.14"), rich("3.04")],
        [rich("Centroid"), rich("1.34"), rich("1.57")],
        [rich("Weighted centroid"), rich("0.83"), rich("1.42")],
        [rich("Gaussian fitting"), rich("0.89"), rich("1.12")],
    ]
    _table(
        s,
        9.3,
        1.45,
        [1.7, 1.0, 1.1],
        rows2,
        header=["중심 검출 (예비)", "σ 균일 µm", "σ 불균형 µm"],
        size=10,
        row_h=0.38,
    )
    picture(s, ASSETS / "deck" / "distortion_map.png", 9.4, 3.5, w=2.6)
    caption(
        s, 9.1, 5.75, 4.0, "예비: 500 µm 피치 도트, 시야 외곽 최대 1.5 µm 왜곡", size=10, color=MEAS
    )
    _summary(
        s,
        rich("예비 실험의 가우스 피팅 σ ≈ 1.1 µm, 실제 부시 영상의 바닥은 정지 촬영으로 확정한다."),
    )
    return s


def slide_s5_plan(prs, layout):
    s = new_slide(
        prs,
        layout,
        "5. 가시화 시험 방법론 - Go/No-go, Plan B, 향후 항목",
        "본 시험 직전 정지 상태 점검과 대안",
        source="출처: Part B §5.11–5.15",
    )
    rows = [
        [rich("오른쪽 부시"), rich("GO"), rich("텍스처 대비 확보, 자가 시프트 통과")],
        [rich("슬라이더 (베인)"), rich("조건부 GO"), rich("대비 낮음 — 노출·조명에 민감")],
        [rich("왼쪽 부시"), rich("보류"), rich("포화 영역 큼 → 조명 재배치·노출 브래킷")],
        [rich("정지 노이즈 바닥"), rich("미실측"), rich("≥ 100 프레임 정지 촬영 필요")],
    ]
    _table(
        s,
        0.4,
        1.45,
        [1.8, 1.2, 3.6],
        rows,
        header=["몸체", "판정", "관찰 (예비 정지 사진 기준)"],
        size=11,
        row_h=0.42,
    )
    note_line(s, "No-go 순서: 조명 재배치 → 교차 편광 → 배율 증대 → Plan B", y=3.6)
    card(
        s,
        0.4,
        4.0,
        3.15,
        1.75,
        "Plan B-1 부시 마킹",
        ["Nishimura 2018: Ø약 200 µm 에칭 마커, 3000 fps", "축방향 끝면, 몸체당 3개 이상"],
        fill=EOM_TINT,
        edge=EOM,
        size=11,
        head_size=13,
        head_color=EOM,
    )
    card(
        s,
        3.75,
        4.0,
        3.15,
        1.75,
        "Plan B-2 간극 확대",
        ["Geng 2019: 30 → 300 µm 확대", "확대 부시로 교체, 에지 거리법과 추적법 교차 검증"],
        fill=EOM_TINT,
        edge=EOM,
        size=11,
        head_size=13,
        head_color=EOM,
    )
    prose(
        s,
        7.2,
        1.45,
        5.8,
        4.4,
        [
            ("h", "향후 항목"),
            (
                "b",
                "시험: 조명 재설계, 부시 치수·노이즈 바닥 실측, 크랭크각 인코더 동기, $g_0(s)$ 측정",
            ),
            (
                "b",
                "해석: $C_{meas}$를 공칭 대신 입력해 재해석, 2-D Reynolds·희석 점도 (구현 범위 장)",
            ),
            ("b", "출력: 크랭크각별 9자유도·분리·접촉 CSV (results/data/speed_sweep 형식)"),
            ("b", "알고리즘: 합성 영상 벤치 (SYNTHETIC_BENCH_SPEC.md)"),
            ("w", "R9 (확대 클리어런스 150/200/300 µm 예측): 미실행 — 다음 단계"),
            ("h", "확인 필요"),
            ("b", "시험 조건 (회전수·압력·작동유체), 확정 µm/px·fps, 인코더 유무, 베인 고정 여부"),
        ],
        size=12,
    )
    _summary(
        s, rich("판정은 정지 사진 1장 기준의 잠정값이며, 본 시험 직전 정지 촬영으로 확정한다.")
    )
    return s


# ---- sections 6-7, appendices, history -------------------------------------------------------


def slide_placeholder(prs, layout, title, subtitle, lines, source):
    s = new_slide(prs, layout, title, subtitle, source=source)
    badge(s, "예정")
    prose(s, 0.5, 1.5, 12.3, 4.5, [("b", t) for t in lines], size=16)
    return s


def slide_appendix_a1(prs, layout):
    s = new_slide(
        prs,
        layout,
        "부록 A. 이론 모델 상세식 (1)",
        "이론 모델 상세식과 확인 목적",
        source="출처: old_ppt p.5, 40, 50–53; 코드 geometry.py, chamber.py, films.py",
    )
    items = [
        (
            "크랭크핀·홈 중심",
            lambda: cat(
                sub(v("O"), v("j")),
                u(" = "),
                v("e"),
                u("(sin "),
                v("θ"),
                u(", cos "),
                v("θ"),
                u("),   "),
                sub(v("O"), v("g")),
                u(" = "),
                sub(v("O"), v("b")),
                u(" + "),
                sub(v("ℓ"), v("g")),
                v("n̂"),
            ),
            "피스가 따라가는 홈 위치 — 9자유도 편차의 기준",
        ),
        (
            "챔버 압력 (압축)",
            lambda: cat(
                sub(v("p"), v("c")),
                u(" = "),
                sub(v("p"), u("suc")),
                sup(paren(frac(sub(v("V"), u("0")), sub(v("V"), v("c")))), v("n")),
                u(",  "),
                v("n"),
                u(" = 1.07"),
            ),
            "롤러·피스에 걸리는 가스 하중과 유막 끝 압력",
        ),
        (
            "곡면막 간극",
            lambda: cat(
                sub(v("h"), v("c")),
                u(" = "),
                sub(v("c"), v("c")),
                u(" − ("),
                sub(v("e"), v("x")),
                u(" cos "),
                v("β"),
                u(" + "),
                sub(v("e"), v("y")),
                u(" sin "),
                v("β"),
                u(")"),
            ),
            "피스 편심이 곡면 간극을 어떻게 바꾸는지 — 측정 $g(s, \\theta)$와 1:1",
        ),
        (
            "평면막 간극",
            lambda: cat(
                sub(v("h"), v("f")),
                u(" = ("),
                sub(v("c"), v("f")),
                u(" − "),
                sub(v("δ"), v("k")),
                u(") + "),
                v("s"),
                sub(v("φ"), v("k")),
            ),
            "베인 쪽 접근량과 자세각이 만드는 쐐기",
        ),
        (
            "1-D Reynolds",
            lambda: cat(
                d_dx(cat(sup(v("h"), u("3")), frac(cat(u("d"), v("p")), cat(u("d"), v("ξ"))))),
                u(" = 6"),
                v("μ"),
                v("U"),
                frac(cat(u("d"), v("h")), cat(u("d"), v("ξ"))),
                u(" + 12"),
                v("μ"),
                frac(cat(u("∂"), v("h")), cat(u("∂"), v("t"))),
            ),
            "유막 압력 → 피스 하중, 쐐기와 스퀴즈 효과",
        ),
    ]
    for k, (name, eq, purpose) in enumerate(items):
        y = 1.45 + k * 0.95
        text_box_in(s, 0.4, y + 0.15, 2.2, 0.4, [rich(name)], size=13, name="식 이름")
        equations(s, 2.6, y, 5.6, 0.85, [[("m", eq)]], size=15)
        text_box_in(
            s,
            8.4,
            y + 0.1,
            4.6,
            0.7,
            [rich("목적: " + purpose)],
            size=12,
            color=THEORY,
            name="식 목적",
        )
    return s


def slide_appendix_a2(prs, layout):
    s = new_slide(
        prs,
        layout,
        "부록 A. 이론 모델 상세식 (2)",
        "접촉, 운동방정식, 수치 갱신",
        source="출처: old_ppt p.3, 6, 20, 28, 39; 코드 contact.py, dynamics.py",
    )
    items = [
        (
            "G–T 접촉압",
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
            "유막이 못 받는 하중을 돌기가 나누는 정도 — 접촉 구간 판정",
        ),
        (
            "시일 법선력",
            lambda: cat(
                sub(v("N"), v("c")),
                u(" = "),
                sup(
                    paren(
                        frac(cat(sub(v("δ"), v("s")), sup(v("L"), u("0.8"))), sub(v("C"), v("P")))
                    ),
                    u("1/0.9"),
                ),
            ),
            "롤러–실린더 접촉 하중과 마찰 손실",
        ),
        (
            "롤러 자세",
            lambda: cat(
                sub(v("I"), v("r")),
                cat(u("δ"), sub(ddot(v("φ")), v("r"))),
                u(" = "),
                M("gas"),
                u(" + "),
                M("fric", "j"),
                u(" + "),
                nary(
                    "∑",
                    cat(
                        u("["),
                        paren(cat(sub(v("O"), v("g")), u(" − "), sub(v("O"), v("b")))),
                        u(" × (−"),
                        subsup(bv("F"), _osub("c", "k"), u("tot")),
                        u(")]"),
                        sub(u(""), v("z")),
                    ),
                    v("k"),
                    under=True,
                ),
                u(" + "),
                M("seal"),
                u(" − "),
                sub(v("I"), v("r")),
                sub(ddot(v("φ")), u("ref")),
            ),
            "부시 반작용이 롤러 스윙에 주는 영향",
        ),
        (
            "피스 자세",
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
            "자세각 $\\varphi_k$ — 측정 $\\psi$와 직접 비교",
        ),
        (
            "BDF 뉴턴 보정",
            lambda: cat(
                paren(cat(v("I"), u(" − "), v("c"), v("J"))),
                u("Δ"),
                bv("d"),
                u(" = "),
                v("c"),
                bv("f"),
                u(" − "),
                bv("ψ"),
                u(" − "),
                bv("d"),
                u(",  "),
                v("c"),
                u(" = "),
                frac(cat(u("Δ"), v("t")), sub(v("α"), v("k"))),
            ),
            "강성 ODE의 음함수 전진 — 스텝 수렴 조건",
        ),
    ]
    for k, (name, eq, purpose) in enumerate(items):
        y = 1.45 + k * 0.95
        text_box_in(s, 0.4, y + 0.15, 2.2, 0.4, [rich(name)], size=13, name="식 이름")
        equations(s, 2.6, y, 5.8, 0.85, [[("m", eq)]], size=14)
        text_box_in(
            s,
            8.6,
            y + 0.1,
            4.4,
            0.7,
            [rich("목적: " + purpose)],
            size=12,
            color=THEORY,
            name="식 목적",
        )
    return s


def slide_appendix_d(prs, layout):
    s = new_slide(
        prs,
        layout,
        "부록 D. 입력 물성·형상",
        "코드 입력값과 출처",
        source="출처: 코드 src/mochi; docs/notation.md; 실측 PDF (assets/from_user/bush_measurements)",
    )
    rows = [
        [rich("편심 $e$ / 레버 $\\ell_g$"), rich("4.5 / 25 mm"), rich("도면, 실측 4.500")],
        [
            rich("$R_g$ / $R_p$ / 피스 두께"),
            rich("8.0005 / 7.972 / 3.980 mm"),
            rich("도면 2026-10-01, 실측 일치"),
        ],
        [rich("부시 높이 / 축방향 간극"), rich("20.983 mm / 8.5 µm (측당)"), rich("도면")],
        [
            rich("$c_c$ / $c_f$ / $c_j$"),
            rich("28.5 / 13 / 11 µm"),
            rich("도면·실측에서 계산 ($c_f$: 실측 베인 7.998)"),
        ],
        [rich("회전수"), rich("1800 (기본), 3600, 5400, 7200 rpm"), rich("이번 예측 실행")],
        [
            rich("흡입 / 토출 / 리세스"),
            rich("0.82 / 3.24 / 4.0 MPa abs"),
            rich("ARI 조건, 크랭크실 압력"),
        ],
        [rich("냉매 / 폴리트로픽 $n$"), rich("R410A / 1.07"), rich("CoolProp 등엔트로피 맞춤")],
        [rich("오일 점도 $\\mu$"), rich("0.010 Pa·s"), rich("POE VG68 (온도·희석 미반영)")],
        [
            rich("$\\sigma$ / $\\beta_a$ / $\\eta$ / $E′$"),
            rich("0.53 µm / 10 µm / $10^{10}$ m$^{−2}$ / 115 GPa"),
            rich("가정 (연마, 강–강)"),
        ],
        [rich("$\\mu_b$ / 시일 $\\mu$"), rich("0.10 / 0.10"), rich("가정")],
        [rich("질량 롤러 / 피스"), rich("0.275 kg / 6.341 g"), rich("CAD (old p.36)")],
    ]
    _table(s, 0.4, 1.4, [3.3, 4.4, 4.8], rows, header=["항목", "값", "출처"], size=12, row_h=0.4)
    return s


def slide_history(prs, layout):
    s = new_slide(
        prs,
        layout,
        "변경 이력",
        "버전, 날짜, 변경 섹션, 요약",
        source="SWING_BUSH_PPT_SPEC.md A1 운영 규칙",
    )
    rows = [
        [
            rich("v1.5"),
            rich("2026-10-04"),
            rich("3·4·5장, 부록 A·B·D, 목차"),
            rich(
                "old PPT 재배치, 형상 실측 반영, 1800–7200 rpm 예측 실행, 5장 Part B 다섯 장 요약"
            ),
        ],
        [
            rich("v1.6"),
            rich("2026-10-04"),
            rich(
                "공통, 3장 (형상·기준점·자유도·챔버압·유막·접촉·운동방정식 3장), 4장 (시간·공간 차분, 구현 범위, 회전수, 문헌), 5장 (fps–시야), 부록 B·D"
            ),
            rich(
                "DRAFT_REVIEW_v1 반영: 기호·색 통일, 치수 한 열(실측 기준), 베인 폭 실측 7.998 mm 를 코드에 반영(평면 간극 12 → 13 µm) 후 예측 재실행, 카메라 Mini UX50"
            ),
        ],
        [
            rich("v1.7"),
            rich("2026-10-04"),
            rich(
                "전 장 소제목, 3장 (형상·기준점·유막 풀이 영역), 4장 (시간 차분 2장, 공간 차분 2장, 기준 조건 예측 2장), 5장 (영상 처리 흐름)"
            ),
            rich(
                "DRAFT_REVIEW_v2 반영: 소제목 명사형, 간극 결정 정정 ($\\b{δ}_{BC}$ / $\\b{δ}_{BF}$), BDF 변수 전부 정의, Reynolds 유도·$g$ 두 종류·$p_{cav}$ 작동 확인 (1800 rpm 재실행), GIF 3종 (운동학, 풀이 영역, 네 간극), 캡션 겹침 수정"
            ),
        ],
        [
            rich("v1.8"),
            rich("2026-10-05"),
            rich("전 장 수식, 3장 (기준점·몸체 기호), 4장 (네 간극), 5장 (합성 벤치 3장 신설)"),
            rich(
                "수식 전부 MathType 개체로 교체, 몸체 기호 정지 그림 추가, 네 간극 GIF 를 부시 위치($O_g$·$O_s$·$O_d$ 함께)와 $h$–$\\theta$ 로 분리·정지 그림 삭제, 합성 영상 벤치 실행 결과 (기준 케이스·바이어스·측정 하한·스윕)"
            ),
        ],
    ]
    _table(
        s,
        0.4,
        1.5,
        [1.0, 1.4, 3.0, 7.1],
        rows,
        header=["버전", "날짜", "변경 섹션", "요약"],
        size=13,
        row_h=0.5,
    )
    return s


# ---- build -----------------------------------------------------------------------------------


#: Point colours, the same on every figure (review v1 common item: same symbol, same colour).
COL_O = BLACK
COL_OJ = RGBColor(0x2E, 0x7D, 0x4F)
COL_OG = RGBColor(0xC9, 0x8A, 0x1C)
COL_OS = RGBColor(0x2B, 0x6C, 0xB0)
COL_OD = RGBColor(0xC0, 0x5A, 0x1A)

#: Caricature of the groove: centres O_s / O_d pushed CARI_SHIFT mm off O_g toward their own
#: side, the real piece outline (fillets included) scaled about its centre so both films show.
#: True values: O_s - O_g = 20 um, c_c = 28.5 um, c_f = 13 um -- invisible at slide scale.
CARI_SHIFT = 1.5
CARI_GAP = 0.5


def _real_piece(side, scale, centre):
    """The real piece outline (bush_piece_outline_mm, fillets kept) scaled about O_s / O_d."""

    xs, ys = bush_piece_outline_mm(0.0, 0.0, side)
    return [(centre[0] + scale * x, centre[1] + scale * y) for x, y in zip(xs, ys, strict=True)]


def _gap_arrow(slide, fr, p0, p1, text, label_at, colour):
    seg(
        slide,
        fr,
        p0,
        p1,
        line=colour,
        width=1.25,
        head=True,
        tail=True,
        arrow="sm",
        name=f"간극 {text[:6]}",
    )
    _label_mm(slide, fr, label_at, text, w=0.9, size=11, color=colour)


def caricature_groove(slide, mc, box, *, dims=False, dof=False):
    """Groove, both pieces (real shape) and the vane in ``box``; O_g, O_s, O_d apart."""

    x, y, w, h = box
    zx, zy = mc.groove
    half = 10.5
    fr = Frame((x + w / 2, y + h / 2), min(w, h) / (2 * half), anchor_mm=(zx, zy))
    win = (zx - half, zx + half, zy - half, zy + half)
    box_in(slide, x, y, w, h, fill=WHITE, line=GREY, width=1.0, name="확대 틀")
    freeform(
        slide,
        fr,
        clip_polygon(mc.material, *win),
        closed=True,
        fill=ROTOR_FILL,
        line=None,
        name="확대 롤러",
    )
    for edge in mc.edges:
        for run in clip_polyline(edge, *win):
            freeform(slide, fr, run, closed=False, width=1.25, name="확대 롤러 윤곽")
    scale = (mc.r_groove - CARI_SHIFT - CARI_GAP) / mc.r_piece
    centres = {"s": (zx + CARI_SHIFT, zy), "d": (zx - CARI_SHIFT, zy)}
    for tag, side in (("s", 1.0), ("d", -1.0)):
        freeform(
            slide,
            fr,
            _real_piece(side, scale, centres[tag]),
            closed=True,
            fill=BUSH_FILL,
            line=BUSH_LINE,
            width=1.0,
            name=f"확대 피스 {tag}",
        )
    freeform(
        slide, fr, clip_polygon(mc.vane, *win), closed=True, fill=VANE, line=None, name="확대 베인"
    )
    for run in clip_polyline(mc.vane, *win):
        freeform(slide, fr, run, closed=False, width=1.25, name="확대 베인 윤곽")
    circle(slide, fr, mc.groove, 0.34, fill=COL_OG, line=WHITE, width=0.75, name="점 Og")
    _label_mm(slide, fr, (zx, zy + (3.7 if dof else 1.3)), "$O_g$", w=0.4, size=12, color=WHITE)
    for tag, colour in (("s", COL_OS), ("d", COL_OD)):
        c = centres[tag]
        circle(slide, fr, c, 0.34, fill=colour, line=WHITE, width=0.75, name=f"점 O{tag}")
        _label_mm(slide, fr, (c[0], zy - 1.3), f"$O_{tag}$", w=0.4, size=12, color=WHITE)
    r_drawn = scale * mc.r_piece
    flat_drawn = CARI_SHIFT + scale * mc.d_f
    if dims:
        _dim_radius(slide, fr, mc.groove, mc.r_groove, 148.0, "$R_g$", (zx + 4.2, zy - 8.7))
        _dim_radius(slide, fr, centres["s"], r_drawn, 35.0, "$R_p$", (zx + 6.4, zy + 6.6))
        _dim_radius(slide, fr, centres["d"], r_drawn, -35.0, "$R_p$", (zx - 6.4, zy + 6.6))
        yt = zy - 2.6
        arc_in = centres["s"][0] + math.sqrt(r_drawn**2 - (yt - zy) ** 2)
        seg(slide, fr, (zx + flat_drawn, yt), (arc_in, yt), name="치수 t_p", **DIM)
        _label_mm(slide, fr, (0.5 * (zx + flat_drawn + arc_in), yt - 1.2), "$t_p$", w=0.4, size=12)
        seg(slide, fr, centres["d"], (zx - flat_drawn, zy), name="치수 d_f", **DIM)
        _label_mm(
            slide,
            fr,
            (zx - 0.5 * (flat_drawn + CARI_SHIFT), zy - 2.6),
            "$d_f$",
            w=0.4,
            size=12,
            color=WHITE,
        )
        yw = zy + 8.6
        seg(slide, fr, (zx - mc.half_vane, yw), (zx + mc.half_vane, yw), name="치수 w_v", **DIM)
        _label_mm(slide, fr, (zx, yw + 1.1), "$w_v$", w=0.4, size=12, color=WHITE)
        # The two films: curved on the piece's own side, flat against the vane.
        _gap_arrow(
            slide,
            fr,
            (zx + CARI_SHIFT + r_drawn, zy + 0.0),
            (zx + mc.r_groove, zy + 0.0),
            "$h_{c,min}$",
            (zx + 8.9, zy + 1.6),
            CONTACT,
        )
        _gap_arrow(
            slide,
            fr,
            (zx + mc.half_vane, zy + 4.0),
            (zx + flat_drawn, zy + 4.0),
            "$c_f$",
            (zx + 5.4, zy + 4.9),
            CONTACT,
        )
    if dof:
        for tag, colour, length, side in (("s", COL_OS, 2.6, 1.0), ("d", COL_OD, 1.3, -1.0)):
            c = centres[tag]
            _arrow_mm(slide, fr, c, (c[0] + length, c[1]), THEORY)
            _arrow_mm(slide, fr, c, (c[0], c[1] + 2.6), THEORY)
            # rotation about O_s / O_d itself, counter-clockwise (+)
            a0, a1 = (135.0, 45.0) if side > 0 else (-45.0, -135.0)
            _turn_mm(slide, fr, c, 4.0, a0, a1, colour)
            _label_mm(
                slide,
                fr,
                (c[0] + side * 5.3, zy - 3.8),
                f"$\\varphi_{tag}$, $\\omega_{tag}$",
                w=0.8,
                size=11,
                color=colour,
            )
            _label_mm(
                slide,
                fr,
                (c[0] + side * 4.6, zy + 1.6),
                f"$x_{tag}$, $y_{tag}$",
                w=0.7,
                size=11,
                color=THEORY,
            )
    text_box_in(
        slide,
        x,
        y + h + 0.03,
        w,
        0.36,
        [rich("형상 유지, 간극·중심 간격만 과장 (실제 $O_s − O_g$ = 20 µm)")],
        size=10,
        color=GREY,
        align=PP_ALIGN.CENTER,
        name="과장 설명",
    )
    return fr


def _dim_radius(slide, fr, centre, radius, angle, text, label_at):
    seg(slide, fr, centre, polar(radius, angle, centre), name=f"치수 {text}", **RADIUS)
    _label_mm(slide, fr, label_at, text, w=0.45, size=12)


def fill_geometry(slide):
    """The skeleton's "3. … - 형상" slide: dimensioned mechanism, part names, one-value table."""

    body = next(ph for ph in slide.placeholders if ph.placeholder_format.idx == 1)
    body.left, body.top, body.width, body.height = (
        Inches(0.22),
        Inches(0.74),
        Inches(12.89),
        Inches(0.5),
    )
    fill_runs(
        body.text_frame.paragraphs[0],
        rich("그림 기호와 표 치수 — 실측값 기준 (실측 없는 항목만 코드값)"),
        20,
    )
    badge(slide, "완료")
    mc = Machine(0.0)
    fr = Frame((2.62, 4.3), 0.052)
    inset = (5.1, 1.4, 2.75, 2.75)
    draw_lengths(slide, mc, fr, None)
    zx, zy = mc.groove
    zoom = [
        (zx - 10.5, zy - 10.5),
        (zx + 10.5, zy - 10.5),
        (zx + 10.5, zy + 10.5),
        (zx - 10.5, zy + 10.5),
    ]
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
    for corner, target in (
        ((zx + 10.5, zy + 10.5), (inset[0], inset[1])),
        ((zx + 10.5, zy - 10.5), (inset[0], inset[1] + inset[3])),
    ):
        seg_in(
            slide,
            fr.inches(*corner),
            target,
            line=GREY,
            width=0.75,
            dash=MSO_LINE_DASH_STYLE.DASH,
            name="확대 연결선",
        )
    caricature_groove(slide, mc, inset, dims=True)
    _leader(slide, fr, polar(mc.bore, 232.0), (0.25, 6.3), "실린더·하우징 $H$", w=1.6)
    _label_mm(slide, fr, (13.0, -22.0), "로터 $C$", w=0.8, size=13)
    _label_mm(slide, fr, (-6.5, 9.5), "크랭크핀", w=0.85, size=11)
    _label_mm(slide, fr, (0.0, 45.5), "베인 $F$", w=1.0, size=12)
    _leader(slide, fr, polar(mc.bore, 19.0), (3.55, 1.95), "흡입 포트", w=0.95, size=11)
    _leader(
        slide,
        fr,
        polar(mc.bore, -17.0),
        (0.45, 1.95),
        "토출 포트",
        w=0.95,
        size=11,
        align=PP_ALIGN.RIGHT,
    )
    text_box_in(
        slide,
        inset[0],
        inset[1] + inset[3] + 0.4,
        inset[2],
        1.55,
        [
            rich("곡면 간극 ← 부시–홈 $\\b{δ}_{BC}$ (§5.7)"),
            rich("평면 간극 ← 부시–베인 $\\b{δ}_{BF}$"),
            rich("예시: $O_g$ 베인 중선 위 ($e_x$ = 0), $\\delta_0$ = 20 µm"),
            rich("→ $h_{c,min}$ = 28.5 − 20 = 8.5 µm"),
            rich("→ $c_f$ = 13 µm ($\\delta_0$ = 0 이면 −7 µm)"),
        ],
        size=11,
        name="클리어런스 산수",
    )
    rows = [
        ("$R_{cyl}$", "실린더 내경 반지름", "38.506", "실측 Ø77.012 (코드 38.5, 접선 가정)"),
        ("$R_r$", "로터 외경 반지름", "34.001", "실측 Ø68.002 (코드 34.0)"),
        ("$e$", "크랭크 편심 $O$–$O_j$", "4.500", "실측"),
        ("$\\ell_g$", "보어 중심–홈 중심", "25.0", "도면·코드"),
        ("$R_j$", "크랭크핀 반지름", "14.118", "실측 Ø28.236"),
        ("$c_j$", "핀–로터 반경 간극", "0.011", "실측 지름 간극 0.022"),
        ("$R_g$", "로터 홈 반지름 ($O_g$ 기준)", "8.0005", "실측 Ø16.001"),
        ("$R_p$", "부시 곡면 반지름 ($O_s$, $O_d$ 기준)", "7.972", "실측 Ø15.944"),
        ("$t_p$", "부시 폭", "3.980", "실측"),
        ("$d_f$", "피스 중심–평면", "3.992", "$R_p − t_p$"),
        ("$w_v$", "베인 두께", "7.998", "실측 (코드 반영 10-04)"),
        ("$H_b$", "부시 높이", "20.983", "실측"),
        ("$c_c$", "곡면 공칭 간극 (동심)", "0.0285", "$R_g − R_p$"),
        ("$c_f$", "평면 간극 (특수 경우 예시)", "0.013", "왼쪽 예시 ($e_x$ = 0)"),
    ]
    _table(
        slide,
        8.05,
        1.4,
        [0.7, 1.95, 0.8, 1.6],
        [[rich(a), rich(b), rich(c), rich(d)] for a, b, c, d in rows],
        header=["기호", "설명", "치수 (mm)", "비고"],
        size=10,
        row_h=0.3,
    )
    slide.notes_slide.notes_text_frame.text = (
        "출처: old_ppt p.2, 50, 75–76; 실측 assets/from_user/bush_measurements (21cc_가시화부품, 부시.pdf); "
        "코드 src/mochi/common/geometry.py, films.py:182–183 (film_thicknesses_m). 로터·실린더 반경은 코드에서 공칭 유지: "
        "chamber.py:188 이 접선 e = (ID − OD)/2 를 요구하는데 실측 e 4.500, ID 77.012, OD 68.002 는 5 µm 차이."
    )
    _summary(
        slide,
        rich(
            "곡면 간극은 부시–홈($\\b{δ}_{BC}$), 평면 간극은 부시–베인($\\b{δ}_{BF}$) 상대 자세로 각각 정해진다."
        ),
    )


def slide_points(prs, layout):
    s = new_slide(
        prs,
        layout,
        "3. 스윙 부시 거동 윤활 이론적 모델 - 기준점과 몸체 기호",
        "기준점·몸체 기호와 한 바퀴 운동 — 이후 모든 그림의 공통 정의",
        source="출처: 코드 geometry.prescribed_state; scripts/make_stage5_figures.py trajectory_plot",
    )
    picture(s, GIFS / "kinematics" / "kinematics.gif", 0.3, 1.3, h=4.0, name="운동학 GIF")
    text_box_in(
        s,
        0.3,
        5.32,
        4.0,
        0.6,
        [
            rich("궤적: $O_j$ 실선, $O_g$ 굵은 선, $O_s$ 파선, $O_d$ 점선 (± 20 µm, 겹침)"),
            rich("코드 운동학, 5°/프레임 × 72, 무한 반복"),
        ],
        size=10,
        color=GREY,
        name="GIF 범례",
    )
    picture(s, GIFS / "bodies" / "bodies_theta045.png", 4.4, 1.3, w=4.65, name="몸체 기호 그림")
    caption(
        s, 4.4, 5.12, 4.65, "$\\theta$ = 45°. 오른쪽 확대: $O_s$·$O_d$ 간격만 ×40 과장", size=10
    )
    rows = [
        ("$O$", "실린더 중심 (원점, 크랭크축)", COL_O),
        ("$O_j$", "크랭크핀 중심, 반지름 $e$ 원 위", COL_OJ),
        ("$O_b$", "로터 보어 중심 = $O_j$ + 저널 편심", COL_OJ),
        ("$O_g$", "로터 홈 중심, 베인 중선 위 $2e$ 왕복", COL_OG),
        ("$O_s$", "흡입측 피스 곡면 중심 ($O_g$ + 20 µm)", COL_OS),
        ("$O_d$", "토출측 피스 곡면 중심 ($O_g$ − 20 µm)", COL_OD),
    ]
    x0, y0 = 9.2, 1.35
    text_box_in(
        s, x0, y0, 3.9, 0.3, [rich("점 (색은 모든 그림에서 동일)")], size=12, name="점 제목"
    )
    for k, (sym, desc, colour) in enumerate(rows):
        yy = y0 + 0.36 + k * 0.33
        box_in(
            s,
            x0,
            yy + 0.07,
            0.15,
            0.15,
            shape=MSO_SHAPE.OVAL,
            fill=colour,
            line=None,
            name=f"점 색 {k}",
        )
        text_box_in(s, x0 + 0.22, yy, 0.6, 0.3, [rich(sym)], size=11, name=f"점 기호 {k}")
        text_box_in(s, x0 + 0.75, yy, 3.2, 0.3, [rich(desc)], size=10, name=f"점 설명 {k}")
    body = [
        [rich("$B_S$, $B_D$"), rich("부시 피스 흡입측 / 토출측")],
        [rich("$C$"), rich("로터 (홈 = 곡면막 상대면)")],
        [rich("$F$"), rich("베인 (평면막 상대면, 고정)")],
        [rich("$H$"), rich("하우징 = 실린더 (정지 기준)")],
    ]
    _table(s, x0, 3.75, [1.0, 2.9], body, header=["몸체", "의미"], size=10, row_h=0.3)
    text_box_in(
        s,
        4.4,
        5.55,
        8.7,
        0.45,
        [
            rich(
                "패치: 영상 위에 잡는 가상 창 (소프트웨어에서만, 부품 가공 없음). 몸체마다 3개 이상 → 몸체의 면내 위치·자세"
            )
        ],
        size=11,
        name="패치 정의",
    )
    _summary(
        s,
        rich(
            "$O_j$ 는 원을 돌고 $O_g$ 는 베인 중선을 왕복하며, $O_s$·$O_d$ 는 $O_g$ 에서 µm 단위로만 벗어난다."
        ),
    )
    return s


def slide_dof(prs, layout):
    s = new_slide(
        prs,
        layout,
        "3. 스윙 부시 거동 윤활 이론적 모델 - 자유도",
        "처방 크랭크각과 9자유도 — 로터 3 + 부시 피스 3 × 2",
        source="출처: old_ppt p.14–16, 37–38, 57–58; docs/notation.md §2",
    )
    rows = [
        [
            rich("로터 $C$"),
            rich("$e_{jx}$, $e_{jy}$"),
            rich("$O_b$ 의 $O_j$ 대비 편심 (월드 $x$, $y$)"),
        ],
        [
            rich("로터 $C$"),
            rich("$\\delta\\varphi_r$"),
            rich("처방 자세 대비 회전 편차 (반시계 +)"),
        ],
        [
            rich("$B_S$"),
            rich("$x_s$, $y_s$, $\\varphi_s$"),
            rich("$O_s$ 의 월드 위치, $O_s$ 둘레 회전 (베인 기준)"),
        ],
        [
            rich("$B_D$"),
            rich("$x_d$, $y_d$, $\\varphi_d$"),
            rich("$O_d$ 의 월드 위치, $O_d$ 둘레 회전 (베인 기준)"),
        ],
    ]
    _table(
        s, 0.4, 1.45, [1.1, 2.0, 3.4], rows, header=["몸체", "자유도", "의미"], size=12, row_h=0.46
    )
    prose(
        s,
        0.4,
        3.95,
        6.8,
        2.3,
        [
            (
                "b",
                "축: 그림의 화살표 = 월드 $+x$ (흡입측), $+y$ (베인 쪽) — $x_s$, $x_d$ 모두 같은 방향",
            ),
            (
                "b",
                "각속도 $\\omega_s = \\dot\\varphi_s$, $\\omega_d = \\dot\\varphi_d$, 기준점은 각각 $O_s$, $O_d$",
            ),
            (
                "b",
                "피스 자세식: $I_p\\,\\dot\\omega_s = \\sum M$ (모멘트는 $O_s$ 둘레), $B_D$ 는 $O_d$ 둘레",
            ),
            ("b", "코드 기호: $O_s = O_{p,IN}$, $O_d = O_{p,OUT}$"),
        ],
        size=12,
    )
    mc = Machine(0.0)
    fa = Frame((8.45, 3.6), 0.034)
    mc.draw(s, fa, line_width=0.9)
    circle(s, fa, mc.pin, 0.9, fill=COL_OJ, line=None, name="점 Oj")
    _arrow_mm(s, fa, mc.pin, (mc.pin[0] + 13.0, mc.pin[1]), EOM)
    _arrow_mm(s, fa, mc.pin, (mc.pin[0], mc.pin[1] + 13.0), EOM)
    _label_mm(s, fa, (mc.pin[0] + 18.0, mc.pin[1] + 2.5), "$e_{jx}$", w=0.5, color=EOM)
    _label_mm(s, fa, (mc.pin[0] - 5.5, mc.pin[1] + 13.0), "$e_{jy}$", w=0.5, color=EOM)
    _label_mm(s, fa, (mc.pin[0] + 3.5, mc.pin[1] - 3.0), "$O_j$", w=0.4, size=11, color=COL_OJ)
    _turn_mm(s, fa, mc.pin, 24.0, 150.0, 112.0, EOM)
    _label_mm(s, fa, polar(29.0, 140.0, mc.pin), "$\\delta\\varphi_r$", w=0.55, color=EOM)
    text_box_in(
        s,
        7.05,
        5.3,
        2.85,
        0.6,
        [rich("로터 3: 보어 중심 편심 2 + 회전 1")],
        size=11,
        align=PP_ALIGN.CENTER,
        name="패널 설명 로터",
    )
    caricature_groove(s, mc, (10.25, 2.15, 2.75, 2.75), dof=True)
    text_box_in(
        s,
        10.1,
        5.3,
        3.05,
        0.6,
        [rich("피스 3 × 2: 중심 위치 2 + 중심 둘레 회전 1")],
        size=11,
        align=PP_ALIGN.CENTER,
        name="패널 설명 피스",
    )
    _summary(
        s,
        rich(
            "모든 자유도는 처방 운동에 대한 편차이고, 편차가 0이면 기준 위치의 간극이 그대로 나온다."
        ),
    )
    return s


def slide_chamber(prs, layout):
    s = new_slide(
        prs,
        layout,
        "3. 스윙 부시 거동 윤활 이론적 모델 - 챔버 압력",
        "유막 경계압과 가스 하중의 입력: 크랭크각별 챔버압 $p_s(\\theta)$, $p_c(\\theta)$",
        source="출처: PHYSICS.md §3.2, §3.4; chamber.py:543 port_timed_pressures; old_ppt p.51",
    )
    picture(s, FIGS / "chamber_pressure.png", 0.3, 1.35, w=6.6)
    rows = [
        [rich("재팽창"), rich("0 – 10.4°"), rich("잔류 가스 팽창 → $p_{suc}$")],
        [rich("흡입"), rich("10.4 – 27.7°"), rich("$p_s = p_{suc}$ = 0.82 MPa")],
        [
            rich("압축"),
            rich("27.7° – $\\theta_{vo}$"),
            rich("$p_c = p_{suc}(V_0/V_c)^n$, $n$ = 1.07"),
        ],
        [
            rich("토출"),
            rich("$\\theta_{vo}$ – 346.8°"),
            rich("$1.05\\,p_{dis}$ → $p_{dis}$ = 3.24 MPa"),
        ],
        [rich("재압축"), rich("346.8 – 360°"), rich("토출 포트 닫힌 뒤 갇힌 가스")],
    ]
    _table(
        s, 7.1, 1.45, [1.1, 1.6, 3.3], rows, header=["구간", "크랭크각", "압력"], size=11, row_h=0.4
    )
    prose(
        s,
        7.1,
        4.0,
        6.0,
        2.3,
        [
            ("b", "체적 $V_s$, $V_c$ 는 실제 윤곽(마우스·부시·단차 베인)의 면적 적분"),
            ("b", "누설·밸브 동역학은 넣지 않음 → 재압축 압력은 상한"),
            ("h", "유막 경계압으로 쓰는 법 (다음 장)"),
            ("b", "흡입측 피스 $B_S$: 리세스 4.0 MPa ↔ $p_s(\\theta)$"),
            ("b", "토출측 피스 $B_D$: 리세스 4.0 MPa ↔ $p_c(\\theta)$"),
        ],
        size=12,
    )
    _summary(
        s,
        rich(
            "챔버압은 크랭크각만의 함수라 회전수와 무관하고, 부시 거동이 압력에 되먹임하지 않는다."
        ),
    )
    return s


def slide_films(prs, layout):
    s = new_slide(
        prs,
        layout,
        "3. 스윙 부시 거동 윤활 이론적 모델 - 유막 식과 경계조건",
        "곡면막·평면막 유막 식 — 경계조건은 인접 챔버압 (풀이 영역 변화는 다음 장)",
        source="출처: old_ppt p.17, 18, 40; docs/discretization.md §2; dynamics.py:1339",
    )
    for k, (head, colour, eq, lines) in enumerate(
        (
            (
                "곡면막 ($B$ ↔ $C$ 홈), 좌표 $\\beta$ (홈 둘레각, $O_g$ 기준)",
                FILM,
                lambda: cat(
                    frac(u("1"), sup(v("R"), u("2"))),
                    d_dx(
                        cat(
                            sup(sub(v("h"), v("c")), u("3")),
                            frac(cat(u("d"), v("p")), cat(u("d"), v("β"))),
                        ),
                        "β",
                    ),
                    u(" = 6"),
                    v("μ"),
                    v("Ω"),
                    frac(cat(u("d"), sub(v("h"), v("c"))), cat(u("d"), v("β"))),
                    u(" + 12"),
                    v("μ"),
                    frac(cat(u("∂"), sub(v("h"), v("c"))), cat(u("∂"), v("t"))),
                ),
                [
                    "$h_c(\\beta) = c_c − (e_x\\cos\\beta + e_y\\sin\\beta)$, $(e_x, e_y) = O_s − O_g$ (또는 $O_d − O_g$)",
                    "속도: 동반 각속도 Ω = ($\\dot\\varphi$ + $\\dot\\varphi_k$)/2 (로터 스윙과 피스 회전의 평균)",
                    "영역: 실링 랜드 86.5° ∩ 피스 면, 닫힌 구간($h_c$ < 0.05 µm) 제외",
                    "경계: 리세스 채널 끝 4.0 MPa, 마우스 끝 = 자기 챔버압 ($p_s$ 또는 $p_c$)",
                ],
            ),
            (
                "평면막 ($B$ ↔ $F$ 베인), 좌표 $s$ (젖은 패드 중앙 0, 마우스 쪽 +)",
                EOM,
                lambda: cat(
                    d_dx(
                        cat(
                            sup(sub(v("h"), v("f")), u("3")),
                            frac(cat(u("d"), v("p")), cat(u("d"), v("s"))),
                        ),
                        "s",
                    ),
                    u(" = 6"),
                    v("μ"),
                    v("U"),
                    frac(cat(u("d"), sub(v("h"), v("f"))), cat(u("d"), v("s"))),
                    u(" + 12"),
                    v("μ"),
                    frac(cat(u("∂"), sub(v("h"), v("f"))), cat(u("∂"), v("t"))),
                ),
                [
                    "$h_f(s) = (c_f − \\delta_k) + s\\,\\varphi_k$ ($\\delta_k$ 베인 쪽 접근량, $\\varphi_k$ 자세각)",
                    "속도: 피스의 베인 방향 활주 속도 $U = \\dot y_k$",
                    "영역: 베인 직선 플랭크 위 젖은 길이 (11.47–11.94 mm)",
                    "경계: 안쪽 끝 리세스 4.0 MPa, 바깥 끝 = 자기 챔버압",
                ],
            ),
        )
    ):
        x = 0.4 + k * 6.35
        card(
            s,
            x,
            1.4,
            6.1,
            0.45,
            head,
            fill=FILM_TINT if k == 0 else EOM_TINT,
            edge=colour,
            size=13,
            head_size=13,
            head_color=colour,
            anchor=MSO_ANCHOR.MIDDLE,
        )
        panel(s, x, 1.95, 6.1, 1.05)
        equations(s, x + 0.15, 2.03, 5.8, 0.9, [[("m", eq)]], size=15)
        prose(s, x + 0.05, 3.15, 6.0, 2.4, [("b", t) for t in lines], size=12)
    note_line(
        s,
        "공통: 캐비테이션은 총압을 0 MPa abs 에서 자름 (Gümbel), 점도 $\\mu$ = 0.010 Pa·s. 챔버압 $p_s$, $p_c$ 는 앞 장.",
        y=5.75,
    )
    _summary(
        s,
        rich(
            "곡면막은 피스 편심이, 평면막은 접근량·자세각이 간극을 정하고, 둘 다 리세스–자기 챔버 사이에 있다."
        ),
    )
    return s


def slide_film_domain(prs, layout):
    """Film solution domains per crank angle, animated (DRAFT_REVIEW_v2 p.10)."""

    s = new_slide(
        prs,
        layout,
        "3. 스윙 부시 거동 윤활 이론적 모델 - 유막 풀이 영역",
        "크랭크각별 유막 풀이 영역 — 곡면 랜드 ∩ 피스 면, 평면 베인 겹침 길이 $L_f(\\theta)$",
        source="출처: figs/make_deck_gifs.py film_domain; dynamics.py rotor_land_interval; films.py flat_contact_length_m; results/data/stage5/film_domain.dat",
    )
    badge(s, "완료")
    picture(s, GIFS / "film_domain" / "film_domain.gif", 0.4, 1.3, h=4.95, name="풀이 영역 GIF")
    rows = [
        [
            rich("파랑 굵은 선·점"),
            rich(
                "곡면막 풀이 영역 = 실링 랜드 ∩ 피스 면. 랜드는 로터와 함께 ±10.37° 스윙 → 영역이 $\\beta$ 축을 따라 미끄러짐 (점: 121 절점 중 6개마다)"
            ),
        ],
        [
            rich("초록 굵은 선·점"),
            rich(
                "평면막 풀이 영역 = 베인 직선 플랭크와 겹치는 길이 $L_f(\\theta)$ (점: 81 절점 중 4개마다)"
            ),
        ],
        [
            rich("회색 파선"),
            rich(
                "가스에 노출된 면: 곡면은 홈 개구(리세스 채널 / 마우스), 평면은 베인 팁 R1.5 를 벗어난 건조부 → 경계압"
            ),
        ],
        [rich("보라 / 회색 면"), rich("베인 ($O_g$ 기준이라 위아래로 왕복) / 로터 (홈과 랜드)")],
        [
            rich("아래 띠"),
            rich(
                "$L_f(\\theta)$ (mm), 곡면 폭 $\\Delta\\beta_w(\\theta)$ (deg): 흡입측 실선, 토출측 파선; 점 = 현재 프레임"
            ),
        ],
    ]
    _table(s, 4.6, 1.35, [1.55, 6.95], rows, header=["표시", "의미"], size=11, row_h=0.5)
    prose(
        s,
        4.65,
        4.6,
        8.4,
        1.3,
        [
            ("b", "평면막: 하사점 ±25° (155–205°) 에서 짧아짐, 11.94 → 11.47 mm (θ = 180°)"),
            (
                "b",
                "곡면막: 86.50° → 84.18° — 흡입측은 θ = 270°, 토출측은 θ = 90° 에서 최소 (랜드가 피스 끝을 넘어 잘림)",
            ),
            (
                "b",
                "좌표·색은 공간 차분 장의 격자 견본과 같음. 72 프레임, 5°/프레임, 100 ms, 무한 반복",
            ),
        ],
        size=12,
    )
    _summary(
        s,
        rich(
            "풀이 영역은 고정이 아니다 — 평면은 하사점에서 짧아지고, 곡면은 로터 스윙을 따라 이동·축소된다."
        ),
    )
    return s


def slide_pred_clearance(prs, layout, sw):
    """The four bush clearances at 1800 rpm: GIF + static plot, read from the .dat (review v2 p.18)."""

    r = sw[1800]
    s = new_slide(
        prs,
        layout,
        "4. 수치해석 모델 구축 - 시험 전 예측 (기준 조건, 네 간극)",
        "1800 rpm 네 간극의 크랭크각 변화 — 토출·흡입측 × 곡면·평면",
        source=f"출처: results/data/speed_sweep/prediction_1800rpm.dat (physics {r['fingerprint']}); figs/make_deck_gifs.py clearance_1800 (position, h_theta)",
    )
    picture(
        s,
        GIFS / "clearance_1800" / "position" / "position.gif",
        0.3,
        1.3,
        h=4.4,
        name="부시 위치 GIF",
    )
    caption(s, 0.3, 5.72, 4.15, "$O_g$ 실제 축척, $O_g$ 기준 편차·간극 ×40", size=10)
    picture(
        s,
        GIFS / "clearance_1800" / "h_theta" / "h_theta.gif",
        4.75,
        1.3,
        w=8.35,
        name="네 간극 GIF",
    )
    text_box_in(
        s,
        4.75,
        5.15,
        8.35,
        1.0,
        [
            rich(
                "왼쪽: 금색 $O_g$ (베인 축 위 왕복), 파랑 $O_s$ = $B_S$ 흡입측, 주황 $O_d$ = $B_D$ 토출측 — 피스가 홈 안에서 함께 움직임"
            ),
            rich(
                "오른쪽: 주황 $B_D$ / 파랑 $B_S$, 실선 곡면 · 파선 평면 $h_{min}$; 회색 점선 $4\\sigma$ = 2.12 µm; $h$ < 0 은 침투; y축 symlog"
            ),
            rich(
                f"1800 rpm, 흡입 0.82 / 토출 3.24 / 리세스 4.0 MPa abs; physics {r['fingerprint']}, 2026-10-04; prediction_1800rpm.dat 에서 읽음; 72 프레임, 5°/프레임"
            ),
        ],
        size=10,
        color=GREY,
        name="범례·실행 조건",
    )
    _summary(
        s,
        rich(
            "토출측 곡면은 $\\theta$ ≈ 24–178° 에서 침투($h$ < 0); 흡입측 곡면 0.5–3.7 µm, 평면 둘은 0.9–1.2 µm 로 거의 일정."
        ),
    )
    return s


BENCH = ROOT / "results" / "bench"


def _bench(name):
    import json

    p = BENCH / "cache" / f"{name}.json"
    return json.loads(p.read_text(encoding="utf-8")) if p.exists() else None


def _pct(r):
    return 100.0 * r["c_err"] / r["c_true"]


def slide_s5_bench_setup(prs, layout):
    """Synthetic bench (1): the chain and the baseline case (SYNTHETIC_BENCH_SPEC.md, R8)."""

    base = _bench("baseline")
    s = new_slide(
        prs,
        layout,
        "5. 가시화 시험 방법론 - 합성 벤치 (1)",
        "합성 영상 오차 벤치 구성과 기준 케이스 — 참값 → 렌더 → 센서 → 후처리 → 오차",
        source="출처: bench/ (truth, render, sensor, pipeline, evaluate), results/bench/report.md, results/data/bench/*.dat; docs/SYNTHETIC_BENCH_SPEC.md",
    )
    badge(s, "완료")
    picture(s, BENCH / "expected_view_090.png", 0.3, 1.35, h=3.75, name="합성 영상")
    caption(
        s,
        0.3,
        5.12,
        3.75,
        "합성 영상 $\\theta$ = 90°: 21.6 µm/px, PSF σ 1 px, 노이즈, 8-bit",
        size=10,
    )
    stages = [
        ("[A] 참값", "1800 rpm 생산 궤도 9자유도 / 규정 운동 (병진·회전·접촉 왕복)"),
        ("[B] 렌더", "몸체 고정 텍스처, 픽셀 개구 적분 정확(sinc), 서브픽셀 간극 = 어두운 유막선"),
        ("[C] 센서", "PSF, 샷·리드 노이즈 (가정값), 8-bit; 셰이딩·글레어·유막 무늬·블러"),
        ("[D] 후처리", "부시 폭·궤도 반경 스케일 → 패치 추적 → 강체 피팅 → 9자유도 → 간극"),
        ("[E] 오차", "복원 − 참값: 9자유도, 간극, $C_{meas}$, 접촉 위상, 분할 IoU"),
    ]
    for k, (head, body) in enumerate(stages):
        y = 1.35 + k * 0.76
        card(
            s,
            4.25,
            y,
            3.35,
            0.66,
            head,
            [body],
            fill=NUMERIC_TINT if k != 3 else FILM_TINT,
            edge=NUMERIC if k != 3 else FILM,
            size=9,
            head_size=11,
            head_color=NUMERIC if k != 3 else FILM,
            anchor=MSO_ANCHOR.MIDDLE,
            name=f"벤치 단계 {k}",
        )
        if k:
            arrow(s, (5.9, y - 0.1 + 0.01), (5.9, y - 0.01), color=NUMERIC, width=1.25)
    if base:
        rms = base["dof_rms"]
        g = base["gap_rms_um"]
        sw = np.array(base["scale_width"], float)
        rows = [
            [rich("로터 $e_{jx}$, $e_{jy}$"), rich(f"{rms[0] * 1e3:.2f}, {rms[1] * 1e3:.2f} µm")],
            [rich("로터 $\\delta\\varphi_r$"), rich(f"{rms[2] * 1e6:.0f} µrad")],
            [
                rich("$B_S$ $x_s$, $y_s$ / $\\varphi_s$"),
                rich(f"{rms[3] * 1e3:.2f}, {rms[4] * 1e3:.2f} µm / {rms[5] * 1e6:.0f} µrad"),
            ],
            [
                rich("$B_D$ $x_d$, $y_d$ / $\\varphi_d$"),
                rich(f"{rms[6] * 1e3:.2f}, {rms[7] * 1e3:.2f} µm / {rms[8] * 1e6:.0f} µrad"),
            ],
            [
                rich("곡면 간극 흡입 / 토출"),
                rich(f"{g['in_curved_um']:.2f} / {g['out_curved_um']:.2f} µm"),
            ],
            [
                rich("평면 간극 흡입 / 토출"),
                rich(f"{g['in_flat_um']:.2f} / {g['out_flat_um']:.2f} µm"),
            ],
            [
                rich("스케일 부시 폭 / 궤도"),
                rich(
                    f"{100 * (np.nanmedian(sw) / base['scale_true'] - 1):+.3f} % / {100 * (base['scale_orbit'] / base['scale_true'] - 1):+.4f} %"
                ),
            ],
            [
                rich("$B_D$ 곡면 접촉 구간"),
                rich(
                    f"참 {base['contact_true'][0]:.0f}–{base['contact_true'][1]:.0f}°, 복원 {base['contact_est'][0]:.0f}–{base['contact_est'][1]:.0f}°"
                ),
            ],
            [
                rich("분할 IoU (최소)"),
                rich(f"{min(v for d in base['iou'].values() for v in d.values() if v == v):.3f}"),
            ],
        ]
        _table(
            s,
            7.8,
            1.35,
            [2.35, 2.95],
            rows,
            header=["기준 케이스 (72장, 5°)", "RMS 오차"],
            size=10,
            row_h=0.36,
        )
    note_line(
        s,
        "가정: 노이즈 풀웰 16 000 e⁻·리드 20 e⁻ (실측 전), 합성 텍스처 (실물 타일 없음), 프레임 0 포즈는 픽셀로 주어짐 → 운동의 오차를 잰다.",
        y=5.6,
    )
    if base:
        rms = base["dof_rms"]
        g = base["gap_rms_um"]
        _summary(
            s,
            rich(
                f"피스 면내 변위 RMS {max(rms[3], rms[6]) * 1e3:.1f} µm, 간극 RMS {min(g.values()):.1f}–{max(g.values()):.1f} µm — 스케일·로터 자세 오차가 지배."
            ),
        )
    return s


def slide_s5_bench_sweeps(prs, layout):
    """Synthetic bench (2): bias curve, measurable floor, phase averaging."""

    s = new_slide(
        prs,
        layout,
        "5. 가시화 시험 방법론 - 합성 벤치 (2)",
        "서브픽셀 바이어스·작은 간극 측정 하한·위상평균 수렴 — 접촉–접촉 왕복 규정 운동",
        source="출처: results/bench/figs/bias_curve.png, sweep_clearance.png, k_cycles.png; results/data/bench/*.dat",
    )
    badge(s, "완료")
    for k, (fig, cap) in enumerate(
        (
            ("bias_curve.png", "패치 추적 바이어스 vs 서브픽셀 위상 (노이즈 없음)"),
            ("sweep_clearance.png", "$C_{meas}$ 오차 vs $C_{true}$ ($K$ = 1), 점선 ±10 %"),
            ("k_cycles.png", "$C_{true}$ = 10 µm, 위상평균 사이클 수 $K$"),
        )
    ):
        picture(s, BENCH / "figs" / fig, 0.3 + k * 4.3, 1.35, w=4.15, name=f"벤치 그림 {k}")
        caption(s, 0.3 + k * 4.3, 4.25, 4.15, cap, size=10)
    lines = []
    if (c := _bench("sweep_clearance")) is not None:
        vals = [v for v in c if not v.startswith("_")]
        lines.append(
            (
                "b",
                "측정 하한 ($K$ = 1): "
                + ", ".join(f"$C_{{true}}$ {v} µm → {_pct(c[v]):+.1f} %" for v in vals),
            )
        )
    if (b := _bench("bias_curves")) is not None:
        amp = {p: max(abs(x) for x in r["err_px"]) for p, r in b.items() if not p.startswith("_")}
        lines.append(
            (
                "b",
                "바이어스 최대값: "
                + ", ".join(f"PSF σ {p} px → {a:.3f} px" for p, a in amp.items()),
            )
        )
    if (kc := _bench("k_cycles")) is not None:
        lines.append(
            (
                "b",
                "위상평균: "
                + ", ".join(
                    f"$K$ = {k} → 산포 {v['c_err_sd']:.2f} µm"
                    for k, v in kc.items()
                    if not k.startswith("_") and v["c_err_sd"] > 0
                ),
            )
        )
    if (n := _bench("noise_sigma")) is not None:
        lines.append(
            (
                "b",
                "정지 노이즈 바닥 (조명 3단계): "
                + ", ".join(
                    f"{v['fill']:.0%} 노출 σ {v['sigma_um'][0]:.2f} µm"
                    for k, v in n.items()
                    if not k.startswith("_")
                ),
            )
        )
    prose(s, 0.4, 4.6, 12.6, 1.7, lines, size=12)
    _summary(
        s,
        rich(
            "요구사양 (10–28 µm 에서 ≤ 10 %) 대비 여유와 측정 하한은 위 수치로 판단한다 — 판정은 사용자가 한다."
        ),
    )
    return s


def slide_s5_bench_table(prs, layout):
    """Synthetic bench (3): one-variable sweeps, and the settings they recommend."""

    s = new_slide(
        prs,
        layout,
        "5. 가시화 시험 방법론 - 합성 벤치 (3)",
        "한 번에 한 변수 — $C_{true}$ = 20 µm 접촉 왕복의 $C_{meas}$ 오차 (요구 ≤ 10 %)",
        source="출처: results/bench/summary.csv, report.md; bench/evaluate.py",
    )
    badge(s, "완료")
    spec = (
        ("sweep_scale", "스케일 (µm/px)"),
        ("sweep_psf", "PSF σ (px)"),
        ("sweep_patch_size", "패치 크기 (px)"),
        ("sweep_patch_count", "몸체당 패치 수"),
        ("sweep_contrast", "텍스처 대비"),
        ("sweep_lay", "피스 결 방향 분산 (°)"),
        ("sweep_shading", "셰이딩 세기"),
        ("sweep_glare", "글레어 면적 비율"),
    )
    rows = []
    for name, label in spec:
        r = _bench(name)
        if r is None:
            continue
        vals = [v for v in r if not v.startswith("_")]
        rows.append([rich(label), rich(", ".join(f"{v}: {_pct(r[v]):+.1f} %" for v in vals))])
    if (o := _bench("oil_detection")) is not None:
        rows.append(
            [
                rich("유막 무늬 오염 패치"),
                rich(
                    ", ".join(
                        f"{k}개: 검출 {v['detected']:.0%}"
                        if v["detected"] == v["detected"]
                        else f"{k}개: —"
                        for k, v in o.items()
                        if not k.startswith("_")
                    )
                ),
            ]
        )
    if (m := _bench("motion_blur")) is not None:
        rows.append(
            [
                rich("모션 블러 (노출 µs)"),
                rich(
                    ", ".join(
                        f"{k}: $x_s$ {v['rms_um'][2]:.2f} µm"
                        for k, v in m.items()
                        if not k.startswith("_")
                    )
                ),
            ]
        )
    if (rt := _bench("rotation")) is not None:
        rows.append(
            [
                rich("회전량 (°)"),
                rich(
                    ", ".join(
                        f"{k}: {v['xy_rms_um']:.2f} µm"
                        for k, v in rt.items()
                        if not k.startswith("_")
                    )
                ),
            ]
        )
    if (ro := _bench("roi_height")) is not None:
        rows.append(
            [
                rich("ROI 높이 (행): 최소 패치 $B_S$/$B_D$/$C$"),
                rich(
                    ", ".join(
                        f"{k}: {v['min_patches']['BS']}/{v['min_patches']['BD']}/{v['min_patches']['C']}"
                        for k, v in ro.items()
                        if not k.startswith("_")
                    )
                ),
            ]
        )
    _table(
        s,
        0.3,
        1.35,
        [3.1, 9.65],
        rows,
        header=["변수", "값: 측정 클리어런스 오차 (또는 지표)"],
        size=10,
        row_h=0.32,
    )
    note_line(
        s,
        "권고 (report.md): PSF σ ≤ 2 px, 글레어 ≤ 창 면적 30 %, 패치 64 px × 몸체당 ≥ 3, ROI ≥ 820 행; 측정 하한 $C_{true}$ ≥ 10 µm ($K$ = 1). 노이즈는 가정값.",
        y=6.0,
    )
    _summary(
        s,
        rich(
            "스윕 결과로 패치 크기·개수, 노출 상한, 조명 조건의 실측 전 권고값을 정한다 (report.md)."
        ),
    )
    return s


def slide_contact(prs, layout):
    s = new_slide(
        prs,
        layout,
        "3. 스윙 부시 거동 윤활 이론적 모델 - 접촉 모델",
        "유막 외 하중 분담 — 돌기 접촉(Greenwood–Tripp)과 로터–실린더 Hertz 선접촉",
        source="출처: old_ppt p.19–21, 28; contact.py:72, 108, 418; docs/contact_models.md",
    )
    card(
        s,
        0.4,
        1.4,
        7.6,
        0.45,
        "부시 곡면·평면: Greenwood–Tripp 돌기 접촉",
        fill=CONTACT_TINT,
        edge=CONTACT,
        size=14,
        head_color=CONTACT,
        anchor=MSO_ANCHOR.MIDDLE,
    )
    panel(s, 0.4, 1.95, 7.6, 2.05)
    equations(
        s,
        0.55,
        2.02,
        7.3,
        1.95,
        [
            [
                (
                    "m",
                    lambda: cat(
                        sub(v("p"), u("asp")),
                        u(" = "),
                        v("K"),
                        v("E"),
                        u("′"),
                        sqrt(frac(v("σ"), sub(v("β"), v("a")))),
                        sub(v("F"), u("5/2")),
                        paren(v("Λ")),
                        u(",   "),
                        v("Λ"),
                        u(" = "),
                        frac(v("h"), v("σ")),
                    ),
                )
            ],
            [
                (
                    "m",
                    lambda: cat(
                        v("K"),
                        u(" = "),
                        frac(cat(u("16"), sqrt(u("2"))), u("15")),
                        v("π"),
                        sup(paren(cat(v("η"), sub(v("β"), v("a")), v("σ"))), u("2")),
                        u(" ≈ 1.33×"),
                        sup(u("10"), u("−2")),
                    ),
                )
            ],
            [
                (
                    "m",
                    lambda: cat(
                        sub(v("F"), u("5/2")),
                        paren(v("Λ")),
                        u(" ≈ 4.4086×"),
                        sup(u("10"), u("−5")),
                        sup(paren(cat(u("4 − "), v("Λ"))), u("6.804")),
                        u("  ("),
                        v("Λ"),
                        u(" < 4),   0  ("),
                        v("Λ"),
                        u(" ≥ 4)"),
                    ),
                )
            ],
            [
                (
                    "m",
                    lambda: cat(
                        v("τ"),
                        u(" = "),
                        sub(v("μ"), v("b")),
                        sub(v("p"), u("asp")),
                        u(",   "),
                        sub(v("μ"), v("b")),
                        u(" = 0.10"),
                    ),
                )
            ],
        ],
        size=14,
    )
    rows = [
        [rich("$\\sigma$"), rich("합성 조도 (RMS)"), rich("0.53 µm"), rich("연마 가정")],
        [rich("$\\beta_a$"), rich("돌기 정점 반지름"), rich("10 µm"), rich("가정")],
        [rich("$\\eta$"), rich("돌기 면밀도"), rich("$10^{10}$ m$^{−2}$"), rich("가정")],
        [rich("$E′$"), rich("환산 탄성계수 (강–강)"), rich("115 GPa"), rich("contact.py:72")],
        [rich("$\\mu_b$"), rich("경계마찰 계수"), rich("0.10"), rich("가정")],
    ]
    _table(
        s,
        0.4,
        4.15,
        [0.6, 2.6, 1.6, 2.8],
        rows,
        header=["기호", "의미", "값", "출처"],
        size=11,
        row_h=0.32,
    )
    card(
        s,
        8.3,
        1.4,
        4.8,
        0.45,
        "로터–실린더: Hertz 선접촉 + Coulomb",
        fill=CONTACT_TINT,
        edge=CONTACT,
        size=14,
        head_color=CONTACT,
        anchor=MSO_ANCHOR.MIDDLE,
    )
    panel(s, 8.3, 1.95, 4.8, 1.0)
    equations(
        s,
        8.45,
        2.03,
        4.5,
        0.85,
        [
            [
                (
                    "m",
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
                )
            ]
        ],
        size=15,
    )
    prose(
        s,
        8.35,
        3.05,
        4.75,
        2.6,
        [
            ("b", "침투 $\\delta_s = |O_b| − e$ (접선 가정), $L$ = 21 mm"),
            ("b", "마찰 $\\mu$ = 0.10, 모멘트 $M_{seal} = −R_r\\mu N_c$"),
            ("b", "원심력 $m_r\\omega^2 e$ 가 로터를 보어로 민다"),
            ("b", "크랭크핀 저널에는 접촉 모델 없음 (유막만)"),
        ],
        size=12,
    )
    _summary(
        s,
        rich(
            "$\\Lambda$ = 4 (분리 2.12 µm) 아래에서 돌기 하중이 생기고, 경계마찰은 그 하중에 $\\mu_b$ 를 곱한다."
        ),
    )
    return s


def _fbd_arrow(slide, fr, p0, p1, colour, text, label_at, *, w=1.2, size=11):
    seg(slide, fr, p0, p1, line=colour, width=2.25, tail=True, arrow="med", name=f"힘 {text[:8]}")
    _label_mm(slide, fr, label_at, text, w=w, size=size, color=colour)


def slide_fbd_rotor(prs, layout):
    s = new_slide(
        prs,
        layout,
        "3. 스윙 부시 거동 윤활 이론적 모델 - 운동방정식 (로터)",
        "로터 $C$ 자유물체도 — $O_b$ 기준 병진, $O_b$ 둘레 회전",
        source="출처: old_ppt p.39–40, 43; dynamics.py:1067 rigid_body_accelerations, evaluate",
    )
    mc = Machine(90.0)
    fr = Frame((3.0, 3.85), 0.05)
    freeform(s, fr, mc.material, closed=True, fill=ROTOR_FILL, line=BLACK, width=1.0, name="로터")
    circle(s, fr, mc.pin, mc.r_pin + mc.c_j, fill=WHITE, line=BLACK, width=1.0, name="로터 보어")
    ob = mc.pin
    circle(s, fr, ob, 0.9, fill=COL_OJ, line=None, name="점 Ob")
    circle(s, fr, mc.groove, 0.9, fill=COL_OG, line=None, name="점 Og")
    _label_mm(s, fr, (ob[0] - 4.0, ob[1] - 4.0), "$O_b$", w=0.4, color=COL_OJ)
    _label_mm(s, fr, (mc.groove[0] - 5.0, mc.groove[1] + 3.0), "$O_g$", w=0.4, color=COL_OG)
    _fbd_arrow(
        s,
        fr,
        ob,
        (ob[0] - 16.0, ob[1] - 6.0),
        GAS,
        "$\\b{F}_{gas}$",
        (ob[0] - 21.0, ob[1] - 8.0),
        w=0.6,
    )
    _fbd_arrow(
        s,
        fr,
        ob,
        (ob[0] + 4.0, ob[1] - 15.0),
        FILM,
        "$\\b{F}_j$",
        (ob[0] + 6.5, ob[1] - 17.0),
        w=0.5,
    )
    _fbd_arrow(
        s,
        fr,
        mc.groove,
        (mc.groove[0] - 14.0, mc.groove[1] + 6.0),
        CONTACT,
        "$−\\b{F}^{tot}_{c,s}$, $−\\b{F}^{tot}_{c,d}$",
        (mc.groove[0] - 14.0, mc.groove[1] + 10.0),
        w=1.6,
    )
    contact_pt = polar(mc.roller, 90.0, ob)
    _fbd_arrow(
        s,
        fr,
        contact_pt,
        (contact_pt[0] - 12.0, contact_pt[1]),
        CONTACT,
        "$\\b{F}_{seal}$",
        (contact_pt[0] - 8.0, contact_pt[1] + 3.0),
        w=0.7,
    )
    _fbd_arrow(
        s,
        fr,
        ob,
        (ob[0] + 13.0, ob[1] + 3.0),
        GREY,
        "$m_r\\omega^2 O_j$",
        (ob[0] + 14.0, ob[1] + 6.0),
        w=1.0,
    )
    _turn_mm(s, fr, ob, 9.0, 220.0, 150.0, EOM)
    _label_mm(s, fr, polar(13.0, 200.0, ob), "모멘트", w=0.7, color=EOM)
    caption(s, 0.4, 6.15, 5.2, "$\\theta$ = 90°, 화살표 방향·길이는 개념도", size=11)
    panel(s, 5.9, 1.4, 7.2, 1.35)
    equations(
        s,
        6.05,
        1.48,
        6.9,
        1.2,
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
                        u(" − "),
                        subsup(bv("F"), _osub("c", "s"), u("tot")),
                        u(" − "),
                        subsup(bv("F"), _osub("c", "d"), u("tot")),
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
                        cat(u("δ"), sub(ddot(v("φ")), v("r"))),
                        u(" = "),
                        M("gas"),
                        u(" + "),
                        M("fric", "j"),
                        u(" + "),
                        sub(v("M"), u("bush")),
                        u(" + "),
                        M("seal"),
                        u(" − "),
                        sub(v("I"), v("r")),
                        sub(ddot(v("φ")), u("ref")),
                    ),
                )
            ],
        ],
        size=14,
    )
    rows = [
        [
            rich("$\\b{F}_{gas}$, $M_{gas}$"),
            rich("챔버 가스압을 실제 윤곽 위에서 적분한 합력·모멘트"),
            rich("앞 장 챔버압"),
        ],
        [
            rich("$\\b{F}_j$, $M_{fric,j}$"),
            rich("크랭크핀 저널 유막 반력과 마찰 토크 ($O_b$)"),
            rich("Ocvirk 단축"),
        ],
        [
            rich("$−\\b{F}^{tot}_{c,s}$, $−\\b{F}^{tot}_{c,d}$"),
            rich("두 피스가 홈에 되돌려 주는 힘 ($O_g$ 에 작용)"),
            rich("곡면막+접촉+전단"),
        ],
        [
            rich("$M_{bush}$"),
            rich("그 반작용의 모멘트 $(O_g − O_b) × (−\\b{F})$ 와 전단 모멘트"),
            rich("—"),
        ],
        [
            rich("$\\b{F}_{seal}$, $M_{seal}$"),
            rich("실린더 접촉점의 법선력과 Coulomb 마찰"),
            rich("Hertz"),
        ],
        [
            rich("$m_r\\omega^2 O_j$, $−I_r\\ddot\\varphi_{ref}$"),
            rich("처방 운동 대비 편차로 쓴 데서 오는 관성 보정"),
            rich("—"),
        ],
    ]
    _table(
        s,
        5.9,
        2.9,
        [2.3, 3.6, 1.3],
        rows,
        header=["항", "그림의 힘·모멘트", "모델"],
        size=10,
        row_h=0.47,
    )
    _summary(s, rich("로터는 가스·저널·시일 외에 두 피스의 반작용을 홈 중심 $O_g$ 에서 받는다."))
    return s


def _slide_fbd_piece(prs, layout, tag):
    side = 1.0 if tag == "s" else -1.0
    name = "흡입측 피스 $B_S$" if tag == "s" else "토출측 피스 $B_D$"
    chamber = "$p_s(\\theta)$" if tag == "s" else "$p_c(\\theta)$"
    colour = COL_OS if tag == "s" else COL_OD
    s = new_slide(
        prs,
        layout,
        f"3. 스윙 부시 거동 윤활 이론적 모델 - 운동방정식 ({'흡입측' if tag == 's' else '토출측'} 피스)",
        f"{name} 자유물체도 — $O_{tag}$ 둘레 모멘트",
        source="출처: old_ppt p.39–40; dynamics.py evaluate (4a–4f), docs/workflow.md §2",
    )
    sc = 0.235
    fr = Frame((2.9, 3.7), sc)
    o = (0.0, 0.0)
    xs, ys = bush_piece_outline_mm(0.0, 0.0, side)
    freeform(
        s,
        fr,
        list(zip(xs, ys, strict=True)),
        closed=True,
        fill=BUSH_FILL,
        line=BUSH_LINE,
        width=1.25,
        name="피스",
    )
    # vane strip on the flat side, groove arc on the curved side (context, dashed)
    vx = side * 3.99
    vane_left = min(vx, vx - side * 1.6)
    x0, y0 = fr.inches(vane_left, 8.0)
    box_in(s, x0, y0, 1.6 * sc, 16.0 * sc, fill=VANE, line=None, name="베인 (상대면)")
    freeform(
        s,
        fr,
        arc_mm(8.0005, side * 30.0, side * 150.0, 40, o),
        closed=False,
        line=GREY,
        width=1.0,
        dash=MSO_LINE_DASH_STYLE.DASH,
        name="홈 (상대면)",
    )
    circle(s, fr, o, 0.25, fill=colour, line=None, name="점 O")
    _label_mm(s, fr, (side * 0.9, -0.9), f"$O_{tag}$", w=0.4, color=colour)
    _fbd_arrow(
        s,
        fr,
        (side * 1.2, 1.0),
        (side * 3.8, 1.0),
        FILM,
        "$N_f\\hat u$ + $F_{asp,f}\\hat u$",
        (side * 2.0, 2.3),
        w=1.4,
        size=10,
    )
    _fbd_arrow(
        s,
        fr,
        (side * 4.4, -3.0),
        (side * 4.4, -5.4),
        EOM,
        "$\\b{F}_{fric}$",
        (side * 5.6, -5.0),
        w=0.6,
    )
    tip = polar(7.97, side * 90.0, o)
    _fbd_arrow(
        s,
        fr,
        (tip[0] + side * 2.2, 0.0),
        tip,
        CONTACT,
        "$\\b{F}_c$ + $\\b{F}_{asp,c}$",
        (tip[0] + side * 1.0, 1.4),
        w=1.3,
        size=10,
    )
    p30 = polar(7.97, side * 125.0, o)
    _fbd_arrow(
        s,
        fr,
        p30,
        polar(7.97, side * 145.0, o),
        CONTACT,
        "전단",
        (p30[0] + side * 1.9, p30[1] - 0.4),
        w=0.5,
        size=10,
    )
    pt = polar(7.6, side * 33.0, o)  # top fillet of the piece
    _fbd_arrow(
        s,
        fr,
        (pt[0], pt[1] + 2.0),
        pt,
        GAS,
        "$\\b{F}_{gas,p}$",
        (pt[0] + side * 1.4, pt[1] + 2.6),
        w=0.7,
        size=10,
    )
    turn = (150.0, 60.0) if side > 0 else (-60.0, -150.0)  # counter-clockwise (+) for both
    _turn_mm(s, fr, o, 2.2, *turn, colour)
    _label_mm(s, fr, (side * -2.2, 2.4), f"$\\varphi_{tag}$", w=0.4, color=colour)
    caption(s, 0.3, 5.8, 5.3, "화살표 방향은 개념도 (실제 부호는 크랭크각에 따라 바뀜)", size=11)
    panel(s, 5.9, 1.4, 7.2, 1.25)
    equations(
        s,
        6.05,
        1.48,
        6.9,
        1.1,
        [
            [
                (
                    "m",
                    lambda: cat(
                        sub(v("m"), v("p")),
                        sub(ddot(v("O")), v(tag)),
                        u(" = "),
                        F("c", tag),
                        u(" + "),
                        F("asp", "c", tag),
                        u(" + "),
                        paren(
                            cat(
                                sub(v("N"), _osub("f", tag)),
                                u(" + "),
                                sub(v("F"), _osub("asp", "f", tag)),
                            )
                        ),
                        v("û"),
                        u(" + "),
                        F("gas", "p", tag),
                        u(" + "),
                        F("fric", tag),
                    ),
                )
            ],
            [
                (
                    "m",
                    lambda: cat(
                        sub(v("I"), v("p")),
                        sub(ddot(v("φ")), v(tag)),
                        u(" = "),
                        M("f", tag),
                        u(" + "),
                        M("asp", tag),
                        u(" + "),
                        M("gas", "p", tag),
                        u(" + "),
                        M("fric", tag),
                    ),
                )
            ],
        ],
        size=14,
    )
    rows = [
        [
            rich(f"$\\b{{F}}_{{c,{tag}}}$"),
            rich("곡면막 압력 합력, 반경 방향 → $O_" + tag + "$ 를 지나 모멘트 0"),
            rich("Reynolds (곡면)"),
        ],
        [
            rich(f"$\\b{{F}}_{{asp,c,{tag}}}$"),
            rich("곡면 돌기 접촉 (랜드 전체, 반경 방향)"),
            rich("G–T"),
        ],
        [
            rich("$N_f$, $M_f$"),
            rich("평면막 법선력 (베인에서 밀어냄)과 $O_" + tag + "$ 둘레 모멘트"),
            rich("Reynolds (평면)"),
        ],
        [rich("$F_{asp,f}$, $M_{asp}$"), rich("평면 돌기 접촉과 자세 복원 모멘트"), rich("G–T")],
        [
            rich("$\\b{F}_{gas,p}$, $M_{gas,p}$"),
            rich(f"유막 없는 표면 5곳의 가스압 (리세스 4.0 MPa, {chamber})"),
            rich("균일압 적분"),
        ],
        [
            rich("$\\b{F}_{fric}$, $M_{fric}$"),
            rich("평면·곡면 전단 + $\\mu_b$ × 돌기 하중 (레버 $d_f$, $R_p$)"),
            rich("Couette+경계"),
        ],
    ]
    _table(
        s,
        5.9,
        2.8,
        [1.8, 4.1, 1.3],
        rows,
        header=["항", "그림의 힘·모멘트", "모델"],
        size=10,
        row_h=0.47,
    )
    extra = (
        "흡입측: 바깥 끝 경계압 = $p_s(\\theta)$ (낮음)"
        if tag == "s"
        else "토출측: 바깥 끝 경계압 = $p_c(\\theta)$ (최대 약 3.4 MPa, 재압축 상한)"
    )
    note_line(s, extra + "; 피스 형상은 흡입측의 $x$ 거울 대칭.", y=6.22)
    _summary(
        s,
        rich(
            f"곡면 힘은 $O_{tag}$ 를 지나 모멘트를 만들지 않고, 자세는 평면막·접촉·가스·마찰 모멘트가 정한다."
        ),
    )
    return s


def slide_fbd_s(prs, layout):
    return _slide_fbd_piece(prs, layout, "s")


def slide_fbd_d(prs, layout):
    return _slide_fbd_piece(prs, layout, "d")


def slide_time(prs, layout):
    """BDF flowchart (DRAFT_REVIEW_v2 p.15): every box names its symbols, defined on the next slide."""

    s = new_slide(
        prs,
        layout,
        "4. 수치해석 모델 구축 - 시간 차분 (1) 계산 순서",
        "BDF 한 스텝의 계산 순서 — SciPy solve_ivp (method = 'BDF')",
        source="출처: old_ppt p.3, 7; dynamics.py:1893; scipy 1.18 integrate/_ivp/bdf.py (_step_impl, solve_bdf_system)",
    )
    badge(s, "완료")
    steps = [
        (
            "1. 스텝 시작",
            "$\\b{s}_n$, 차분 이력 $\\nabla^j\\b{s}_n$ ($j$ = 0…$k$), 스텝 $\\Delta t$, 차수 $k$",
        ),
        (
            "2. 예측 ($\\b{f}$ 평가 없음)",
            "$\\b{s}^*_{n+1} = \\sum_{j=0}^{k}\\nabla^j\\b{s}_n$ — 과거 해 다항식을 $t_{n+1}$ 로 외삽",
        ),
        (
            "3. 스텝 상수",
            "$c = \\Delta t/\\alpha_k$,  $\\b{ψ} = \\sum_{j=1}^{k}\\gamma_j\\nabla^j\\b{s}_n/\\alpha_k$,  $\\b{w}$ = atol + rtol·|$\\b{s}^*$|",
        ),
        (
            "4. 뉴턴 반복 $q$ = 0, 1, 2, 3 ($\\b{f}$ 평가 포함)",
            "$\\b{f}^{(q)} = \\b{f}(t_{n+1}, \\b{s}^{(q)})$ → $(I − cJ)\\Delta\\b{s} = c\\b{f}^{(q)} − \\b{ψ} − \\b{d}^{(q)}$ → $\\b{s}^{(q+1)} = \\b{s}^{(q)} + \\Delta\\b{s}$",
        ),
        (
            "5. 수렴 판정",
            "$\\rho_N = ‖\\Delta\\b{s}^{(q)}‖/‖\\Delta\\b{s}^{(q−1)}‖$,  $\\rho_N/(1 − \\rho_N)·‖\\Delta\\b{s}‖ < \\tau_N$ 이면 수렴",
        ),
        (
            "6. 오차 추정",
            "$\\b{d} = \\b{s}_{n+1} − \\b{s}^*_{n+1}$,  $E = ‖C_k\\b{d}/\\b{w}‖_{RMS} \\le 1$ ?",
        ),
        (
            "7. 채택",
            "$\\b{s}_{n+1}$, 차분 이력 갱신; $k$ + 1 스텝마다 $k$ − 1, $k$, $k$ + 1 비교해 차수·$\\Delta t$ 변경",
        ),
    ]
    x0, w, h, gap = 0.4, 7.0, 0.56, 0.13
    ys = [1.4 + k * (h + gap) for k in range(len(steps))]
    for k, (head, body) in enumerate(steps):
        card(
            s,
            x0,
            ys[k],
            w,
            h,
            head,
            [body],
            fill=FILM_TINT if k == 3 else NUMERIC_TINT,
            edge=FILM if k == 3 else NUMERIC,
            size=10,
            head_size=11,
            head_color=FILM if k == 3 else NUMERIC,
            anchor=MSO_ANCHOR.MIDDLE,
            name=f"BDF 단계 {k + 1}",
        )
        if k:
            arrow(
                s,
                (x0 + 0.6, ys[k] - gap + 0.01),
                (x0 + 0.6, ys[k] - 0.01),
                color=NUMERIC,
                width=1.5,
            )
    # q loop: from the convergence test back to the Newton box (not yet converged, q < 4)
    loop_x = x0 + w + 0.25
    seg_in(s, (x0 + w, ys[4] + h / 2), (loop_x, ys[4] + h / 2), line=FILM, width=1.5, name="q 루프")
    seg_in(s, (loop_x, ys[4] + h / 2), (loop_x, ys[3] + h / 2), line=FILM, width=1.5, name="q 루프")
    arrow(s, (loop_x, ys[3] + h / 2), (x0 + w + 0.02, ys[3] + h / 2), color=FILM, width=1.5)
    text_box_in(
        s,
        loop_x + 0.05,
        ys[3] + h / 2 + 0.05,
        1.6,
        0.4,
        [rich("미수렴, $q$ < 4")],
        size=10,
        color=FILM,
        name="q 루프 설명",
    )
    fails = [
        (
            4,
            "5 실패 ($q$ = 4 또는 $\\rho_N \\ge 1$)",
            "$J$ 가 옛것이면 $J(t_{n+1}, \\b{s}^*)$ 재계산 → 4; 최신이면 $\\Delta t$ ← $\\Delta t$/2 → 2",
        ),
        (
            5,
            "6 실패 ($E$ > 1)",
            "스텝 버림, $\\Delta t$ ← $\\Delta t$·max(0.2, $\\sigma_s E^{−1/(k+1)}$) → 2 ($J$ 유지)",
        ),
    ]
    fx, fw = 8.55, 4.55
    for row, head, body in fails:
        card(
            s,
            fx,
            ys[row],
            fw,
            h + 0.06,
            head,
            [body],
            fill=CONTACT_TINT,
            edge=CONTACT,
            size=10,
            head_size=11,
            head_color=CONTACT,
            anchor=MSO_ANCHOR.MIDDLE,
            name=f"실패 분기 {row}",
        )
        arrow(
            s,
            (loop_x + 0.02, ys[row] + h / 2 + 0.05),
            (fx - 0.02, ys[row] + h / 2 + 0.05),
            color=CONTACT,
            width=1.5,
        )
    card(
        s,
        fx,
        1.4,
        fw,
        1.3,
        "$\\b{f}$ 1회 평가 = 운동방정식 1회",
        [
            "크랭크각 $\\theta$ → 처방 자세 → 챔버압",
            "→ 저널 힘 (Ocvirk)",
            "→ 피스 2개 × (곡면·평면 Reynolds 풀이 → 접촉)",
            "→ 시일 → 힘·모멘트 → 가속도 9",
        ],
        fill=FILM_TINT,
        edge=FILM,
        size=10,
        head_size=11,
        head_color=FILM,
        name="f 평가 내용",
    )
    note_line(
        s,
        "기호 정의는 다음 장. 실측 거동 (1800 rpm): 차수 1–3, 1회전 약 6 700 스텝, 4회전 적분 후 마지막 1회전 180점 보간 출력.",
        y=6.27,
    )
    _summary(
        s,
        rich(
            "예측 → 뉴턴 보정 (반복마다 $\\b{f}$ 평가) → 오차 검사 → 채택; 실패하면 $J$ 갱신 또는 $\\Delta t$ 축소."
        ),
    )
    return s


def slide_time_vars(prs, layout):
    """BDF variable table (DRAFT_REVIEW_v2 p.15): scipy's own symbols, Δt for its h."""

    s = new_slide(
        prs,
        layout,
        "4. 수치해석 모델 구축 - 시간 차분 (2) 변수 정의",
        "BDF 기호 정의 — 상태벡터, 스텝·차수, 예측·보정, 오차·허용오차",
        source="출처: scipy 1.18 bdf.py (MAX_ORDER 5, NEWTON_MAXITER 4, kappa, gamma, alpha, error_const, newton_tol); dynamics.py:1885–1900",
    )
    badge(s, "완료")
    rows = [
        (
            "$\\b{s}$",
            "상태벡터 18성분: $e_{jx}$, $e_{jy}$, $x_s$, $y_s$, $x_d$, $y_d$ (m); $\\delta\\varphi_r$, $\\varphi_s$, $\\varphi_d$ (rad); 그 시간미분 9개 (m/s, rad/s)",
            "y",
        ),
        (
            "$\\b{f}(t, \\b{s})$",
            "$\\dot{\\b{s}}$ = [속도 9; 가속도 9]. 가속도 = 유막 압력(Reynolds) → 힘·모멘트 → 운동방정식",
            "fun",
        ),
        (
            "$t_n$, $\\Delta t$",
            "$n$ 번째 시각, 스텝 (유막 두께 $h$ 와 구분해 $\\Delta t$ 로 표기)",
            "t, h",
        ),
        ("$k$", "BDF 차수 1–5, 과거 해 $k$ 개 사용 (이 장에서만; 다른 장의 $k$ 는 피스)", "order"),
        ("$\\nabla^j\\b{s}_n$", "$j$ 차 후진차분, $\\nabla^0\\b{s}_n = \\b{s}_n$", "D[j]"),
        (
            "$\\b{s}^*_{n+1}$",
            "예측값 $= \\sum_{j=0}^{k}\\nabla^j\\b{s}_n$ (다항식 외삽, $\\b{f}$ 평가 없음)",
            "y_predict",
        ),
        (
            "$\\gamma_j$, $\\alpha_k$",
            "$\\gamma_j = \\sum_{i=1}^{j}1/i$,  $\\alpha_k = (1 − \\kappa_k)\\gamma_k$,  $\\kappa$ = (−0.185, −1/9, −0.0823, −0.0415, 0) — NDF 수정",
            "gamma, alpha",
        ),
        (
            "$c$, $\\b{ψ}$",
            "$c = \\Delta t/\\alpha_k$,  $\\b{ψ} = \\sum_{j=1}^{k}\\gamma_j\\nabla^j\\b{s}_n/\\alpha_k$ (과거 이력 상수항)",
            "c, psi",
        ),
        (
            "$\\b{r}(\\b{s})$",
            "잔차 $= \\b{d} − c\\b{f}(t_{n+1}, \\b{s}) + \\b{ψ} = 0$ — 암시적 방정식",
            "—",
        ),
        (
            "$J$",
            "$∂\\b{f}/∂\\b{s}$ (18 × 18), 전진 유한차분 ($\\b{f}$ 19회); 수렴 실패 때만 갱신, $LU(I − cJ)$ 는 $\\Delta t$·$k$ 바뀔 때 재분해",
            "J, LU",
        ),
        (
            "$q$, $\\tau_N$",
            "뉴턴 반복 0–3 (최대 4회); $\\tau_N$ = max(10ε/rtol, min(0.03, √rtol)) = 3.2 × $10^{−3}$",
            "k, newton_tol",
        ),
        (
            "$\\b{d}$, $C_k$",
            "$\\b{d} = \\b{s}_{n+1} − \\b{s}^*_{n+1}$; 국소 오차 $C_k\\b{d}$,  $C_k = \\kappa_k\\gamma_k + 1/(k + 1)$",
            "d, error_const",
        ),
        (
            "$\\b{w}$",
            "atol + rtol·|$\\b{s}$|: rtol $10^{−5}$; atol 위치 $10^{−10}$ (저널 $10^{−11}$) m·rad, 속도 $10^{−6}$",
            "scale",
        ),
        (
            "$\\sigma_s$",
            "안전계수 $0.9(2·4 + 1)/(2·4 + n_{iter})$ ($n_{iter}$: 이번 스텝 뉴턴 횟수); 증가 배율 ≤ 10, 감소 ≥ 0.2",
            "safety",
        ),
    ]
    _table(
        s,
        0.3,
        1.35,
        [1.45, 9.65, 1.65],
        [[rich(a), rich(b), rich(c)] for a, b, c in rows],
        header=["기호", "정의", "scipy 변수"],
        size=10,
        row_h=0.32,
    )
    _summary(
        s,
        rich(
            "$J$·LU 는 얼려 재사용 (simplified Newton) → 스텝 비용은 대부분 $\\b{f}$ 평가 = 유막 4개 Reynolds 풀이."
        ),
    )
    return s


def _h3(index):
    return sup(sub(v("h"), u(index)), u("3"))


def _pd(num, var):
    return frac(cat(u("∂"), v(num)), cat(u("∂"), v(var)))


def _flux(var):
    return cat(sup(v("h"), u("3")), frac(cat(u("d"), v("p")), cat(u("d"), v(var))))


def slide_space_derivation(prs, layout):
    """Reynolds: continuous → control-volume → discrete, both films (DRAFT_REVIEW_v2 p.16)."""

    s = new_slide(
        prs,
        layout,
        "4. 수치해석 모델 구축 - 공간 차분 (1) 이산화",
        "1-D Reynolds 식의 유한체적 이산화 — 곡면막·평면막 소스 $g$ 와 면 계수 $h^3_{i±1/2}$",
        source="출처: old_ppt p.6; films.py arc_film_force (소스 :775), flat_slider_film (:1003), solve_line_pressure (:458), poiseuille_bias_pressure; docs/discretization.md §2.1–2.3",
    )
    badge(s, "완료")
    curved_a = lambda: cat(  # noqa: E731
        d_dx(_flux("β"), "β"),
        u(" = 12"),
        v("μ"),
        sup(sub(v("R"), v("p")), u("2")),
        paren(cat(v("Ω"), _pd("h", "β"), u(" + "), _pd("h", "t")), "[", "]"),
        u(" ≡ "),
        sub(v("g"), v("c")),
    )
    curved_b = lambda: cat(  # noqa: E731
        sub(v("g"), v("c")),
        u(" = 12"),
        v("μ"),
        sup(sub(v("R"), v("p")), u("2")),
        paren(
            cat(
                v("Ω"),
                paren(
                    cat(
                        sub(v("e"), v("x")),
                        u("sin "),
                        v("β"),
                        u(" − "),
                        sub(v("e"), v("y")),
                        u("cos "),
                        v("β"),
                    )
                ),
                u(" − "),
                paren(
                    cat(
                        sub(dot(v("e")), v("x")),
                        u("cos "),
                        v("β"),
                        u(" + "),
                        sub(dot(v("e")), v("y")),
                        u("sin "),
                        v("β"),
                    )
                ),
            ),
            "[",
            "]",
        ),
    )
    flat_a = lambda: cat(  # noqa: E731
        d_dx(_flux("s"), "s"),
        u(" = 12"),
        v("μ"),
        paren(cat(frac(v("U"), u("2")), _pd("h", "s"), u(" + "), _pd("h", "t")), "[", "]"),
        u(" ≡ "),
        sub(v("g"), v("f")),
    )
    flat_b = lambda: cat(  # noqa: E731
        sub(v("g"), v("f")),
        u(" = 12"),
        v("μ"),
        paren(
            cat(
                frac(sub(dot(v("y")), u("p,k")), u("2")),
                sub(v("φ"), v("k")),
                u(" − "),
                sub(dot(v("δ")), v("k")),
                u(" + "),
                v("s"),
                sub(dot(v("φ")), v("k")),
            ),
            "[",
            "]",
        ),
    )
    for x, head, colour, eq_a, link, eq_b in (
        (
            0.4,
            "(1) 곡면막 — 좌표 $\\beta$ (홈 둘레각), 호 길이 $x = R_p\\beta$",
            FILM,
            curved_a,
            "$h = c_c − (e_x\\cos\\beta + e_y\\sin\\beta)$ 를 넣으면",
            curved_b,
        ),
        (
            6.85,
            "(1) 평면막 — 좌표 $s$ (젖은 패드 중앙 0, 마우스 쪽 +)",
            EOM,
            flat_a,
            "$h = (c_f − \\delta_k) + s\\varphi_k$, $U = \\dot y_{p,k}$ 를 넣으면",
            flat_b,
        ),
    ):
        panel(s, x, 1.4, 6.1, 1.95)
        text_box_in(
            s, x + 0.12, 1.45, 5.9, 0.3, [rich(head)], size=12, color=colour, name="막 머리"
        )
        equations(s, x + 0.15, 1.78, 5.85, 0.55, [[("m", eq_a)]], size=13, name="연속식")
        text_box_in(s, x + 0.12, 2.36, 5.9, 0.28, [rich(link)], size=11, name="대입")
        equations(s, x + 0.15, 2.68, 5.85, 0.6, [[("m", eq_b)]], size=13, name="소스")
    text_box_in(
        s,
        0.4,
        3.38,
        12.6,
        0.3,
        [
            rich(
                "$\\Omega$ = ($\\dot\\varphi + \\dot\\varphi_k$)/2: 곡면 동반 각속도. $\\mu$ 점도, $R_p$ 피스 곡면 반지름. 이하 두 막 공통으로 $\\xi$ = $\\beta$ 또는 $s$, $g$ = $g_c$ 또는 $g_f$."
            )
        ],
        size=11,
        color=GREY,
        name="기호 설명",
    )
    panel(s, 0.4, 3.75, 7.6, 2.45)
    text_box_in(
        s,
        0.55,
        3.82,
        7.3,
        0.3,
        [rich("(2) 검사체적 $[\\xi_{i−1/2}, \\xi_{i+1/2}]$ 에서 적분")],
        size=12,
        name="적분형 머리",
    )
    equations(
        s,
        0.7,
        4.15,
        7.2,
        0.65,
        [
            [
                (
                    "m",
                    lambda: cat(
                        sub(paren(_flux("ξ"), "[", "]"), u("i+1/2")),
                        u(" − "),
                        sub(paren(_flux("ξ"), "[", "]"), u("i−1/2")),
                        u(" = "),
                        nary("∫", cat(v("g"), u(" d"), v("ξ")), u("i−1/2"), u("i+1/2")),
                        u(" ≈ Δ"),
                        v("ξ"),
                        u(" "),
                        sub(v("g"), v("i")),
                    ),
                )
            ]
        ],
        size=13,
        name="적분형",
    )
    text_box_in(
        s,
        0.55,
        4.9,
        7.3,
        0.3,
        [rich("(3) 면 플럭스를 이웃 절점 차분으로 → 내부 절점 $i$ = 1 … $N$ − 2 마다 3점 식")],
        size=12,
        name="이산식 머리",
    )
    equations(
        s,
        0.7,
        5.25,
        7.2,
        0.6,
        [
            [
                (
                    "m",
                    lambda: cat(
                        _h3("i−1/2"),
                        sub(v("p"), u("i−1")),
                        u(" − "),
                        paren(cat(_h3("i−1/2"), u(" + "), _h3("i+1/2"))),
                        sub(v("p"), v("i")),
                        u(" + "),
                        _h3("i+1/2"),
                        sub(v("p"), u("i+1")),
                        u(" = Δ"),
                        sup(v("ξ"), u("2")),
                        sub(v("g"), v("i")),
                    ),
                )
            ]
        ],
        size=13,
        name="이산식",
    )
    rows = [
        [
            rich("$g_i$ (절점값)"),
            rich(
                "소스. 쐐기 항은 면 유막의 차 $h_{i+1/2} − h_{i−1/2}$, 스퀴즈 항은 절점 $i$ 값 → (3) 우변"
            ),
        ],
        [
            rich("$h^3_{i±1/2}$ (면값)"),
            rich("플럭스 계수 $((h_i + h_{i±1})/2)^3$, 두 절점 사이 면 → (3) 좌변 계수"),
        ],
        [
            rich("끝 절점"),
            rich(
                "$i$ = 0, $N$ − 1: Dirichlet. 총압 = $p_{hydro}$ (끝 0으로 (3)을 풂) + $p_{gas}$ (끝 = 리세스 / 챔버압)"
            ),
        ],
        [
            rich("풀이"),
            rich("삼중대각 → Thomas ($O(N)$), 마지막에 $p$ ← max($p$, $p_{cav}$) (다음 장)"),
        ],
    ]
    _table(s, 8.2, 3.75, [1.45, 3.45], rows, header=["항목", "정의와 역할"], size=10, row_h=0.5)
    _summary(
        s,
        rich(
            "곡면·평면은 소스 $g$ 만 다르고, 검사체적 적분과 3점 이산식은 같다 — 절점에 스퀴즈, 면에 $h^3_{i±1/2}$ 와 쐐기의 $h_{i±1/2}$."
        ),
    )
    return s


def slide_space(prs, layout):
    s = new_slide(
        prs,
        layout,
        "4. 수치해석 모델 구축 - 공간 차분 (2) 캐비테이션",
        "격자·경계조건·캐비테이션 — 곡면 $N_\\beta$ = 121, 평면 $N_s$ = 81 (균일)",
        source="출처: old_ppt p.6; films.py:458 solve_line_pressure; docs/discretization.md §2",
    )
    sc = 0.235
    fr = Frame((2.2, 3.75), sc)
    xs, ys = bush_piece_outline_mm(0.0, 0.0, 1.0)
    freeform(
        s,
        fr,
        list(zip(xs, ys, strict=True)),
        closed=True,
        fill=BUSH_FILL,
        line=BUSH_LINE,
        width=1.25,
        name="피스",
    )
    circle(s, fr, (0.0, 0.0), 0.25, fill=COL_OS, line=None, name="점 Os")
    _label_mm(s, fr, (0.9, -0.9), "$O_s$", w=0.4, color=COL_OS)
    # curved nodes (every 6th of 121 shown) on the face arc, flat nodes (every 4th of 81)
    half = 53.05
    for k in range(0, 121, 6):
        a = 90.0 - half + 2 * half * k / 120
        p = polar(7.97, a, (0.0, 0.0))
        circle(s, fr, p, 0.16, fill=FILM, line=None, name="곡면 절점")
    for k in range(0, 81, 4):
        yy = -5.97 + 11.94 * k / 80
        circle(s, fr, (3.99, yy), 0.14, fill=EOM, line=None, name="평면 절점")
    for a in (90.0 - half, 90.0 + half):  # the two Dirichlet end nodes
        p = polar(7.97, a, (0.0, 0.0))
        circle(s, fr, p, 0.3, fill=CONTACT, line=None, name="경계 절점")
    _label_mm(
        s,
        fr,
        polar(9.2, 90.0 + half + 8, (0, 0)),
        "곡면 끝: 리세스 4.0 MPa",
        w=1.8,
        size=10,
        color=CONTACT,
    )
    _label_mm(
        s,
        fr,
        polar(9.2, 90.0 - half - 8, (0, 0)),
        "곡면 끝: 자기 챔버압",
        w=1.6,
        size=10,
        color=CONTACT,
    )
    _turn_mm(s, fr, (0.0, 0.0), 9.3, 110.0, 70.0, FILM)
    _label_mm(s, fr, (10.4, 0.0), "$\\beta$", w=0.3, color=FILM)
    _arrow_mm(s, fr, (2.9, -2.0), (2.9, 2.0), EOM)
    _label_mm(s, fr, (2.2, 2.4), "$s$", w=0.3, color=EOM)
    card(
        s,
        5.0,
        1.4,
        8.1,
        1.5,
        "캐비테이션 $p_{cav}$ = 0 MPa (절대압)",
        [
            "모든 압력은 절대압으로 푼다 (경계 0.82 / 3.24 / 4.0 MPa abs). 총압에 Gümbel 클램프 $p$ ← max($p$, $p_{cav}$) — 질량보존형(JFO) 아님.",
            "0 의 근거: 한 회전 안에서 변하지 않는 상수여야 함 (용존가스 확산 0.9–9 s ≫ 1회전 33 ms), J08 기준 모델과 같은 처리. 증기압보다 낮은 하한값.",
            "코드 확인 (1800 rpm, 180 각 × 2 피스, 클램프 유무 비교): 경계압이 0.82 MPa 이상이어도 캐비테이션 영역이 생긴다.",
        ],
        fill=CONTACT_TINT,
        edge=CONTACT,
        size=10,
        head_size=12,
        head_color=CONTACT,
        name="캐비테이션 가정",
    )
    cav_rows = [
        [rich("곡면 IN"), rich("98 / 180"), rich("132–304°, 346–6°"), rich("20 % (최대 74 %)")],
        [rich("곡면 OUT"), rich("4 / 180"), rich("354–6° (상사점)"), rich("23 % (최대 57 %)")],
        [rich("평면 IN / OUT"), rich("3 / 2"), rich("354–6° (상사점)"), rich("73 % / 57 %")],
    ]
    _table(
        s,
        5.0,
        3.1,
        [1.6, 1.4, 2.4, 2.7],
        cav_rows,
        header=["막", "클램프 작동 각", "크랭크각", "젖은 절점 중 클램프 비율 (평균)"],
        size=10,
        row_h=0.27,
    )
    text_box_in(
        s,
        5.0,
        4.25,
        8.1,
        0.3,
        [
            rich(
                "클램프를 끄면 최저 −487 MPa (곡면), −43 MPa (평면) — 쐐기·스퀴즈 음압이 경계압보다 수백 배 커서 덮이지 않는다."
            )
        ],
        size=10,
        color=GREY,
        name="캐비테이션 근거",
    )
    rows = [
        [
            rich("좌표"),
            rich("$\\beta$ (홈 둘레각, 반시계 +)"),
            rich("$s$ (젖은 패드 중앙 0, 마우스 쪽 +)"),
        ],
        [rich("절점"), rich("$N_\\beta$ = 121 균일"), rich("$N_s$ = 81 균일")],
        [rich("구간"), rich("랜드 ∩ 피스 면, 닫힌 구간 잘라냄"), rich("젖은 길이 11.47–11.94 mm")],
        [
            rich("경계 절점"),
            rich("양 끝 Dirichlet: 리세스 4.0 / 챔버압"),
            rich("안쪽 리세스 4.0 / 바깥 챔버압"),
        ],
        [rich("풀이"), rich("보존형 FVM 3점, 삼중대각 (Thomas)"), rich("동일")],
    ]
    _table(s, 5.0, 4.6, [1.3, 3.4, 3.4], rows, header=["", "곡면막", "평면막"], size=10, row_h=0.26)
    note_line(
        s,
        "그림 절점은 일부만 (곡면 6, 평면 4개마다). 돌기 접촉압은 같은 절점·간극 $h_i$ 에서 폐형식. 캐비테이션 수치: results/data/cavitation/*.dat (strand 1 vs 3).",
        y=6.27,
    )
    _summary(
        s,
        rich(
            "$p_{cav}$ = 0 MPa 클램프는 실제로 작동 — 흡입측 곡면막은 회전의 절반 이상에서 일부 절점이 캐비테이션."
        ),
    )
    return s


def slide_scope(prs, layout):
    s = new_slide(
        prs,
        layout,
        "4. 수치해석 모델 구축 - 구현 범위와 더 엄밀한 모델",
        "현재 가정과 엄밀 모델 — 구현 시 예상 영향",
        source="출처: 코드 (src/mochi), Part B §5.3 (R1); DRAFT_REVIEW_v1 11페이지",
    )
    rows = [
        [
            rich("유막 차원"),
            rich("축방향 균일 1-D"),
            rich("2-D Reynolds (측면 누설)"),
            rich("유막 하중능력이 낮아져 간극 감소·접촉 증가 가능"),
        ],
        [
            rich("챔버압"),
            rich("크랭크각 처방, 누설·밸브 동역학 없음"),
            rich("질량·에너지 보존 챔버 모델, 측정압 입력"),
            rich("토출 과압·재압축 피크 → 피스 하중 변화"),
        ],
        [
            rich("점도"),
            rich("$\\mu$ = 0.010 Pa·s 상수"),
            rich("냉매 용해·온도 의존 점도"),
            rich("$\\mu$ 감소 시 유막 두께·전단 손실 감소"),
        ],
        [
            rich("강체"),
            rich("부품 강체"),
            rich("탄성·열변형"),
            rich("간극 형상 $g_0(s)$ 변화 (패치 잔차로 감시)"),
        ],
        [
            rich("면외 운동"),
            rich("2-D 평면 운동"),
            rich("축방향 기울기 자유도"),
            rich("상·하 에지 간극 차이 (J08 측정 항목)"),
        ],
        [
            rich("캐비테이션"),
            rich("Gümbel (총압 0 MPa 절단)"),
            rich("질량보존 (JFO/Elrod)"),
            rich("재형성 경계·압력 분포 변화"),
        ],
        [rich("형상"), rich("공칭 원·평면"), rich("측정 형상 $g_0(s)$"), rich("국소 간극 편차")],
        [
            rich("로터–실린더"),
            rich("접선 $e = R_{cyl} − R_r$"),
            rich("실측 반경 차 5 µm 반영"),
            rich("시일 접촉 시점·하중 변화"),
        ],
    ]
    _table(
        s,
        0.4,
        1.4,
        [1.4, 2.9, 3.4, 4.8],
        rows,
        header=["항목", "현재 가정", "더 엄밀히 하면", "예상 영향"],
        size=11,
        row_h=0.47,
    )
    note_line(
        s,
        "근거: geometry.py:179, dynamics.py:437/1112/1893, films.py:47/458/690/923, "
        "contact.py:108/418, chamber.py:45/63/543",
        y=5.75,
    )
    _summary(
        s,
        rich(
            "현재 모델은 2-D 강체·1-D 유막·처방 챔버압이며, 위 항목은 시험과의 차이를 해석할 때의 후보다."
        ),
    )
    return s


def slide_pred_speed(prs, layout, sw):
    s = new_slide(
        prs,
        layout,
        "4. 수치해석 모델 구축 - 시험 전 예측 (회전수)",
        "회전수별 예측 — 주기당 일 일정, 동력은 회전수에 비례",
        source="출처: scripts/predict_speed_sweep.py, make_stage5_figures.py work_power_plots; results/data/stage5/work_power_vs_speed.dat",
    )
    picture(s, FIGS / "work_per_cycle_vs_speed.png", 0.3, 1.35, w=4.3)
    picture(s, FIGS / "power_vs_speed.png", 4.7, 1.35, w=4.3)
    rows = []
    for rpm in RPMS:
        r = sw[rpm]
        d = r["deep"]
        rows.append(
            [
                rich(f"{rpm}"),
                rich(f"{r['out_c_min']:.2f} / {r['flat_min']:.2f}"),
                rich(f"{d[0]:.0f}–{d[1]:.0f}°"),
                rich(f"{r['out_ec'][0]:.0f}–{r['out_ec'][1]:.0f}"),
            ]
        )
    _table(
        s,
        9.2,
        1.45,
        [0.75, 1.35, 1.0, 0.85],
        rows,
        header=["rpm", "최소 분리 곡/평 µm", "토출측 곡면 접촉", "토출측 편심 µm"],
        size=10,
        row_h=0.45,
    )
    prose(
        s,
        9.2,
        3.9,
        3.95,
        2.3,
        [
            ("b", "지시일 (P–V): 24.6 J/사이클로 회전수와 무관 — 챔버압 규칙이 크랭크각만의 함수"),
            ("b", "기계 손실: 사이클당 일도 회전수와 함께 증가 (유막 전단이 속도에 비례)"),
            ("w", "챔버압·점도는 회전수와 무관하게 둔 결과"),
        ],
        size=11,
    )
    _summary(
        s, rich("동력은 회전수에 비례하므로, 비교는 사이클당 일(J)과 동력(W)을 함께 봐야 한다.")
    )
    return s


def slide_j08(prs, layout):
    s = new_slide(
        prs,
        layout,
        "4. 수치해석 모델 구축 - 문헌 측정값과의 비교",
        "J08 측정 간극과의 비교 — Tanaka et al., Trans. JSRAE, 2008, 와전류 센서 부시 상·하 에지",
        source="출처: old_ppt p.30–31 (그림), docs/reference_bush_validation.md §2–3, §7",
    )
    picture(s, ASSETS / "old_ppt" / "p31_3.png", 0.3, 1.35, h=4.3)
    picture(s, ASSETS / "old_ppt" / "p31_1.png", 5.25, 1.35, w=2.4)
    caption(
        s, 0.3, 5.7, 4.9, "old PPT p.31: 측정(실선) vs 모델(일점쇄선), 1.6 MPa·1680 rpm", size=10
    )
    caption(s, 5.1, 3.4, 2.7, "J08 센서 위치", size=10)
    prose(
        s,
        7.9,
        1.4,
        5.2,
        4.6,
        [
            ("h", "비교 결과"),
            (
                "b",
                "블레이드 운동 반영 후 잔차 RMS 상단 5.34 / 하단 1.62 µm (에지 피크-피크의 58.5 / 25.2 %)",
            ),
            ("b", "운전 조건 스윕에서는 개선이 유지되지 않음"),
            ("h", "이 비교의 한계"),
            (
                "w",
                "비교에 쓴 모델은 유막 자유도를 클램프로 구속: 곡면 편심비 0.99 상한이 실제로 걸리고, 접근량·기울기에도 상한이 있음",
            ),
            (
                "b",
                "초기 하네스는 자세각을 근 찾기로 풀며 범위를 벗어나면 ±한계로 고정 (29 % 구간에서 포화)",
            ),
            (
                "b",
                "상대 기계는 다이킨형 (블레이드-로터 일체, 부시가 실린더 시트에서 요동) — 우리 기계의 거울 구조",
            ),
            ("b", "시험기 9자유도 모델은 미완 (방정식 발산)"),
        ],
        size=11,
    )
    _summary(
        s,
        rich(
            "문헌 비교는 구속된 모델에서의 부분 일치이며, 우리 기계의 첫 직접 비교는 본 가시화 시험이다."
        ),
    )
    return s


def slide_s5_fps(prs, layout):
    s = new_slide(
        prs,
        layout,
        "5. 가시화 시험 방법론 - 촬영 속도와 시야",
        "fps와 시야의 상충 — ROI 축소, 스케일 불변",
        source="출처: DRAFT_REVIEW_v1 추가 항목; 2,500 → 3,200 fps 세로 시야 감소 확인 (사용자)",
    )
    rows = [
        [rich("2,000"), rich("1,024"), rich("13.3"), rich("22.1"), rich("풀해상도 최대")],
        [rich("2,500"), rich("~820"), rich("10.7"), rich("17.7"), rich("")],
        [rich("3,200"), rich("~640"), rich("8.3"), rich("13.8"), rich("")],
        [rich("4,000"), rich("512"), rich("6.7"), rich("11.1"), rich("")],
        [rich("5,400"), rich("~380"), rich("4.9"), rich("8.2"), rich("1800 rpm, 2°/프레임")],
    ]
    _table(
        s,
        0.4,
        1.45,
        [1.0, 1.4, 1.6, 1.6, 1.9],
        rows,
        header=["fps", "읽는 행 수 (근사)", "세로 시야 mm @13 µm/px", "@21.6 µm/px", "비고"],
        size=11,
        row_h=0.42,
    )
    note_line(
        s,
        "Mini UX50: 1280 × 1024 에서 2,000 fps, 그 위는 대략 fps × 행 수 ≈ 일정 (폭 1280 유지). 정확한 단계는 카메라 소프트웨어 fps 목록으로 확정 (TBD).",
        y=4.05,
    )
    prose(
        s,
        0.4,
        4.45,
        7.7,
        1.8,
        [
            (
                "b",
                "관측창 지름 22 mm 는 21.6 µm/px 에서 약 1,020 px → 풀해상도에서 세로가 꽉 참, fps를 올리면 창 위아래가 잘림",
            ),
            (
                "b",
                "판단 기준: 잘린 ROI 안에 최소 가시 시점에도 부시 패치 ≥ 3, 베인·하우징 기준 패치, 부시 폭 전체(캘리브레이션)가 들어오는가",
            ),
            ("b", "스케일(µm/px) 불변 → 부시 폭 캘리브레이션 그대로 유효, 노출 시간은 시야와 무관"),
        ],
        size=12,
    )
    rows2 = [
        [
            rich("1) 크랭크각 간격 확대"),
            rich("2,000 fps = 1800 rpm 에서 5.4°/프레임"),
            rich("위상평균으로 보완"),
        ],
        [
            rich("2) 시험 회전수 낮춤"),
            rich("같은 fps 로 각 분해능 확보"),
            rich("목표 조건과 달라짐"),
        ],
        [rich("3) 배율 낮춤"), rich("µm/px 증가 → 같은 행 수로 넓은 시야"), rich("해상도 손해")],
    ]
    _table(
        s, 8.4, 1.45, [1.6, 1.75, 1.3], rows2, header=["선택지", "효과", "대가"], size=10, row_h=0.6
    )
    note_line(
        s,
        "선택은 시험 조건 확정 시 함께 결정. 합성 벤치 가시율 스윕에 ROI 높이(1024/820/640/512 행)를 변수로 추가.",
        y=5.75,
    )
    _summary(
        s,
        rich(
            "고속 촬영의 제약은 해상도가 아니라 세로 시야이며, ROI 안에 패치와 기준 치수가 남는지가 기준이다."
        ),
    )
    return s


def slide_appendix_b(prs, layout):
    s = new_slide(
        prs,
        layout,
        "부록 B. 가시화 시험도",
        "지그 위 압축기와 하부 카메라 — 광축 수직",
        source="출처: old_ppt p.69–74, assets/from_user/equipment/image.png (지그)",
    )
    # schematic side view, mm -> inches at 0.0068 in/mm (about 1:150)
    k = 0.0045
    floor_y = 6.1

    def at(xmm, ymm):
        return 1.0 + xmm * k, floor_y - ymm * k

    # jig: two posts and the table top at 605 mm
    for xm in (0.0, 560.0):
        x0, y0 = at(xm, 605.0)
        box_in(s, x0, y0, 30 * k, 605 * k, fill=BODY_TINT, line=GREY, width=0.75, name="지그 기둥")
    x0, y0 = at(0.0, 625.0)
    box_in(s, x0, y0, 590 * k, 20 * k, fill=BODY_TINT, line=GREY, width=0.75, name="지그 상판")
    # compressor body on the table, bottom cap with the window
    x0, y0 = at(170.0, 625.0 + 330.0)
    box_in(
        s,
        x0,
        y0,
        250 * k,
        330 * k,
        shape=MSO_SHAPE.ROUNDED_RECTANGLE,
        fill=WHITE,
        line=BLACK,
        width=1.0,
        name="압축기",
    )
    x0, y0 = at(250.0, 625.0)
    box_in(s, x0, y0, 90 * k, 25 * k, fill=BLACK, line=None, name="바텀 캡")
    x0, y0 = at(277.0, 610.0)
    box_in(s, x0, y0, 36 * k, 10 * k, fill=RGBColor(0x9E, 0xC5, 0xE8), line=None, name="관측창")
    # camera + lens on the tripod, pointing up
    x0, y0 = at(250.0, 475.0)
    box_in(
        s, x0, y0, 90 * k, 170 * k, fill=RGBColor(0x40, 0x40, 0x40), line=None, name="180 mm 렌즈"
    )
    x0, y0 = at(240.0, 305.0)
    box_in(s, x0, y0, 110 * k, 130 * k, fill=BLACK, line=None, name="카메라")
    for dx in (-90.0, 0.0, 90.0):
        seg_in(s, at(295.0, 175.0), at(295.0 + dx, 0.0), line=GREY, width=1.5, name="삼각대")
    seg_in(
        s,
        at(295.0, 475.0),
        at(295.0, 610.0),
        line=CONTACT,
        width=1.5,
        dash=MSO_LINE_DASH_STYLE.DASH,
        name="광경로",
    )
    for side in (-1.0, 1.0):
        lx, ly = at(295.0 + side * 110.0, 470.0)
        box_in(
            s,
            lx - 0.08,
            ly - 0.08,
            0.16,
            0.16,
            shape=MSO_SHAPE.OVAL,
            fill=GAS,
            line=None,
            name="조명",
        )
        seg_in(
            s,
            (lx, ly),
            at(295.0, 605.0),
            line=GAS,
            width=1.0,
            dash=MSO_LINE_DASH_STYLE.SQUARE_DOT,
            name="조명 광선",
        )
    labels = [
        ((430.0, 800.0), "압축기 (지그 위)"),
        ((360.0, 645.0), "바텀 캡 + 석영 관측창 R11 mm"),
        ((360.0, 540.0), "광경로 (수직), 퍼널–렌즈 130 mm"),
        ((360.0, 400.0), "180 mm 망원 렌즈"),
        ((370.0, 250.0), "Photron FASTCAM Mini UX50"),
        ((420.0, 470.0), "MR16 할로겐 조명 (경사)"),
        ((380.0, 90.0), "삼각대"),
    ]
    for (xm, ym), text in labels:
        lx, ly = at(xm, ym)
        text_box_in(s, lx, ly - 0.14, 2.6, 0.28, [rich(text)], size=11, name=f"시험도 {text[:6]}")
    ax_, ay_ = at(-40.0, 605.0)
    seg_in(
        s,
        at(-40.0, 0.0),
        (ax_, ay_),
        line=BLACK,
        width=1.0,
        head=True,
        tail=True,
        arrow="sm",
        name="높이 605",
    )
    text_box_in(
        s,
        ax_ - 0.75,
        ay_ + 1.8,
        0.7,
        0.28,
        [rich("605 mm")],
        size=11,
        align=PP_ALIGN.RIGHT,
        name="605",
    )
    picture(s, ASSETS / "from_user" / "equipment" / "image.png", 8.6, 1.4, w=4.5)
    caption(s, 8.6, 5.3, 4.5, "지그 (CAD): 압축기 하면에서 바닥까지 605 mm", size=10)
    prose(
        s,
        8.6,
        5.55,
        4.5,
        0.8,
        [("b", "필요 높이 530 mm (카메라·렌즈 300 mm + 퍼널–렌즈 130 mm + 여유)")],
        size=10,
    )
    note_line(
        s,
        "조명 사양과 배치는 이 장에서만 설명한다 (5장은 이 장을 참조). 관측창: 평면도·평행도 3–5 µm, 5개 제작.",
        y=6.3,
    )
    return s


def build() -> Path:
    prs = Presentation(str(SKELETON))
    layout = next(lay for lay in prs.slide_layouts if lay.name == "Title Subtitle Content")
    cover, contents, background, kpi, geometry = list(prs.slides)
    edit_cover(cover)
    edit_contents(contents)
    badge(background, "완료")
    badge(kpi, "완료")
    fill_geometry(geometry)
    sw = sweep_rows()

    lit = slide_literature(prs, layout)
    order = [cover, contents, background, lit, kpi, geometry]
    order += [
        slide_points(prs, layout),
        slide_dof(prs, layout),
        slide_chamber(prs, layout),
        slide_films(prs, layout),
        slide_film_domain(prs, layout),
        slide_contact(prs, layout),
        slide_fbd_rotor(prs, layout),
        slide_fbd_s(prs, layout),
        slide_fbd_d(prs, layout),
    ]
    order += [
        slide_time(prs, layout),
        slide_time_vars(prs, layout),
        slide_space_derivation(prs, layout),
        slide_space(prs, layout),
        slide_scope(prs, layout),
        slide_pred_base(prs, layout, sw),
        slide_pred_clearance(prs, layout, sw),
        slide_pred_speed(prs, layout, sw),
        slide_j08(prs, layout),
    ]
    order += [
        slide_s5_strategy(prs, layout),
        slide_s5_view(prs, layout),
        slide_s5_chain(prs, layout),
        slide_s5_conditions(prs, layout, sw),
        slide_s5_bench_setup(prs, layout),
        slide_s5_bench_sweeps(prs, layout),
        slide_s5_bench_table(prs, layout),
        slide_s5_fps(prs, layout),
        slide_s5_plan(prs, layout),
    ]
    order += [
        slide_placeholder(
            prs,
            layout,
            "6. 시험 정합성 확인 및 모델 개선",
            "시험 후 작성",
            [
                "해석–시험 비교: 크랭크각별 9자유도, 간극 궤적, 접촉 구간 (비교 계층은 5장)",
                "불일치 원인 분석과 모델 개선 (구현 범위 장의 미구현 조건에서 선정)",
                "클리어런스 추가 확인안 ($C_{meas}$ 입력 재해석)",
            ],
            "출처: SWING_BUSH_PPT_SPEC.md A1 ⑥",
        ),
        slide_placeholder(
            prs,
            layout,
            "7. 과제 활용 범위와 연구결과 총론",
            "최종 단계 작성",
            [
                "기계효율 예측 반영, 설계 적용",
                "한계와 후속 연구: 3차원 확장 (롤러 상하 마찰, 2-D Reynolds, 로터 틸팅) — old p.25 계획",
            ],
            "출처: SWING_BUSH_PPT_SPEC.md A1 ⑦; old_ppt p.25",
        ),
        slide_appendix_a1(prs, layout),
        slide_appendix_a2(prs, layout),
        slide_appendix_b(prs, layout),
        slide_placeholder(
            prs,
            layout,
            "부록 C. 원 데이터 목록",
            "시험 후 작성",
            [
                "영상·계측 파일: 파일명 | 조건 | 날짜 | 프레임 수 | 용도",
                "해석 예측 파일: results/data/speed_sweep/prediction_<rpm>rpm.csv, .dat",
            ],
            "출처: SWING_BUSH_PPT_SPEC.md A1 부록 C",
        ),
        slide_appendix_d(prs, layout),
        slide_history(prs, layout),
    ]
    for k, slide in enumerate(order):
        move_slide(prs, slide, k)
        white_titles(slide)
        fix_glyphs(slide)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    try:
        prs.save(str(OUT))
        return OUT
    except PermissionError:  # open in PowerPoint
        alt = OUT.with_name(f"{OUT.stem}_{VERSION}.pptx")
        prs.save(str(alt))
        return alt


def main(argv: list[str] | None = None) -> int:
    global MATHTYPE
    args = sys.argv[1:] if argv is None else argv
    if "--omml" in args:  # Office math only, no Word/MathType needed
        MATHTYPE = False
        print(f"wrote {build()}")
        return 0
    path = build()
    if PENDING:
        print(f"converting {len(set(PENDING))} equations to MathType in Word ...")
        mathtype_ole.convert_pending(PENDING)
        PENDING.clear()
        path = build()
        if PENDING:
            raise RuntimeError(f"{len(PENDING)} equations still not in the MathType cache")
    mathtype_ole.prune(USED)
    print(f"wrote {path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
