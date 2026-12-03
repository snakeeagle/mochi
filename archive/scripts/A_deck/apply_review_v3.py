"""Apply docs/DRAFT_REVIEW_v3.md to the user's deck **in place**.

The deck of record is the user's hand-edited file (memory: deck-user-edits-preserved): this
script never rebuilds it. It starts from the user's file as saved on 2026-10-06
(``swing_bush_work/baseline/resulting_file_user_2026-10-06.pptx``), touches only the slides and
shapes DRAFT_REVIEW_v3 names, and writes ``docs/decks/resulting_file.pptx``. Re-running it
starts from the same file, so it is repeatable.

Usage::

    PYTHONPATH=src python scripts/apply_review_v3.py
"""

# Slide text is Korean prose kept one sentence per string so it reads as it will on the slide.
# ruff: noqa: E501

from __future__ import annotations

import json
import re
import sys
from pathlib import Path

import numpy as np
from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.shapes import MSO_SHAPE
from pptx.enum.text import PP_ALIGN
from pptx.util import Emu, Inches, Pt

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT))

import make_swing_bush_deck as D  # noqa: E402
import mathtype_ole  # noqa: E402

SRC = ROOT / "docs" / "decks" / "swing_bush_work" / "baseline" / "resulting_file_user_2026-10-06.pptx"
OUT = ROOT / "docs" / "decks" / "resulting_file.pptx"
FIGS = ROOT / "docs" / "decks" / "swing_bush_work" / "figs"
OLD = ROOT / "docs" / "decks" / "swing_bush_work" / "assets" / "old_ppt"
BENCH = ROOT / "results" / "bench"
BLACK = RGBColor(0, 0, 0)
WHITE = RGBColor(0xFF, 0xFF, 0xFF)
#: one colour per point (DRAFT_REVIEW_v3: O_j and O_b must differ)
POINT = {
    "O": RGBColor(0x00, 0x00, 0x00),
    "Oj": RGBColor(0x2E, 0x7D, 0x4F),
    "Ob": RGBColor(0xD8, 0x1B, 0x60),
    "Og": RGBColor(0xC9, 0x8A, 0x1C),
    "Os": RGBColor(0x2B, 0x6C, 0xB0),
    "Od": RGBColor(0xC0, 0x5A, 0x1A),
}
CHANGES: list[str] = []  # what this script did, for the report


def log(msg: str) -> None:
    CHANGES.append(msg)


def E(x: float) -> int:
    return int(Inches(x))


def shapes_of(container):
    for sh in container.shapes:
        if sh.shape_type == 6:  # group
            yield from shapes_of(sh)
        else:
            yield sh


def remove(shape) -> None:
    el = shape._element
    el.getparent().remove(el)


def by_name(slide, name: str):
    return next((s for s in shapes_of(slide) if s.name == name), None)


def title_of(slide) -> str:
    for sh in slide.placeholders:
        if sh.placeholder_format.idx == 0:
            return sh.text_frame.text.strip()
    return ""


def bench(name: str) -> dict | None:
    p = BENCH / "cache" / f"{name}.json"
    return json.loads(p.read_text(encoding="utf-8")) if p.exists() else None


# ---- common rules ------------------------------------------------------------------------------

FLOW_SLIDES: set[int] = set()  # slides whose arrows/boxes are a flowchart (colour carries nothing)


def style_text_black(slide) -> None:
    """All body text black; title bar (title, slide number) and the status badge keep theirs."""

    for sh in shapes_of(slide):
        if sh.is_placeholder and sh.placeholder_format.idx in (0, 12):
            continue
        if sh.name == "상태 배지":
            continue
        frames = []
        if sh.has_text_frame:
            frames.append(sh.text_frame)
        if getattr(sh, "has_table", False) and sh.has_table:
            frames += [c.text_frame for r in sh.table.rows for c in r.cells]
        for fr in frames:
            for para in fr.paragraphs:
                for run in para.runs:
                    run.font.color.rgb = BLACK


def style_boxes(slide, flow: bool) -> None:
    """Text boxes drawn as filled shapes -> white fill, black outline; flowchart arrows black."""

    for sh in shapes_of(slide):
        if sh.name == "상태 배지" or sh.is_placeholder:
            continue
        if sh.shape_type == 1:  # auto shape
            has_text = sh.has_text_frame and sh.text_frame.text.strip()
            if has_text or sh.name in ("패널", "수식 패널") or sh.name.startswith("상자"):
                sh.fill.solid()
                sh.fill.fore_color.rgb = WHITE
                sh.line.color.rgb = BLACK
                sh.line.width = Pt(1.0)
        elif flow and sh.shape_type == 9 and (sh.name in ("화살표", "q 루프") or sh.name.startswith("화살표")):
            sh.line.color.rgb = BLACK


def replace_terms(slide) -> int:
    """'부시 부시' left by a find-and-replace, and any remaining 로터 / 피스 (-> 롤러 / 부시)."""

    n = 0
    pairs = (("부시 부시", "부시"), ("로터", "롤러"), ("부시 피스", "부시"), ("피스", "부시"))
    for sh in shapes_of(slide):
        frames = []
        if sh.has_text_frame:
            frames.append(sh.text_frame)
        if getattr(sh, "has_table", False) and sh.has_table:
            frames += [c.text_frame for r in sh.table.rows for c in r.cells]
        for fr in frames:
            for para in fr.paragraphs:
                for run in para.runs:
                    t = run.text
                    for a, b in pairs:
                        t = t.replace(a, b)
                    if t != run.text:
                        run.text = t
                        n += 1
                n += _dedupe_across_runs(para.runs, "부시 부시", len("부시 "))
    return n


def _dedupe_across_runs(runs, pattern: str, cut: int) -> int:
    """Delete the first ``cut`` characters of every ``pattern`` that spans run boundaries,
    character by character, so math runs keep their formatting."""

    n = 0
    while True:
        text = "".join(r.text for r in runs)
        at = text.find(pattern)
        if at < 0:
            return n
        pos, left = 0, cut
        for r in runs:
            t = r.text
            if left and pos + len(t) > at:
                s = max(at - pos, 0)
                take = min(left, len(t) - s)
                r.text = t[:s] + t[s + take :]
                left -= take
                at += 0
            pos += len(t)
            if not left:
                break
        n += 1


REFERENCES = (
    ("Geng et al., Tribol. Int. 133, 2019 §2.3 절차", "Geng et al., Tribol. Int., 2019, §2.3 절차"),
    ("Nishimura 2018:", "Nishimura et al., ICEC, 2018:"),
    ("Geng 2019:", "Geng et al., Tribol. Int., 2019:"),
    ("(Horn 1987, Umeyama 1991, Pan 2009)", "(Horn, J. Opt. Soc. Am. A, 1987; Umeyama, IEEE Trans. Pattern Anal. Mach. Intell., 1991; Pan et al., Meas. Sci. Technol., 2009)"),
    ("Nishimura 2018", "Nishimura et al., ICEC, 2018"),
    ("Geng 2019", "Geng et al., Tribol. Int., 2019"),
)


def fix_references(slide) -> int:
    n = 0
    for sh in shapes_of(slide):
        frames = []
        if sh.has_text_frame:
            frames.append(sh.text_frame)
        if getattr(sh, "has_table", False) and sh.has_table:
            frames += [c.text_frame for r in sh.table.rows for c in r.cells]
        for fr in frames:
            for para in fr.paragraphs:
                full = "".join(r.text for r in para.runs)
                for a, b in REFERENCES:
                    if a in full and para.runs:
                        # rewrite within the run that holds it, or collapse the paragraph's runs
                        hit = next((r for r in para.runs if a in r.text), None)
                        if hit is not None:
                            hit.text = hit.text.replace(a, b)
                        else:
                            para.runs[0].text = full.replace(a, b)
                            for r in para.runs[1:]:
                                r.text = ""
                        full = "".join(r.text for r in para.runs)
                        n += 1
    return n


def recolor_points(slide) -> int:
    n = 0
    for sh in shapes_of(slide):
        if sh.name in ("점 Ob",):
            sh.fill.solid()
            sh.fill.fore_color.rgb = POINT["Ob"]
            n += 1
    return n


# ---- slide 6 ----------------------------------------------------------------------------------


def slide6(slide) -> None:
    """Cylinder as a wall ring with its ports (old PPT p.2), and the point table with colours and
    reference bodies placed clear of the drawing."""

    from mochi.common.geometry import RotaryGeometry, discharge_window, suction_window

    g = RotaryGeometry.default()
    bore = by_name(slide, "실린더 보어")
    r_cyl = g.cylinder_radius_m * 1e3
    cx = bore.left + bore.width / 2
    cy = bore.top + bore.height / 2
    emu_per_mm = bore.width / (2 * r_cyl)
    wall = 4.0 * emu_per_mm
    ring = slide.shapes.add_shape(MSO_SHAPE.DONUT, int(cx - bore.width / 2 - wall), int(cy - bore.height / 2 - wall), int(bore.width + 2 * wall), int(bore.height + 2 * wall))
    ring.adjustments[0] = wall / (bore.width + 2 * wall)
    ring.fill.solid()
    ring.fill.fore_color.rgb = RGBColor(0x2F, 0x6D, 0xB5)
    ring.line.color.rgb = RGBColor(0x1B, 0x3F, 0x6E)
    ring.name = "실린더 벽"
    # behind the bore and everything drawn inside it
    tree = slide.shapes._spTree
    tree.remove(ring._element)
    tree.insert(tree.index(bore._element), ring._element)
    for win, name in ((suction_window(g), "흡입 포트 개구"), (discharge_window(g), "토출 포트 개구")):
        pts = []
        for a in np.linspace(win.start_rad, win.end_rad, 8):
            pts.append((r_cyl - 0.3, a))
        for a in np.linspace(win.end_rad, win.start_rad, 8):
            pts.append((r_cyl + 4.3, a))
        xy = [(cx + r * np.sin(a) * emu_per_mm, cy - r * np.cos(a) * emu_per_mm) for r, a in pts]
        ff = slide.shapes.build_freeform(int(xy[0][0]), int(xy[0][1]))
        ff.add_line_segments([(int(x), int(y)) for x, y in xy[1:]], close=True)
        port = ff.convert_to_shape()
        port.fill.solid()
        port.fill.fore_color.rgb = RGBColor(0xC8, 0xB9, 0x8C)
        port.line.color.rgb = RGBColor(0x7A, 0x6A, 0x3C)
        port.name = name
    log("6: 실린더를 벽 링(파랑) + 흡입·토출 포트 개구(황토)로 그림 — old PPT p.2 표현")
    for sh in shapes_of(slide):
        if sh.name.startswith("점 O"):
            key = sh.name.split()[1]
            if key in POINT:
                sh.fill.solid()
                sh.fill.fore_color.rgb = POINT[key]
    # point table: the user's rows, plus a colour column and the body each point belongs to
    old = by_name(slide, "표 95")
    rows_user = [[c.text_frame.text for c in r.cells] for r in old.table.rows]
    body = {"O": "하우징 $H$ (원점)", "Oj": "크랭크축 (핀)", "Ob": "롤러 $C$ (보어)", "Og": "롤러 $C$ (홈)", "Os": "부시 $B_S$", "Od": "부시 $B_D$"}
    sym = {"O": "$O$", "Oj": "$O_j$", "Ob": "$O_b$", "Og": "$O_g$", "Os": "$O_s$", "Od": "$O_d$"}
    keys = []
    for r in rows_user[1:]:
        k = r[0].replace(" ", "").replace("O", "O", 1)
        k = {"O": "O", "Oj": "Oj", "Ob": "Ob", "Og": "Og", "Os": "Os", "Od": "Od"}.get(k, k)
        keys.append((k, re.sub(r"\bO([jbgsd])\b", r"$O_\1$", r[1])))
    remove(old)
    rows = [[D.rich(""), D.rich(sym.get(k, k)), D.rich(desc), D.rich(body.get(k, "—"))] for k, desc in keys]
    tab = D._table(slide, 5.25, 5.6, [0.2, 0.4, 2.1, 0.95], rows, header=["색", "점", "정의", "기준 몸체"], size=7, row_h=0.165)
    tbl = next(s for s in slide.shapes if s.has_table and s.left == E(5.25))
    for i, (k, _) in enumerate(keys, start=1):
        cell = tbl.table.cell(i, 0)
        cell.fill.solid()
        cell.fill.fore_color.rgb = POINT.get(k, WHITE)
    tbl.name = "원점·기준점 표"
    for row in tbl.table.rows:
        row.height = E(0.15)
        for cell in row.cells:
            cell.margin_top = cell.margin_bottom = E(0.0)
            cell.margin_left = cell.margin_right = E(0.03)
            for p in cell.text_frame.paragraphs:
                for r in p.runs:
                    r.font.size = Pt(7)
                end = p._p.get_or_add_endParaRPr()
                end.set("sz", "700")
    tbl.top = E(5.55)
    del tab
    log("6: 점 정의 표(사용자 '표 95')에 색·기준 몸체 열 추가, 그림과 겹치지 않게 확대 그림 아래로 이동")


# ---- slide 7 ----------------------------------------------------------------------------------


def slide7(slide) -> None:
    for name in ("운동학 GIF", "몸체 기호 그림", "그림 설명", "GIF 범례", "점 제목", "그룹 37"):
        sh = next((s for s in slide.shapes if s.name == name), None)
        if sh is not None:
            remove(sh)
    w = 3.0
    D.picture(slide, FIGS / "v3_kin_overall" / "kin_overall.gif", 0.25, 1.3, h=w, name="GIF 전체")
    D.picture(slide, FIGS / "v3_kin_roller" / "kin_roller.gif", 3.3, 1.3, h=w, name="GIF 롤러 확대")
    D.picture(slide, FIGS / "v3_kin_bush" / "kin_bush.gif", 6.35, 1.3, h=w, name="GIF 부시 확대")
    D.caption(slide, 0.25, 4.32, 3.0, "(1) 전체 — 실린더·포트·롤러·크랭크 핀·부시·베인", size=10, color=BLACK)
    D.caption(slide, 3.3, 4.32, 3.0, "(2) 롤러 확대 — $O_b$ 의 편심 $e_j$, 간극 ×150", size=10, color=BLACK)
    D.caption(slide, 6.2, 4.32, 2.9, "(3) 부시–베인 확대 — $O_g$ 기준 편차·간극 ×40", size=10, color=BLACK)
    D.picture(slide, FIGS / "bodies" / "bodies_theta045_v3.png", 9.25, 1.3, w=3.85, name="몸체 기호 그림")
    # compact colour key: circle colour <-> point symbol (definitions are on slide 6)
    x = 0.3
    for key, sym in (("O", "$O$"), ("Oj", "$O_j$"), ("Ob", "$O_b$"), ("Og", "$O_g$"), ("Os", "$O_s$"), ("Od", "$O_d$")):
        dot = D.box_in(slide, x, 4.78, 0.16, 0.16, shape=MSO_SHAPE.OVAL, fill=POINT[key], line=None, name=f"점 색 {key}")
        del dot
        D.text_box_in(slide, x + 0.2, 4.7, 0.5, 0.3, [D.rich(sym)], size=12, color=BLACK, name=f"점 기호 {key}")
        x += 0.75
    D.text_box_in(slide, 4.85, 4.7, 4.3, 0.55, [D.rich("궤적: 푸른색 계열 선 (정의는 6페이지 표). 베인은 롤러·크랭크 핀 위에 그림"), D.rich("5°/프레임 × 72, 무한 반복, 생산 궤도 1800 rpm")], size=9, color=BLACK, name="GIF 범례")
    tab = by_name(slide, "Table 27")
    tab.left, tab.top = E(9.25), E(4.45)
    patch = by_name(slide, "패치 정의")
    patch.left, patch.top, patch.width = E(0.3), E(5.4), E(8.8)
    log("7: GIF 1개 → 3개(전체 / 롤러 확대 O_j–O_b / 부시–베인 확대 O_g–O_s–O_d), 점 색 모두 다르게, 베인을 롤러·크랭크 핀 위에, 점 설명 목록(그룹 37) → 색–기호 대응 한 줄")


# ---- slide 9 ----------------------------------------------------------------------------------


def slide9(slide) -> None:
    pic = by_name(slide, "Picture 4")
    pic.left, pic.top = E(0.3), E(1.35)
    ratio = pic.height / pic.width
    pic.width = E(4.75)
    pic.height = int(E(4.75) * ratio)
    D.picture(slide, FIGS / "v3_chambers" / "chambers.gif", 5.15, 1.35, w=4.6, name="챔버 위치 GIF")
    tab = by_name(slide, "Table 5")
    scale = E(3.2) / tab.width
    for col in tab.table.columns:
        col.width = int(col.width * scale)
    tab.left, tab.top, tab.width = E(9.9), E(1.45), E(3.2)
    tb = by_name(slide, "TextBox 6")
    tb.left, tb.top, tb.width = E(0.3), E(4.6), E(4.75)
    D.text_box_in(
        slide,
        5.15,
        3.85,
        4.6,
        0.75,
        [
            D.rich("왼쪽: 흡입실(연파랑)·압축(토출)실(연빨강), 크랭크각마다 롤러–실린더 접촉점에서 나뉜다."),
            D.rich("오른쪽 확대: 부시 면이 받는 압력 — 초록 = 리세스(부시 배면, 4.0 MPa), 파랑/빨강 = 자기 챔버압."),
        ],
        size=9,
        color=BLACK,
        name="챔버 GIF 범례",
    )
    log("9: 크랭크각별 흡입실·압축실·리세스 위치 GIF 추가 (색은 p_s / p_c 선도와 같은 계열), 기존 그림·표 크기 조정")


# ---- slide 12 ---------------------------------------------------------------------------------


def slide12(slide) -> None:
    D.text_box_in(slide, 0.3, 6.25, 12.7, 0.3, [D.rich("도입 배경(순수 유막 → 혼합 윤활)과 각 모델이 맡는 하중: 부록 A (3)")], size=11, color=BLACK, name="부록 참조")
    log("12: Hertz·G–T 도입 배경은 부록 A (3)으로, 본문은 참조 한 줄")


# ---- slides 16, 17 ----------------------------------------------------------------------------

DROP_16 = ("∇", "s*", "γj", "c, ψ", "r(s)", "d, C")


def slide16(slide) -> None:
    sh = by_name(slide, "Table 5")
    tbl = sh.table._tbl
    dropped = []
    for tr, row in list(zip(tbl.tr_lst, sh.table.rows))[1:]:
        key = row.cells[0].text_frame.text.strip()
        if any(key.startswith(d) or d in key for d in DROP_16):
            tbl.remove(tr)
            dropped.append(key)
    sh.height = sum(r.height for r in sh.table.rows)
    log(f"16: 수식 기호 정의 칸 삭제 ({', '.join(dropped)}) — 계산식은 17페이지에 전개")


def _headings(slide) -> dict:
    return {sh.name: sh.text_frame.paragraphs[0].text.strip() for sh in slide.shapes if sh.has_text_frame and sh.name.startswith(("BDF 단계", "실패 분기"))}


def slide17(slide) -> None:
    """Flowchart kept in its order; every symbol written out as arithmetic on past solutions."""

    heads = _headings(slide)
    keep = {"상태 배지", "요약 문장"}
    for sh in list(slide.shapes):
        if sh.is_placeholder or sh.name in keep:
            continue
        remove(sh)
    bodies = [
        "보관: 과거 해 $s_n$, $s_{n−1}$, …, $s_{n−k}$, 스텝 $\\Delta t$, 차수 $k$ (1–5)",
        "과거 해의 가중합으로 외삽 — 오른쪽 ①",
        "이력 상수항 $\\psi$ (오른쪽 ②), 척도 $w$ = atol + rtol·|$s^*$|",
        "$f$ = 운동방정식 1회 (챔버압 → 저널 → 유막 Reynolds → 접촉 → 시일 → 가속도) → 뉴턴 보정 ③",
        "$\\rho_N = ‖\\Delta s^{(q)}‖/‖\\Delta s^{(q−1)}‖$, $\\rho_N/(1 − \\rho_N)·‖\\Delta s‖$ < 3.2 × $10^{−3}$ 이면 수렴",
        "국소 오차 ④ ≤ 1 이면 통과",
        "$s_{n+1}$ 채택, 과거 해 목록 한 칸 밀기; $k$ + 1 스텝마다 차수·$\\Delta t$ 조정",
    ]
    x0, w, h, gap = 0.4, 6.9, 0.56, 0.13
    ys = [1.4 + k * (h + gap) for k in range(7)]
    for k in range(7):
        head = heads.get(f"BDF 단계 {k + 1}", f"{k + 1}.")
        D.card(slide, x0, ys[k], w, h, head, [bodies[k]], fill=WHITE, edge=BLACK, size=10, head_size=11, head_color=BLACK, anchor=D.MSO_ANCHOR.MIDDLE, name=f"BDF 단계 {k + 1}")
        if k:
            D.arrow(slide, (x0 + 0.6, ys[k] - gap + 0.01), (x0 + 0.6, ys[k] - 0.01), color=BLACK, width=1.25)
    loop_x = x0 + w + 0.2
    D.seg_in(slide, (x0 + w, ys[4] + h / 2), (loop_x, ys[4] + h / 2), line=BLACK, width=1.25, name="q 루프")
    D.seg_in(slide, (loop_x, ys[4] + h / 2), (loop_x, ys[3] + h / 2), line=BLACK, width=1.25, name="q 루프")
    D.arrow(slide, (loop_x, ys[3] + h / 2), (x0 + w + 0.02, ys[3] + h / 2), color=BLACK, width=1.25)
    D.text_box_in(slide, loop_x + 0.03, ys[3] + h / 2 + 0.03, 0.55, 0.45, [D.rich("미수렴"), D.rich("$q$ < 4")], size=8, color=BLACK, name="q 루프 설명")
    fails = [
        (4, heads.get("실패 분기 4", "5 실패"), "$J$ 가 옛것이면 $J(t_{n+1}, s^*)$ 재계산 → 4; 최신이면 $\\Delta t$ ← $\\Delta t$/2 → 2"),
        (5, heads.get("실패 분기 5", "6 실패"), "스텝 버림, $\\Delta t$ ← $\\Delta t$·max(0.2, $\\sigma_s E^{−1/(k+1)}$) → 2"),
    ]
    for row, head, body in fails:
        D.card(slide, 8.85, ys[row], 4.25, h + 0.06, head, [body], fill=WHITE, edge=BLACK, size=9, head_size=10, head_color=BLACK, anchor=D.MSO_ANCHOR.MIDDLE, name=f"실패 분기 {row}")
        D.arrow(slide, (loop_x + 0.02, ys[row] + h / 2 + 0.05), (8.83, ys[row] + h / 2 + 0.05), color=BLACK, width=1.25)
    # the expansions: what each symbol is, as arithmetic on s_n, s_{n-1}, ...
    D.text_box_in(slide, 8.15, 1.35, 4.95, 0.3, [D.rich("전개식 (계수는 scipy 1.18 그대로; $k$ = 1, 2 예)")], size=11, color=BLACK, name="전개식 머리")
    c = D
    eq_pred = [
        [("m", lambda: c.cat(c.u("① "), c.sup(c.v("s"), c.u("*")), c.u(" = 2"), c.sub(c.v("s"), c.v("n")), c.u(" − "), c.sub(c.v("s"), c.u("n−1")), c.u("   (k = 1)")))],
        [("m", lambda: c.cat(c.u("    "), c.sup(c.v("s"), c.u("*")), c.u(" = 3"), c.sub(c.v("s"), c.v("n")), c.u(" − 3"), c.sub(c.v("s"), c.u("n−1")), c.u(" + "), c.sub(c.v("s"), c.u("n−2")), c.u("   (k = 2)")))],
        [("m", lambda: c.cat(c.u("② "), c.v("ψ"), c.u(" = "), c.frac(c.cat(c.sub(c.v("s"), c.v("n")), c.u(" − "), c.sub(c.v("s"), c.u("n−1"))), c.u("1.185")), c.u("   (k = 1)")))],
        [("m", lambda: c.cat(c.u("    "), c.v("ψ"), c.u(" = "), c.frac(c.cat(c.u("2.5"), c.sub(c.v("s"), c.v("n")), c.u(" − 4"), c.sub(c.v("s"), c.u("n−1")), c.u(" + 1.5"), c.sub(c.v("s"), c.u("n−2"))), c.u("5/3")), c.u("   (k = 2)")))],
        [("m", lambda: c.cat(c.u("③ "), c.paren(c.cat(c.sub(c.v("α"), c.v("k")), c.v("I"), c.u(" − Δ"), c.v("t"), c.v("J"))), c.u("Δ"), c.sup(c.v("s"), c.u("(q)")), c.u(" = −"), c.sub(c.sub(c.v("α"), c.v("k")), c.u("")), c.paren(c.cat(c.sup(c.v("s"), c.u("(q)")), c.u(" − "), c.sup(c.v("s"), c.u("*")), c.u(" + "), c.v("ψ"))), c.u(" + Δ"), c.v("t"), c.v("f"), c.paren(c.cat(c.sub(c.v("t"), c.u("n+1")), c.u(", "), c.sup(c.v("s"), c.u("(q)"))))))],
        [("m", lambda: c.cat(c.u("④ "), c.v("E"), c.u(" = "), c.sub(c.paren(c.cat(c.sub(c.v("C"), c.v("k")), c.paren(c.cat(c.sub(c.v("s"), c.u("n+1")), c.u(" − "), c.sup(c.v("s"), c.u("*")))), c.u("/"), c.v("w")), "‖", "‖"), c.u("RMS")), c.u(",  "), c.sub(c.v("C"), c.u("1")), c.u(" = 0.315, "), c.sub(c.v("C"), c.u("2")), c.u(" = 1/6")))],
    ]
    D.equations(slide, 8.2, 1.7, 4.9, 2.3, eq_pred, size=11, name="전개식")
    D.text_box_in(
        slide,
        7.9,
        5.75,
        5.2,
        0.85,
        [
            D.rich("$\\alpha_k = (1 − \\kappa_k)\\gamma_k$, $\\gamma_k = 1 + 1/2 + … + 1/k$: $\\alpha_1$ = 1.185, $\\alpha_2$ = 5/3 (NDF 계수 $\\kappa$ = −0.185, −1/9)"),
            D.rich("$k$ = 1 을 모두 풀어 쓰면 1.185 ($s_{n+1} − 2s_n + s_{n−1}$) + ($s_n − s_{n−1}$) = $\\Delta t\\,f(t_{n+1}, s_{n+1})$ — κ = 0 이면 후방 오일러"),
        ],
        size=9,
        color=BLACK,
        name="계수 설명",
    )
    log("17: 순서 유지, 도형 흰색 채움·검은 테두리·검은 화살표; ∇·ψ·잔차·뉴턴 보정·오차를 과거 해 s_n, s_{n−1}, … 의 계산식으로 전개(오른쪽 ①–④, k = 1, 2); 'f 1회 평가' 상자는 4번 상자로 합침")


# ---- slide 22 ---------------------------------------------------------------------------------


def slide22(slide) -> None:
    for name in ("부시 위치 GIF", "네 간극 GIF", "그림 설명", "범례·실행 조건"):
        sh = by_name(slide, name)
        if sh is not None:
            remove(sh)
    f = FIGS / "v3_film22"
    D.picture(slide, f / "position" / "position.gif", 0.3, 1.3, h=4.35, name="부시 위치 GIF")
    spots = (
        ("curved_in", 4.6, 1.55, "흡입측 부시 $B_S$ 곡면 $h(\\beta)$"),
        ("flat_in", 8.85, 1.55, "흡입측 부시 $B_S$ 평면 $h(s)$"),
        ("curved_out", 4.6, 4.05, "토출측 부시 $B_D$ 곡면 $h(\\beta)$"),
        ("flat_out", 8.85, 4.05, "토출측 부시 $B_D$ 평면 $h(s)$"),
    )
    for name, x, y, cap in spots:
        D.picture(slide, f / name / f"{name}.gif", x, y, w=4.15, name=f"선도 GIF {name}")
        D.text_box_in(slide, x, y - 0.27, 4.15, 0.27, [D.rich(cap)], size=10, color=BLACK, align=PP_ALIGN.CENTER, name=f"선도 제목 {name}")
    D.text_box_in(
        slide,
        0.3,
        5.7,
        4.2,
        0.85,
        [
            D.rich("$O_g$ 실제 축척; $O_g$ 기준 부시 편차와 간극은 같은 배율 ×40 (부시가 베인·홈을 침범하지 않음). 빨강 선 = 부시가 롤러 홈(실링 랜드)에 접하는 구간. 베인은 실제 윤곽(아래 R1.5 라운드, 실린더 쪽 필렛)."),
        ],
        size=9,
        color=BLACK,
        name="위치 GIF 범례",
    )
    D.text_box_in(slide, 4.6, 6.4, 8.5, 0.22, [D.rich("$h$: results/data/cavitation/*.dat (1800 rpm, 생산 설정, physics f142e57a7df3), 젖은 구간만; $h$ < 0 = 침투. 5 GIF 동기, 5°/프레임 × 72")], size=8, color=BLACK, name="선도 출처")
    log("22: GIF 5개 — 부시 위치(토출측 부시–베인 겹침 해소: 편차·간극을 같은 배율로, 랜드 접선 빨강, 베인 하단 라운드·실린더 접합부) + 크랭크각별 h(β)·h(s) 4개 (.dat에서 읽음); h_min–θ 그림은 이 장에서 내림")


# ---- slide 27 ---------------------------------------------------------------------------------


def slide27(slide) -> None:
    old = by_name(slide, "Table 10")
    remove(old)
    rows = [
        ("$q_i$", "패치 $i$ 의 현재 영상 위치 (px → mm)"),
        ("$p_i$", "같은 패치의 몸체 좌표 위치 (기준 프레임에서 고정)"),
        ("$R$, $t$", "몸체의 회전·병진 = 구하려는 면내 자세 3자유도"),
        ("$w_i$", "패치 가중치 (ZNCC 상관값, 기각 패치는 0)"),
        ("$g(s, \\theta)$", "크랭크각 $\\theta$, 면 위치 $s$ 의 간극"),
        ("$g_0(s)$", "정지 상태 간극 형상 (CMM 또는 접촉 이벤트)"),
        ("$\\b{δ}(\\theta)$", "두 몸체의 상대 변위 (각 몸체의 $R$, $t$ 차)"),
        ("$\\b{n}(s)$", "면 $s$ 의 법선 (CAD)"),
        ("$C_{meas}$", "한 사이클 동안 $\\b{δ}·\\b{n}$ 의 최대 − 최소"),
    ]
    D._table(slide, 6.9, 1.45, [1.2, 4.9], [[D.rich(a), D.rich(b)] for a, b in rows], header=["항", "뜻"], size=9, row_h=0.24)
    t11 = by_name(slide, "Table 11")
    t11.top = E(3.95)
    for r in t11.table.rows:
        r.height = E(0.36)
    log("27: 오른쪽 '롤러 변위·부시 위치·자세' 표 → 왼쪽 두 식의 항 설명 표로 교체")


# ---- slide 28 ---------------------------------------------------------------------------------

NAMES_28 = {"T0": "정지", "T2": "기준", "T3": "회전수 변화", "T1, T4": "저속·토출압 변화"}


def slide28(slide) -> None:
    old = by_name(slide, "Table 4")
    rows = [[c.text_frame.text for c in r.cells] for r in old.table.rows]
    left, top, width = old.left, old.top, old.width
    remove(old)
    body = [[D.rich(f"{NAMES_28.get(r[0], r[0])} — {r[1]}"), D.rich(r[2]), D.rich(r[3])] for r in rows[1:]]
    D._table(slide, left / 914400, top / 914400, [3.3, 2.0, 3.25], body, header=rows[0][1:], size=10, row_h=0.36)
    tb = by_name(slide, "TextBox 5")
    tb.width = E(5.55)
    D.picture(slide, OLD / "p60_plate.png", 6.1, 4.5, h=1.55, name="거리 측정 시편")
    D.text_box_in(slide, 6.0, 6.1, 3.0, 0.4, [D.rich("거리 측정 시편: Edmund #62951 도트 판 (old PPT p.60)")], size=8, color=BLACK, name="시편 설명")
    log("28: ID 열 삭제, 조건을 이름(정지 / 기준 / 회전수 변화 / 저속·토출압 변화)으로; old PPT p.60 거리 측정 시편 사진 추가")


# ---- slides 29–31 -----------------------------------------------------------------------------


def _fmt_err(c_true: float, c_err: float) -> str:
    return f"{c_true + c_err:.2f} µm (오차 {c_err:+.2f} µm, {100 * c_err / c_true:+.1f} %)"


def slide29(slide) -> None:
    pic = by_name(slide, "합성 영상")
    x, y, hgt = pic.left / 914400, pic.top / 914400, pic.height / 914400
    remove(pic)
    D.picture(slide, BENCH / "expected_view_uniform_090.png", x, y, h=hgt, name="합성 영상")
    cap = by_name(slide, "그림 설명")
    cap.text_frame.paragraphs[0].runs[0].text = "합성 영상 θ = 90°: 부시·롤러·베인 밝기 동일, 경계 비가시 (21.6 µm/px, PSF σ 1 px, 노이즈, 8-bit)"
    for r in cap.text_frame.paragraphs[0].runs[1:]:
        r.text = ""
    old = by_name(slide, "Table 16")
    remove(old)
    a, b = bench("baseline"), bench("baseline_uniform")
    ra, rb = np.array(a["dof_rms"]), np.array(b["dof_rms"])
    ga, gb = a["gap_rms_um"], b["gap_rms_um"]
    cu = bench("contact_uniform")

    def two(fa, fb):
        return [D.rich(fa), D.rich(fb)]

    rows = [
        [D.rich("롤러 $e_{jx}$, $e_{jy}$ (µm)")] + two(f"{ra[0] * 1e3:.2f}, {ra[1] * 1e3:.2f}", f"{rb[0] * 1e3:.2f}, {rb[1] * 1e3:.2f}"),
        [D.rich("롤러 $\\delta\\varphi_r$ (µrad)")] + two(f"{ra[2] * 1e6:.0f}", f"{rb[2] * 1e6:.0f}"),
        [D.rich("$B_S$ $x_s$, $y_s$ (µm) / $\\varphi_s$ (µrad)")] + two(f"{ra[3] * 1e3:.2f}, {ra[4] * 1e3:.2f} / {ra[5] * 1e6:.0f}", f"{rb[3] * 1e3:.2f}, {rb[4] * 1e3:.2f} / {rb[5] * 1e6:.0f}"),
        [D.rich("$B_D$ $x_d$, $y_d$ (µm) / $\\varphi_d$ (µrad)")] + two(f"{ra[6] * 1e3:.2f}, {ra[7] * 1e3:.2f} / {ra[8] * 1e6:.0f}", f"{rb[6] * 1e3:.2f}, {rb[7] * 1e3:.2f} / {rb[8] * 1e6:.0f}"),
        [D.rich("곡면 간극 흡입 / 토출 (µm)")] + two(f"{ga['in_curved_um']:.2f} / {ga['out_curved_um']:.2f}", f"{gb['in_curved_um']:.2f} / {gb['out_curved_um']:.2f}"),
        [D.rich("평면 간극 흡입 / 토출 (µm)")] + two(f"{ga['in_flat_um']:.2f} / {ga['out_flat_um']:.2f}", f"{gb['in_flat_um']:.2f} / {gb['out_flat_um']:.2f}"),
        [D.rich("스케일 (궤도 반경)")] + two(f"{100 * (a['scale_orbit'] / a['scale_true'] - 1):+.3f} %", f"{100 * (b['scale_orbit'] / b['scale_true'] - 1):+.3f} %"),
        [D.rich("부시 폭 에지 보정")] + two("가능 (중앙값 −0.10 %)", "에지 대비 없음 → 쓰지 않음"),
    ]
    if cu:
        rows.append([D.rich("$C_{true}$ 20 µm 접촉 왕복")] + two(_fmt_err(20.0, bench("sweep_clearance")["20.0"]["c_err"]), _fmt_err(20.0, cu["20.0"]["c_err"])))
        rows.append([D.rich("$C_{true}$ 10 µm 접촉 왕복")] + two(_fmt_err(10.0, bench("sweep_clearance")["10.0"]["c_err"]), _fmt_err(10.0, cu["10.0"]["c_err"])))
    rows.append([D.rich("분할 IoU (최소)")] + two(f"{min(v for d in a['iou'].values() for v in d.values() if v == v):.3f}", f"{min(v for d in b['iou'].values() for v in d.values() if v == v):.3f}"))
    D._table(slide, 7.75, 1.35, [2.2, 1.6, 1.6], rows, header=["RMS 오차 (72장, 5°)", "밝기 차 있음", "밝기 동일"], size=8, row_h=0.3)
    note = by_name(slide, "근거")
    note.text_frame.paragraphs[0].runs[0].text = note.text_frame.text + "  분할 IoU 의 뜻: 부록 E (1)."
    for r in note.text_frame.paragraphs[0].runs[1:]:
        r.text = ""
    log("29: 합성 영상을 '세 몸체 밝기 동일·경계 비가시' 조건으로 다시 만들고 그 영상의 측정 오차를 오른쪽 표에 (기존 조건과 나란히); IoU 설명은 부록 E (1)")


def slide30(slide) -> None:
    tb = by_name(slide, "TextBox 11")
    cl, kc, bc, ns = bench("sweep_clearance"), bench("k_cycles"), bench("bias_curves"), bench("noise_sigma")
    lines = []
    lines.append("측정 하한 ($K$ = 1, 한 사이클 단발): " + "; ".join(f"$C_{{true}}$ {float(k):g} µm → {_fmt_err(float(k), v['c_err'])}" for k, v in cl.items() if not k.startswith("_")))
    lines.append("위상평균 ($K$ = 평균에 쓴 사이클 수): " + ", ".join(f"$K$ = {k} → 산포 {v['c_err_sd']:.2f} µm" for k, v in kc.items() if not k.startswith("_") and v["c_err_sd"] > 0) + " — 정의·해석: 부록 E (1)")
    lines.append("바이어스 최대 (PSF σ 0.5 / 1 / 2 / 3 px): " + " / ".join(f"{max(abs(x) for x in r['err_px']) * 21.6:.2f} µm ({max(abs(x) for x in r['err_px']):.3f} px)" for p, r in bc.items() if not p.startswith("_")) + " — PSF·δ 가 뜻하는 촬영 상황: 부록 E (1)")
    lines.append("정지 노이즈 바닥 (노출 15 / 55 / 90 % 풀웰): $x_s$ σ " + " / ".join(f"{v['sigma_um'][0]:.2f}" for k, v in ns.items() if not k.startswith("_")) + " µm")
    x, y, w, h = tb.left / 914400, tb.top / 914400, tb.width / 914400, tb.height / 914400
    remove(tb)
    D.prose(slide, x, y, w, h, [("b", t) for t in lines], size=11)
    log("30: 오차를 실제 치수 + 괄호 % 로; K 정의·PSF·δ 가정은 부록 E (1) 참조")


def slide31(slide) -> None:
    old = by_name(slide, "Table 5")
    remove(old)
    sw = {n: bench(n) for n in ("sweep_psf", "sweep_glare", "sweep_patch_size", "sweep_clearance", "sweep_scale", "sweep_patch_count", "sweep_contrast", "sweep_lay", "sweep_shading")}
    oil, roi = bench("oil_detection"), bench("roi_height")
    rows = [
        ("초점·번짐 PSF σ 3 px", "렌즈 초점이 어긋나거나 관측창·유막에서 번질 때", _fmt_err(20.0, sw["sweep_psf"]["3.0"]["c_err"])),
        ("글레어 창 면적 60 %", "조명 반사로 영상 절반 이상이 포화", _fmt_err(20.0, sw["sweep_glare"]["0.6"]["c_err"])),
        ("유막 무늬가 부시 패치 6개 중 3개", "부시 위 기름 막의 간섭 무늬가 넓게 덮을 때", f"오차 {oil['3']['c_err']:+.2f} µm, 오염 패치 검출 {oil['3']['detected']:.0%}"),
        ("패치 128 px", "추적 창이 부시 폭 4 mm 보다 클 때", "부시에 패치가 들어가지 않아 측정 불가"),
        ("ROI 640 행 이하", "fps 를 올려 센서 세로 읽기 영역을 줄일 때", f"부시 패치 {roi['640']['min_patches']['BS']}개 (< 3), 폭 보정 성공 {roi['640']['calib_ok_frac']:.0%}"),
        ("작은 간극 $C_{true}$ ≤ 3 µm", "측정하려는 간극 자체가 작을 때", _fmt_err(3.0, sw["sweep_clearance"]["3.0"]["c_err"])),
    ]
    D._table(slide, 0.3, 1.35, [3.0, 4.6, 5.15], [[D.rich(a), D.rich(b), D.rich(c)] for a, b, c in rows], header=["가장 민감한 조건", "촬영에서의 뜻", "결과 (참값 20 µm 기준 측정값)"], size=10, row_h=0.42)
    others = []
    for n in ("sweep_scale", "sweep_patch_count", "sweep_contrast", "sweep_lay", "sweep_shading"):
        others += [v["c_err"] for k, v in sw[n].items() if not k.startswith("_")]
    others += [sw["sweep_psf"][k]["c_err"] for k in ("0.5", "1.0", "2.0")]
    others += [sw["sweep_glare"][k]["c_err"] for k in ("0.0", "0.1", "0.3")]
    m = max(abs(x) for x in others)
    D.text_box_in(slide, 0.3, 4.55, 12.7, 0.6, [D.rich(f"그 밖의 조건 — 스케일 13–21.6 µm/px, 패치 수 3–8, 텍스처 대비·결 방향, 셰이딩, PSF σ ≤ 2 px, 글레어 ≤ 30 %, 노출 30 µs, 회전 10° — 은 모두 ±{m:.2f} µm (±{100 * m / 20:.1f} %) 이내. 검사한 조건 전체와 각 입력의 뜻: 부록 E (2), fps–ROI 상충: 부록 E (3).")], size=11, color=BLACK, name="나머지 조건")
    log("31: 본문은 가장 민감한 촬영 조건 6개만 (실제 치수 + %), 전체 조건 목록·의미는 부록 E (2)")


# ---- appendices -------------------------------------------------------------------------------


def appendix_contact(prs, layout):
    s = D.new_slide(prs, layout, "부록 A. 이론 모델 상세식 (3)", "접촉 모델 도입 배경 — 순수 유막에서 혼합 윤활로 (old PPT p.19–20 요약)", source="출처: old_ppt p.19–20; docs/bush_contact_necessity_2026-09.md; contact.py")
    D.picture(s, OLD / "p19_fig.png", 0.3, 1.35, w=6.2, name="old p19 그림")
    D.caption(s, 0.3, 3.55, 6.2, "old PPT p.19: 롤러 모멘트 → 홈 이동 → 토출측 부시가 밀려 접촉 (θ = 126°)", size=9, color=BLACK)
    D.picture(s, OLD / "p20_fig.png", 0.3, 3.9, h=2.35, name="old p20 그림")
    D.caption(s, 3.2, 5.6, 3.3, "old PPT p.20: 접촉 압력이 만드는 마찰·모멘트", size=9, color=BLACK)
    D.prose(
        s,
        6.75,
        1.35,
        6.35,
        5.0,
        [
            ("h", "왜 순수 유막으로는 안 되나"),
            ("b", "토출압과 흡입압의 차로 롤러에 모멘트가 걸리고, 접촉이 일어나는 크랭크각에서 롤러 홈이 토출측으로 이동한다."),
            ("b", "그 구간(old 모델 θ 12–226°, 현재 모델 24–178°)에서 토출측 부시는 크랭크실 압력 4.0 MPa 에 밀리고, 유막 압력만으로는 막지 못해 곡면이 홈에 닿는다 → 유막 외 하중 부담이 필요하다."),
            ("b", "접촉 압력은 유막과 하중을 나눠 지면서 부시 표면에 마찰력·모멘트를 더한다 (Patel et al., Tribol. Ind., 2022)."),
            ("h", "각 모델이 맡는 것"),
            ("b", "Greenwood–Tripp 돌기 접촉 (Greenwood and Tripp, Proc. Inst. Mech. Eng., 1970): 부시 곡면·평면, 막 두께 비 $\\Lambda = h/\\sigma$ < 4 에서 돌기 압력 $p_{asp} = KE′(σ/β_a)^{1/2}F_{5/2}(\\Lambda)$ — 유막과 같은 절점에서 하중·마찰·모멘트."),
            ("b", "Hertz(Palmgren) 선접촉: 롤러–실린더 시일 (유막 없음) — 침투량에서 법선력 $N_c$, 쿨롱 마찰 $\\mu N_c$ 와 모멘트. 롤러의 반경 방향 위치를 잡는다."),
            ("b", "현재 모델에서 접촉은 토출측 곡면에서만 실제로 생긴다 (최소 분리 −0.25 µm, 22페이지)."),
        ],
        size=11,
    )
    return s


def appendix_ndf(prs, layout):
    s = D.new_slide(prs, layout, "부록 A. 이론 모델 상세식 (4)", "왜 NDF 인가 — 강성 ODE, 정확도·안정성 맞교환 (old PPT p.3 + scipy BDF)", source="출처: old_ppt p.3; scipy 1.18 integrate/_ivp/bdf.py (kappa, error_const); dynamics.py:1885 주석; Shampine and Reichelt 1997 표")
    D.prose(
        s,
        0.3,
        1.35,
        6.5,
        3.0,
        [
            ("h", "강성 (stiff ODE)"),
            ("b", "지배식에 간극의 역수 고차항($h^{−3}$)이 있고, 0°·180° 에서 부시·롤러 상하 속도가, 90°·180° 에서 롤러 회전 속도가 반전된다 (old PPT p.3; Liu et al., Tribol. Int., 2021 은 5자유도 문제를 후방차분으로 풂)."),
            ("b", "코드에서: 스퀴즈 유막이 부시 속도 모드를 과감쇠시켜 시간상수 약 $3×10^{−8}$ s (1회전 33 ms) → 양해법이면 스텝 < $10^{−8}$ s. BDF 는 이 모드에 안정."),
            ("h", "NDF (Klopfenstein, RCA Rev., 1971; Shampine and Reichelt, SIAM J. Sci. Comput., 1997)"),
            ("b", "BDF 식에 $−\\kappa_k\\gamma_k(s_{n+1} − s^*_{n+1})$ 항을 더해 국소 오차 상수를 줄인 것. 같은 정확도에서 스텝을 최대 26 % 키운다."),
        ],
        size=11,
    )
    c = D
    D.equations(
        s,
        0.5,
        4.45,
        6.3,
        0.6,
        [[("m", lambda: c.cat(c.nary("∑", c.cat(c.frac(c.u("1"), c.v("j")), c.sup(c.u("∇"), c.v("j")), c.sub(c.v("s"), c.u("n+1"))), c.cat(c.v("j"), c.u("=1")), c.v("k")), c.u(" − Δ"), c.v("t"), c.v("f"), c.paren(c.cat(c.sub(c.v("t"), c.u("n+1")), c.u(", "), c.sub(c.v("s"), c.u("n+1")))), c.u(" − "), c.sub(c.v("κ"), c.v("k")), c.sub(c.v("γ"), c.v("k")), c.paren(c.cat(c.sub(c.v("s"), c.u("n+1")), c.u(" − "), c.sup(c.sub(c.v("s"), c.u("n+1")), c.u("*")))), c.u(" = 0")))]],
        size=13,
        name="NDF 식",
    )
    rows = [
        ("1", "−0.185", "0.500", "0.315", "90°", "90°", "26 %"),
        ("2", "−1/9", "0.333", "0.167", "90°", "90°", "26 %"),
        ("3", "−0.0823", "0.250", "0.099", "86°", "80°", "26 %"),
        ("4", "−0.0415", "0.200", "0.114", "73°", "66°", "12 %"),
        ("5", "0", "0.167", "0.167", "51°", "51°", "0 %"),
    ]
    D._table(s, 7.0, 1.4, [0.55, 0.85, 1.0, 0.9, 0.85, 0.85, 1.1], [[D.rich(x) for x in r] for r in rows], header=["차수", "κ", "오차 상수 BDF", "오차 상수 NDF", "안정각 BDF", "안정각 NDF", "스텝 증가"], size=10, row_h=0.36)
    D.prose(
        s,
        7.0,
        3.75,
        6.1,
        2.5,
        [
            ("h", "이 문제에 맞는 이유"),
            ("b", "강성 모드가 과감쇠(음의 실수 고유값)라 안정각이 80°·66° 로 줄어도 안정 영역 안에 있다 → NDF 의 정확도 이득을 손실 없이 얻는다."),
            ("b", "실제 실행은 차수 1–3 (안정각 손실이 없는 1–2차가 대부분)."),
            ("b", "오차 상수·κ 는 scipy 코드값, 안정각·스텝 증가는 Shampine and Reichelt (1997) 표."),
        ],
        size=11,
    )
    return s


def appendix_bench_terms(prs, layout):
    s = D.new_slide(prs, layout, "부록 E. 합성 벤치 상세 (1)", "지표와 표기 — K, 오차 표기, PSF, 서브픽셀 위상 δ, 분할 IoU", source="출처: bench/evaluate.py, results/bench/report.md")
    kc = bench("k_cycles")
    ks = ", ".join(f"$K$ = {k}: {v['c_err_sd']:.2f} µm" for k, v in kc.items() if not k.startswith("_") and v["c_err_sd"] > 0)
    D.prose(
        s,
        0.3,
        1.35,
        12.75,
        5.0,
        [
            ("h", "$K$ — 위상평균에 쓰는 사이클 수"),
            ("b", "같은 크랭크각(같은 위상)의 영상을 $K$ 사이클 모아 평균한다. $K$ = 1 은 한 사이클 단발 측정."),
            ("b", f"랜덤 오차(노이즈)는 약 $K^{{−1/2}}$ 로 줄고 ({ks}, $C_{{true}}$ = 10 µm), 바이어스(계통 오차)는 줄지 않아 바닥으로 남는다. 1800 rpm 이면 1 초에 30 사이클 → $K$ = 30 은 1 초 촬영."),
            ("h", "오차 표기"),
            ("b", "측정값 (오차 = 측정 − 참값, % = 오차 / 참값). 예: $C_{true}$ = 1 µm → 측정 1.47 µm (오차 +0.47 µm, +46.5 %)."),
            ("h", "PSF σ — 번짐 폭"),
            ("b", "점 하나가 영상에서 퍼지는 폭을 가우시안 σ (px) 로 둔 것: 렌즈 수차·초점 어긋남·관측창(석영) 두께와 기울기·유막 굴절이 합쳐진 번짐. σ 0.5 px = 초점이 잘 맞은 영상, 2–3 px = 흐린 영상."),
            ("h", "δ — 서브픽셀 위상 스윕"),
            ("b", "부시를 참값으로 0.05 px 씩 0 → 1 px 옮기며 (21 단계) '측정 변위 − 참값' 을 본 것. 촬영 중 몸체가 픽셀 격자에 대해 임의 위치에 놓이는 상황이며, 보간 때문에 위상에 따라 주기적으로 생기는 오차(pixel locking)를 잰다. 노이즈는 끄고 잼."),
            ("h", "분할 IoU — 몸체 마스크 일치도"),
            ("b", "IoU = |추정 마스크 ∩ 참 마스크| / |추정 마스크 ∪ 참 마스크|, 몸체마다. 1 이면 완전 일치; 경계가 몇 px 어긋나면 그 띠 면적만큼 줄어든다. 패치는 이 마스크 안에서만 고르므로, IoU 가 낮으면 경계 근처 패치가 이웃 몸체의 텍스처를 섞어 잘못된 몸체에 배정될 수 있다 → 패치를 경계에서 한 패치 이상 띄운다. 벤치: 0.957 (하우징, 창 가장자리) – 1.000."),
        ],
        size=11,
    )
    return s


def appendix_bench_conditions(prs, layout):
    s = D.new_slide(prs, layout, "부록 E. 합성 벤치 상세 (2)", "검사한 촬영 조건과 그 뜻 — $C_{true}$ 20 µm 접촉 왕복, 한 번에 한 변수", source="출처: results/bench/summary.csv, report.md; results/data/bench/*.dat")
    spec = (
        ("sweep_scale", "스케일 (µm/px)", "렌즈 배율 — 한 픽셀이 덮는 길이"),
        ("sweep_psf", "PSF σ (px)", "초점·창·유막에 의한 번짐 폭"),
        ("sweep_patch_size", "패치 크기 (px)", "추적에 쓰는 영상 창의 한 변"),
        ("sweep_patch_count", "몸체당 패치 수", "한 몸체 자세를 잡는 창 개수"),
        ("sweep_contrast", "텍스처 대비", "가공 자국 밝기 변화 / 평균 밝기"),
        ("sweep_lay", "부시 결 방향 분산 (°)", "가공 자국 방향이 한쪽으로 몰린 정도"),
        ("sweep_shading", "셰이딩 세기", "창 안 조명 밝기 기울기 (끝–끝)"),
        ("sweep_glare", "글레어 면적 비율", "반사로 포화된 창 면적"),
        ("sweep_clearance", "$C_{true}$ (µm)", "측정하려는 간극 자체의 크기"),
    )
    rows = []
    for name, label, meaning in spec:
        r = bench(name)
        c_true = None
        vals = []
        for k, v in r.items():
            if k.startswith("_"):
                continue
            c_true = v["c_true"]
            vals.append(f"{k}: {v['c_err']:+.2f} µm ({100 * v['c_err'] / c_true:+.1f} %)")
        rows.append([D.rich(label), D.rich(meaning), D.rich(", ".join(vals))])
    oil, blur, rot, roi = bench("oil_detection"), bench("motion_blur"), bench("rotation"), bench("roi_height")
    rows.append([D.rich("유막 무늬 오염"), D.rich("부시 위 기름 막의 간섭 무늬 (몸체와 같이 안 움직임)"), D.rich(", ".join(f"{k}개: 오차 {v['c_err']:+.2f} µm, 검출 {v['detected']:.0%}" if v["detected"] == v["detected"] else f"{k}개: 오차 {v['c_err']:+.2f} µm" for k, v in oil.items() if not k.startswith("_")))])
    rows.append([D.rich("모션 블러 (노출 µs)"), D.rich("노출 시간 동안 몸체가 움직인 만큼 번짐"), D.rich(", ".join(f"{k}: $x_s$ RMS {v['rms_um'][2]:.2f} µm" for k, v in blur.items() if not k.startswith("_")))])
    rows.append([D.rich("회전량 (°)"), D.rich("기준 프레임 대비 몸체 회전 (재앵커 필요성)"), D.rich(", ".join(f"{k}: {v['xy_rms_um']:.2f} µm" for k, v in rot.items() if not k.startswith("_")))])
    rows.append([D.rich("ROI 높이 (행)"), D.rich("fps 를 올리면 센서 세로 읽기 행이 줄어듦 (부록 E (3))"), D.rich(", ".join(f"{k}: 부시 패치 {v['min_patches']['BS']}" for k, v in roi.items() if not k.startswith("_")))])
    D._table(s, 0.3, 1.35, [2.1, 3.6, 7.05], rows, header=["입력 조건", "촬영에서의 뜻", "결과 (측정 오차)"], size=9, row_h=0.36)
    return s


# ---- change log, cover -------------------------------------------------------------------------


def add_history_row(slide) -> None:
    import copy

    sh = next(s for s in slide.shapes if s.has_table)
    tbl = sh.table._tbl
    new = copy.deepcopy(tbl.tr_lst[-1])
    tbl.append(new)
    row = sh.table.rows[len(sh.table.rows) - 1]
    texts = ("v1.9", "2026-10-06", "공통 (글씨·도형 색, 용어, 참고문헌), 3장 (형상·기준점·챔버 GIF), 4장 (시간 차분, 네 간극 GIF 5개), 5장 (조건표, 합성 벤치 정리), 부록 A (3)(4)·E 신설", "DRAFT_REVIEW_v3 반영 (사용자 수정본 위에 해당 부분만): 실린더 벽·포트, 점 색 전부 구분, 운동 GIF 3개, 챔버·리세스 GIF, h(β)·h(s) 선도 GIF, BDF 전개식, 밝기 동일 합성 영상, 접촉·NDF·벤치 부록")
    for cell, text in zip(row.cells, texts, strict=True):
        p = cell.text_frame.paragraphs[0]
        for r in p.runs[1:]:
            r.text = ""
        if p.runs:
            p.runs[0].text = text
    sh.height = sum(r.height for r in sh.table.rows)


def main() -> int:
    prs = Presentation(str(SRC))
    layout = next(lay for lay in prs.slide_layouts if lay.name == "Title Subtitle Content")
    slides = list(prs.slides)
    by_title = {}
    for k, s in enumerate(slides, 1):
        by_title.setdefault(k, s)
    S = {k: s for k, s in enumerate(slides, 1)}
    FLOW_SLIDES.update({17, 25, 27, 29})
    # page edits (user's page numbers)
    slide6(S[6])
    slide7(S[7])
    slide9(S[9])
    slide12(S[12])
    slide16(S[16])
    slide17(S[17])
    slide22(S[22])
    slide27(S[27])
    slide28(S[28])
    slide29(S[29])
    slide30(S[30])
    slide31(S[31])
    # appendices: contact + NDF after appendix A (2); bench terms + conditions + (moved) fps slide after D
    a3 = appendix_contact(prs, layout)
    a4 = appendix_ndf(prs, layout)
    e1 = appendix_bench_terms(prs, layout)
    e2 = appendix_bench_conditions(prs, layout)
    fps = S[32]
    for sh in fps.placeholders:
        if sh.placeholder_format.idx == 0:
            p = sh.text_frame.paragraphs[0]
            p.runs[0].text = "부록 E. 합성 벤치 상세 (3) 촬영 속도와 시야"
            for r in p.runs[1:]:
                r.text = ""
    log("32 → 부록 E (3) 으로 이동 (본문에서 삭제, 31페이지에서 참조)")
    log("부록 신설: A (3) 접촉 모델 도입 배경 (old p.19–20), A (4) 왜 NDF 인가 (old p.3 + scipy), E (1) K·오차 표기·PSF·δ·IoU, E (2) 검사한 촬영 조건과 뜻")
    order = [s for s in slides if s is not fps]
    i_a2 = next(i for i, s in enumerate(order) if title_of(s).startswith("부록 A. 이론 모델 상세식 (2)"))
    order[i_a2 + 1 : i_a2 + 1] = [a3, a4]
    i_d = next(i for i, s in enumerate(order) if title_of(s).startswith("부록 D."))
    order[i_d + 1 : i_d + 1] = [e1, e2, fps]
    for k, s in enumerate(order):
        D.move_slide(prs, s, k)
    # common rules on every content slide (cover and contents are the user's own)
    terms = refs = pts = 0
    for k, s in enumerate(order, 1):
        if k <= 2:
            continue
        terms += replace_terms(s)
        refs += fix_references(s)
        pts += recolor_points(s)
        style_boxes(s, flow=(s in (S[17], S[25], S[27], S[29])) or s in (a3, a4, e1, e2))
        style_text_black(s)
        D.white_titles(s)
        D.fix_glyphs(s)
    log(f"공통: 본문 글씨 검은색, 글 상자 도형 흰색 채움·검은 테두리, 플로차트 화살표 검은색 (제목 띠·상태 배지 제외); 용어 {terms}곳 (부시 부시 → 부시, 남은 로터 → 롤러); 참고문헌 {refs}곳 형식 통일; 점 O_b 색 {pts}곳")
    add_history_row(next(s for s in order if title_of(s) == "변경 이력"))
    cover = order[0]
    v = by_name(cover, "버전·날짜·단계")
    if v is not None:
        p = v.text_frame.paragraphs[0]
        p.runs[0].text = "v1.9 · 2026-10-06 · 현 단계: 5장 가시화 시험 방법론 구축 (본 시험 전)"
        for r in p.runs[1:]:
            r.text = ""
    if D.PENDING:
        return 2  # MathType conversion needed; caller converts and re-runs
    try:
        prs.save(str(OUT))
        out = OUT
    except PermissionError:
        out = OUT.with_name("resulting_file_v1.9.pptx")
        prs.save(str(out))
    print(f"wrote {out}")
    (ROOT / "docs" / "decks" / "swing_bush_work" / "v3_changes.txt").write_text("\n".join(CHANGES), encoding="utf-8")
    for c in CHANGES:
        print(" -", c)
    return 0


if __name__ == "__main__":
    code = main()
    if code == 2:
        print(f"converting {len(set(D.PENDING))} equations to MathType ...")
        mathtype_ole.convert_pending(D.PENDING)
        D.PENDING.clear()
        CHANGES.clear()
        code = main()
    raise SystemExit(code)
