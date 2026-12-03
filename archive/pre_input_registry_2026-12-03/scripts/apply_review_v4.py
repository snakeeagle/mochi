"""Apply docs/DRAFT_REVIEW_v4.md to the user's deck **in place**.

Same contract as apply_review_v3.py (memory: deck-user-edits-preserved): start from the user's
Ver 4 file as saved on 2026-10-06 (``swing_bush_work/baseline/resulting_file_user_ver4_2026-10-06
.pptx``), touch only what DRAFT_REVIEW_v4 names, write ``docs/decks/resulting_file.pptx``.
Re-running starts from the same file.

Usage::

    PYTHONPATH=src python scripts/apply_review_v4.py
"""

# Slide text is Korean prose kept one sentence per string so it reads as it will on the slide.
# ruff: noqa: E501

from __future__ import annotations

import copy
import json
import re
import sys
from pathlib import Path

import numpy as np
from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.text import PP_ALIGN
from pptx.util import Pt

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT))

import apply_review_v3 as V3  # noqa: E402
import make_swing_bush_deck as D  # noqa: E402
import mathtype_ole  # noqa: E402

SRC = ROOT / "docs" / "decks" / "swing_bush_work" / "baseline" / "resulting_file_user_ver4_2026-10-06.pptx"
OUT = ROOT / "docs" / "decks" / "resulting_file.pptx"
FIGS = V3.FIGS
OLD_HI = Path(r"C:\Users\user\AppData\Local\Temp\claude\C--Users-user-Desktop-mochi-main\d3c8221b-0f3a-4c99-8e8d-0acc4ded9d09\scratchpad\oldhi")
ASSET = ROOT / "docs" / "decks" / "swing_bush_work" / "assets" / "old_ppt"
BENCH = V3.BENCH
BLACK, WHITE = V3.BLACK, V3.WHITE
E, by_name, shapes_of, title_of = V3.E, V3.by_name, V3.shapes_of, V3.title_of
MC = "{http://schemas.openxmlformats.org/markup-compatibility/2006}"


def _outer(el):
    """A shape PowerPoint saved inside mc:AlternateContent (OLE equations) must go with its
    wrapper, or the mc:Fallback preview picture stays on the slide under the new one."""

    par = el.getparent()
    if par is not None and par.tag == MC + "Choice":
        return par.getparent()
    return el


def _drop_vml(shape) -> None:
    """An OLE object PowerPoint saved also has a legacy VML twin (vmlDrawing, same spid) carrying
    its preview; left behind, PowerPoint still draws it under whatever replaces the object."""

    spids = [o.get("spid") for o in shape._element.iter("{http://schemas.openxmlformats.org/presentationml/2006/main}oleObj") if o.get("spid")]
    if not spids:
        return
    part = shape.part
    for rel in part.rels.values():
        if rel.reltype.endswith("/vmlDrawing"):
            vml = rel.target_part
            text = vml.blob.decode("utf-8")
            for sp in spids:
                text = re.sub(r'<v:shape id="' + re.escape(sp) + r'".*?</v:shape>', "", text, flags=re.S)
            vml._blob = text.encode("utf-8")


def remove(shape) -> None:
    _drop_vml(shape)
    el = _outer(shape._element)
    el.getparent().remove(el)


def replace_picture(slide, old, path, name):
    """Swap a picture for another at the same place and the same z-order."""

    x, y, h = old.left / 914400, old.top / 914400, old.height / 914400
    tree = slide.shapes._spTree
    el = _outer(old._element)
    idx = list(tree).index(el)
    tree.remove(el)
    new = D.picture(slide, path, x, y, h=h, name=name)
    tree.remove(new._element)
    tree.insert(idx, new._element)
    return new

#: DRAFT_REVIEW_v4: colours that cannot be confused (O_g gold and O_d orange were too close);
#: suction blue / discharge red as in the chamber figure
POINT = {
    "O": RGBColor(0x00, 0x00, 0x00),
    "Oj": RGBColor(0x2E, 0x9E, 0x44),
    "Ob": RGBColor(0xD8, 0x1B, 0x60),
    "Og": RGBColor(0xF2, 0xC5, 0x00),
    "Os": RGBColor(0x1F, 0x5B, 0xD8),
    "Od": RGBColor(0xE8, 0x40, 0x0C),
}
CHANGES: list[str] = []


def log(msg: str) -> None:
    CHANGES.append(msg)


def set_cell(cell, text: str, size: float | None = None) -> None:
    """Replace a table cell's text with rich runs, keeping the first run's size."""

    p = cell.text_frame.paragraphs[0]
    old = p.runs[0].font.size if p.runs else None
    for r in list(p.runs):
        r._r.getparent().remove(r._r)
    for extra in cell.text_frame.paragraphs[1:]:
        extra._p.getparent().remove(extra._p)
    D.fill_runs(p, D.rich(text), size or (old.pt if old else 10))


def set_box(shape, lines: list[str], size: float | None = None) -> None:
    """Replace a text box's paragraphs with rich lines, keeping the first run's size."""

    tf = shape.text_frame
    first = tf.paragraphs[0]
    old = next((r.font.size for p in tf.paragraphs for r in p.runs if r.font.size), None)
    size = size or (old.pt if old else 12)
    for extra in tf.paragraphs[1:]:
        extra._p.getparent().remove(extra._p)
    for r in list(first.runs):
        r._r.getparent().remove(r._r)
    D.fill_runs(first, D.rich(lines[0]), size)
    for line in lines[1:]:
        q = copy.deepcopy(first._p)
        for r in q.findall("{http://schemas.openxmlformats.org/drawingml/2006/main}r"):
            q.remove(r)
        first._p.getparent().append(q)
        from pptx.text.text import _Paragraph

        D.fill_runs(_Paragraph(q, first._parent), D.rich(line), size)


def replace_in_runs(slide, pattern: str, repl: str) -> int:
    """Regex replace inside single runs of every text frame and table cell on the slide."""

    n = 0
    rx = re.compile(pattern)
    for sh in shapes_of(slide):
        frames = []
        if sh.has_text_frame:
            frames.append(sh.text_frame)
        if getattr(sh, "has_table", False) and sh.has_table:
            frames += [c.text_frame for r in sh.table.rows for c in r.cells]
        for fr in frames:
            for para in fr.paragraphs:
                for run in para.runs:
                    new = rx.sub(repl, run.text)
                    if new != run.text:
                        run.text = new
                        n += 1
    return n


def para_replace(shape, old: str, new: str) -> bool:
    """Replace text that may span runs inside one paragraph: the first run takes the result."""

    for para in shape.text_frame.paragraphs:
        full = "".join(r.text for r in para.runs)
        if old in full:
            runs = para.runs
            start = full.index(old)
            pos = 0
            for r in runs:
                end = pos + len(r.text)
                if end > start:
                    break
                pos = end
            # rebuild the paragraph text from this run on, keeping that run's format
            tail = full[pos:].replace(old, new, 1)
            r.text = tail
            k = runs.index(r)
            for extra in runs[k + 1 :]:
                extra._r.getparent().remove(extra._r)
            return True
    return False


def drop_paragraph(shape, needle: str) -> bool:
    for para in shape.text_frame.paragraphs:
        if needle in para.text:
            para._p.getparent().remove(para._p)
            return True
    return False


# ---- common ------------------------------------------------------------------------------------


def delete_notes(prs) -> int:
    n = 0
    for s in prs.slides:
        for rid, rel in list(s.part.rels.items()):
            if rel.reltype.endswith("/notesSlide"):
                s.part.drop_rel(rid)
                n += 1
    return n


def recolor_points(slide, idx: int) -> int:
    n = 0
    for sh in shapes_of(slide):
        m = re.match(r"점(?: 색)? (O[jbgsd]?)$", sh.name)
        if not m:
            continue
        key = m.group(1)
        if key == "O" and idx in (14, 15):  # the bush centre dot on the free-body diagrams
            key = "Os" if idx == 14 else "Od"
        if key in POINT:
            sh.fill.solid()
            sh.fill.fore_color.rgb = POINT[key]
            sh.line.color.rgb = BLACK
            sh.line.width = Pt(0.75)
            n += 1
    return n


# ---- page edits (user's Ver 4 page numbers) ------------------------------------------------------


def slide6(slide) -> None:
    tbl = by_name(slide, "원점·기준점 표")
    keys = ("O", "Oj", "Ob", "Og", "Os", "Od")
    for i, k in enumerate(keys, start=1):
        c = tbl.table.cell(i, 0)
        c.fill.solid()
        c.fill.fore_color.rgb = POINT[k]


def slide7(slide) -> None:
    for name, gif in (("GIF 전체", "v4_kin_overall/kin_overall.gif"), ("GIF 롤러 확대", "v4_kin_roller/kin_roller.gif"), ("GIF 부시 확대", "v4_kin_bush/kin_bush.gif")):
        replace_picture(slide, by_name(slide, name), FIGS / gif, name)
    replace_picture(slide, by_name(slide, "몸체 기호 그림"), FIGS / "bodies" / "bodies_theta045_v4.png", "몸체 기호 그림")
    cap = next(s for s in slide.shapes if s.name == "그림 설명" and s.text_frame.text.startswith("(2)"))
    set_box(cap, ["(2) 롤러 확대 — 실제 비율 ($e_j$ 는 µm)"])
    D.text_box_in(slide, 0.3, 5.05, 8.8, 0.3, [D.rich("원 윤곽의 색 = 그 원의 중심점 색: $O$ 실린더 보어, $O_j$ 크랭크 핀, $O_b$ 롤러 외곽, $O_g$ 홈 원호(실링 랜드), $O_s$·$O_d$ 부시 곡면")], size=10, color=BLACK, name="원 윤곽 범례")
    log("7: GIF 3개·정지 그림 다시 그림 — 점 색 겹침 없음(O_g 노랑, O_s 파랑, O_d 주황빨강), 각 점이 중심인 원의 윤곽을 같은 색으로; 롤러 확대는 확대 배율 없이 실제 비율로 모든 부품(크랭크 핀·보어·롤러·홈·부시·베인)")


def slide8(slide) -> None:
    tb = by_name(slide, "TextBox 5")
    drop_paragraph(tb, "코드 기호")
    log("8: '코드 기호' 줄 삭제 (코드 출처 표기)")


def slide9(slide) -> None:
    tbl = by_name(slide, "Table 5")
    for r in tbl.table.rows:
        a = r.cells[1].text_frame.text
        if "θvo" in a or "θ" in a and "vo" in a:
            if a.strip().startswith("27.7"):
                set_cell(r.cells[1], "27.7 – 226.9°")
            else:
                set_cell(r.cells[1], "226.9 – 346.8°")
    D.text_box_in(slide, 10.15, 4.25, 3.05, 0.62, [D.rich("$θ_{vo}$ = 226.9°: 토출 밸브가 열리는 크랭크각 — 압축실 압력이 1.05 $p_{dis}$ = 3.40 MPa 에 닿는 각 (1800 rpm 기준 조건)")], size=9, color=BLACK, name="θvo 설명")
    log("9: θvo = 226.9° 를 표와 설명에 숫자로 (압축실 압력이 1.05 p_dis = 3.40 MPa 에 닿는 각, 챔버압 모델에서 계산)")


def slide10(slide) -> None:
    sub = next(s for s in slide.placeholders if s.placeholder_format.idx == 1)
    para_replace(sub, "(풀이 영역 변화는 다음 장)", "(풀이 영역 변화는 부록 A (5))")
    tb = by_name(slide, "TextBox 13")
    set_box(
        tb,
        [
            "$h_f(s) = c_f + sφ_k$ ($φ_k$ 자세각)",
            "$c_f = d_f ± x_k − w_v/2$: 부시 평면 중앙의 순간 간극 ($B_S$ +$x_s$, $B_D$ −$x_d$; 기준 위치 $|x_k|$ = 20 µm 에서 13 µm)",
            "속도: 부시의 베인 방향 활주 속도 $U = \\dot y_k$ — 정의와 접선 방향 힘: 부록 A (7)",
            "영역: 베인 직선 플랭크 위 젖은 길이 (11.47–11.94 mm)",
            "경계 조건: 안쪽 끝 리세스 4.0 MPa, 바깥 끝 = 자기 챔버압",
        ],
    )
    tb.height = E(1.35)
    D.picture(slide, FIGS / "hdef" / "hdef.png", 0.45, 3.95, h=1.72, name="간극 정의 삽화")
    D.text_box_in(
        slide,
        2.25,
        4.15,
        4.3,
        1.4,
        [
            D.rich("간극 정의 (간극 과장, 축척 아님)"),
            D.rich("$h_c(β)$: $O_g$ 중심 홈 원호(노랑)와 $O_s$ 중심 부시 곡면(파랑) 사이의 반경 방향 간극, $β$ 는 $O_g$ 둘레각"),
            D.rich("$h_f(s)$: 베인면과 부시 평면 사이 간극, 평면을 따라 $s$, 자세각 $φ_k$ 만큼 선형으로 변함"),
        ],
        size=10,
        color=BLACK,
        name="간극 정의 설명",
    )
    log("10: δk 삭제 — 코드가 푸는 실제 평면 간극 c_f − δk 를 c_f (= d_f ± x_k − w_v/2, 평면 중앙 순간 간극)로 정의 (20 µm 기준 오프셋은 이 식에서 상쇄됨); h_c(β)·h_f(s) 정의 삽화; U·접선력은 부록 A (7)")


def slide13(slide) -> None:
    pass  # 시일 -> 실링 is done by the common pass


def _fbd(slide, side: float, idx: int) -> None:
    """Slides 14/15: u-hat arrow and label, F_fric explained, u-hat and mu_b rows in the table."""

    vane = by_name(slide, "베인 (상대면)")
    vx = (vane.left + (vane.width if side > 0 else 0)) / 914400  # the vane face the flat sits on
    y = 2.42
    x1 = vx + 0.42 * side
    D.arrow(slide, (vx + 0.02 * side, y), (x1, y), color=BLACK, width=1.5)
    D.text_box_in(slide, min(vx, x1) + (0.12 if side > 0 else -0.05), y - 0.36, 0.45, 0.3, [D.rich("$\\b{û}$")], size=14, color=BLACK, name="라벨 u")
    cap = by_name(slide, "그림 설명")
    set_box(
        cap,
        [
            "화살표 방향은 개념도 (실제 부호는 크랭크각에 따라 바뀜)",
            "초록 $\\b{F}_{fric}$ = 평면의 마찰 (유막 전단 + $μ_b$ × 돌기 하중), 빨강 '전단' = 곡면의 같은 성분, $\\b{û}$ 는 표",
        ],
        size=9,
    )
    cap.top = E(5.70)
    cap.height = E(0.45)
    cap.width = E(5.45)
    tbl = by_name(slide, "Table 27")
    rows = tbl.table._tbl
    last = rows.tr_lst[-1]
    for _ in range(2):
        rows.append(copy.deepcopy(last))
    k = len(tbl.table.rows)
    set_cell(tbl.table.cell(k - 2, 0), "$\\b{û}$")
    set_cell(tbl.table.cell(k - 2, 1), "평면 법선 단위벡터 (베인 반대쪽, $φ_k$ 와 함께 회전): 스칼라 $N_f$, $F_{asp,f}$ 에 곱해 벡터로")
    set_cell(tbl.table.cell(k - 2, 2), "기하")
    set_cell(tbl.table.cell(k - 1, 0), "$μ_b$")
    set_cell(tbl.table.cell(k - 1, 1), "경계마찰계수 0.10 (가정, 강–강): 돌기 하중에 곱한 마찰 $μ_b F_{asp}$ → $\\b{F}_{fric}$, $M_{fric}$")
    set_cell(tbl.table.cell(k - 1, 2), "G–T")
    for r in tbl.table.rows:
        r.height = E(0.3)
    log(f"{idx}: û 화살표·라벨 추가, 표에 û(평면 법선 단위벡터, 왜 곱하는지)·μ_b(경계마찰계수 0.10, 어느 힘에 곱하는지) 행; 초록 화살표 = F_fric(평면 마찰)로 설명 추가")


def slide18(slide) -> None:
    sym = by_name(slide, "기호 설명")
    set_box(sym, ["$μ$ 점도, $R_p$ 부시 곡면 반지름 ($φ̇$, $φ̇_k$, $Ω$ 정의는 유막 식 장). 이하 두 막 공통으로 $ξ$ = $β$ 또는 $s$, $g$ = $g_c$ 또는 $g_f$."])
    sub = next(s for s in slide.shapes if s.name == "대입" and s.left > 914400 * 5)
    set_box(sub, ["$h = c_f + sφ_k$, $U = \\dot y_k$ 를 넣으면"])
    old = next(s for s in slide.shapes if s.name == "소스" and s.left > 914400 * 5)
    x, y = old.left / 914400, old.top / 914400
    remove(old)
    c = D
    D.equations(
        slide,
        x,
        y,
        3.2,
        0.6,
        [[("m", lambda: c.cat(c.sub(c.v("g"), c.v("f")), c.u(" = 12"), c.v("μ"), c.paren(c.cat(c.frac(c.v("U"), c.u("2")), c.sub(c.v("φ"), c.v("k")), c.u(" + "), c.dot(c.sub(c.v("c"), c.v("f"))), c.u(" + "), c.v("s"), c.dot(c.sub(c.v("φ"), c.v("k")))), "[", "]")))]],
        size=14,
        name="소스",
    )
    log("18: Ω 정의 삭제 (10페이지에서 정의), 평면 대입식 h = c_f + sφ_k, 소스 g_f 의 −δ̇_k → ċ_f")


def slide19(slide) -> None:
    box = by_name(slide, "캐비테이션 가정")
    para_replace(box, "J08 기준 모델과 같은 처리", "Tanaka et al., ICEC, 2002 의 모델과 같은 처리")
    para_replace(box, "코드 확인", "계산 확인")
    note = by_name(slide, "근거")
    set_box(note, ["그림 절점은 일부만 (곡면 6, 평면 4개마다). 돌기 접촉압은 같은 절점·간극 $h_i$ 에서 폐형식. 풀이 영역의 크랭크각 변화: 부록 A (5), 실제 풀이 절점: 부록 A (6)."])
    log("19: 'J08 기준 모델' → Tanaka et al., ICEC, 2002 (0 MPa 캐비테이션은 2002 해석 모델의 처리), 결과 파일 경로 삭제, 부록 A (5)(6) 참조")


def slide22(slide) -> None:
    replace_picture(slide, by_name(slide, "부시 위치 GIF"), FIGS / "v4_position22" / "position22.gif", "부시 위치 GIF")
    leg = by_name(slide, "위치 GIF 범례")
    set_box(leg, ["실제 비율 (크랭크 핀·보어·롤러·홈·부시·베인). 노랑 굵은 선 = 부시가 롤러 홈(실링 랜드, $O_g$ 중심)에 접하는 구간; 원 윤곽 색 = 중심점 색. 부시의 µm 편차는 이 축척에서 안 보임 → 간극은 오른쪽 선도"], size=8)
    leg.height = E(0.55)
    log("22: 왼쪽 GIF 를 실제 비율로 — 크랭크 핀·보어·롤러를 뭉뚱그리지 않고 그림, 클리어런스용 왜곡 없음, 점 색 대비, 랜드 = O_g 색")


def slide24(slide) -> None:
    cap = next(s for s in slide.shapes if s.name == "그림 설명" and "old PPT" in s.text_frame.text)
    set_box(cap, ["측정(실선, Tanaka et al., 2008) vs 모델(일점쇄선), 1.6 MPa·1680 rpm"])
    log("24: 캡션의 'old PPT p.31' 출처 표기 삭제")


def slide26(slide) -> None:
    D.text_box_in(
        slide,
        0.4,
        5.35,
        12.5,
        0.6,
        [D.rich("다음 장 영상 처리가 쓰는 면: 몸체 윤곽 안의 표면 텍스처. 자세를 구하는 몸체는 움직이는 3개 — 롤러 끝면 $C$, 흡입측 부시 $B_S$, 토출측 부시 $B_D$ — 이고, 베인 $F$ 와 하우징 $H$ 는 움직이지 않는 기준면 (카메라 흔들림 보정).")],
        size=12,
        color=BLACK,
        name="면 설명",
    )
    log("26: '면 3개' 를 문장으로 명시 — 자세를 구하는 움직이는 몸체 C·B_S·B_D 의 윤곽 3개, F·H 는 고정 기준 (사용자 해석 'C·H·B' 를 코드 기준으로 정정)")


def slide27(slide) -> None:
    t = by_name(slide, "Table 11")
    for r in t.table.rows:
        if "δk" in r.cells[1].text_frame.text or "δ" in r.cells[1].text_frame.text and "cf" in r.cells[1].text_frame.text:
            set_cell(r.cells[1], "$h_f(s) = c_f + sφ_k$")
    tb = by_name(slide, "TextBox 9")
    p = tb.text_frame.paragraphs[0]
    D.fill_runs(p, D.rich(" — ZNCC·RANSAC 상세: 부록 F"), p.runs[-1].font.size.pt if p.runs[-1].font.size else 11)
    log("27: 평면 간극식 c_f 정의로 통일, ZNCC·RANSAC 부록 F 참조")


def slide31(slide) -> None:
    note = by_name(slide, "근거")
    para_replace(note, "권고 (report.md):", "권고:")
    s = by_name(slide, "요약 문장")
    para_replace(s, " (report.md)", "")
    log("31: report.md 출처 표기 삭제")


def slide32(slide) -> None:
    tb = by_name(slide, "TextBox 8")
    para_replace(tb, " (results/data/speed_sweep 형식)", "")
    log("32: 결과 파일 경로 삭제")


def slide37(slide) -> None:
    sub = next(s for s in slide.placeholders if s.placeholder_format.idx == 1)
    para_replace(sub, " (old PPT p.19–20 요약)", "")
    tb = by_name(slide, "TextBox 8")
    para_replace(tb, "old 모델", "이전 모델")
    para_replace(tb, "22페이지", "21페이지")
    log("37: 'old PPT p.19–20 요약' 삭제, 쪽 번호 갱신")


def slide38(slide) -> None:
    for name in ("TextBox 4", "TextBox 8"):
        tb = by_name(slide, name)
        para_replace(tb, "코드에서:", "본 모델에서:")
        para_replace(tb, "scipy 코드값", "SciPy BDF 구현값")
    log("38: '코드에서' 출처 표기를 본문 표현으로")


# ---- slide 30: per-crank-angle 9-DOF accuracy ---------------------------------------------------

DOF = (("롤러 $e_{jx}$", 0, 1e3, "µm"), ("롤러 $e_{jy}$", 1, 1e3, "µm"), ("롤러 $δφ_r$", 2, 1e6, "µrad"), ("$B_S$ $x_s$", 3, 1e3, "µm"), ("$B_S$ $y_s$", 4, 1e3, "µm"), ("$B_S$ $φ_s$", 5, 1e6, "µrad"), ("$B_D$ $x_d$", 6, 1e3, "µm"), ("$B_D$ $y_d$", 7, 1e3, "µm"), ("$B_D$ $φ_d$", 8, 1e6, "µrad"))


def slide30_new(prs, layout):
    r = json.loads((BENCH / "cache" / "orbit_accuracy.json").read_text(encoding="utf-8"))
    k = r["k"]
    s = D.new_slide(prs, layout, "5. 가시화 시험 방법론 - 합성 벤치로 관찰 정확도 예측", f"크랭크각별 9자유도 정확도 — 1800 rpm 궤도, 세 부품 밝기 동일, $K$ = {k} 위상평균")
    rows = []
    for name, i, sc, unit in DOF:
        rows.append([D.rich(f"{name} ({unit})"), D.rich(f"{r['k1']['rms'][i] * sc:.2f}"), D.rich(f"{r['kk']['rms'][i] * sc:.2f}"), D.rich(f"{r['kk']['bias'][i] * sc:+.2f}"), D.rich(f"{r['kk']['truth_range'][i] * sc:.1f}")])
    D._table(s, 0.3, 1.35, [1.55, 0.72, 0.72, 0.72, 0.9], rows, header=["성분", "RMS K=1", f"RMS K={k}", "편향", "참값 범위"], size=9, row_h=0.26)
    D.picture(s, BENCH / "figs" / "orbit_dof_error_3x3.png", 5.1, 1.3, w=7.9, name="9자유도 오차 그림")
    D.caption(s, 5.1, 6.6, 7.9, f"추정 − 참값, 72 크랭크각 (5°), 회색 K = 1, 색 K = {k} (행: 토출측 부시 / 흡입측 부시 / 롤러)", size=9, color=BLACK)
    sc_err = np.mean(r["scale_err_pct"])
    D.prose(
        s,
        0.3,
        4.3,
        4.6,
        2.6,
        [
            ("b", f"9개 모두 영상에서 직접 나온다: 각 몸체의 패치 강체 피팅 → 위치·자세, $e_j$ = $O_b$ − 처방 $O_j(θ)$ (모델 없이), 부시 $x$, $y$, $φ$ 는 베인 $F$ 기준."),
            ("b", f"$y_s$, $y_d$, $e_{{jy}}$, $e_{{jx}}$: 스케일 오차 {sc_err:+.3f} % × 이동량 (베인 방향 9 mm, 핀 궤도 반경 4.5 mm) 의 계통 편향 — 위상평균으로 줄지 않음. 같은 스케일을 쓰는 상대 위치 ($O_s − O_g$ → 간극)에서는 상쇄된다."),
            ("b", f"$e_j$ 는 참값 변화 자체가 {r['kk']['truth_range'][1] * 1e3:.1f}–{r['kk']['truth_range'][0] * 1e3:.1f} µm 라 이 편향과 같은 크기 → 스케일을 궤도 반경 대신 기준 치수로 0.01 % 수준까지 잡아야 분해된다."),
            ("b", f"$φ_s$, $φ_d$: 오차 {r['kk']['rms'][5] * 1e6:.0f}, {r['kk']['rms'][8] * 1e6:.0f} µrad 가 참값 변화 {r['kk']['truth_range'][5] * 1e6:.0f}, {r['kk']['truth_range'][8] * 1e6:.0f} µrad 보다 큼 — 폭 4 mm 부시 위 패치 간격으로는 0.2 µm / 4 mm ≈ 50 µrad 가 회전 분해능의 한계 (부시 자세각 변화 < 0.003° 는 측정 불가, 상한만 진술)."),
            ("b", "간극 방향 $x_s$, $x_d$ 는 0.1–0.2 µm, 롤러 $δφ_r$ 는 11 µrad — 간극 계산에 직접 쓰는 성분은 정확. $C_{meas}$ 범위 오차 등 보조 지표: 부록 E (4)."),
        ],
        size=9,
    )
    log(f"30: 정확도 평가를 'C_meas 범위' → 크랭크각별 9자유도로 교체 — RMS 표(K = 1 / K = {k}, 편향, 참값 범위) + 3×3 크랭크각 오차 그림; 기존 30페이지는 부록 E (4) 보조 지표로")
    return s


# ---- appendices ---------------------------------------------------------------------------------


def appendix_nodes(prs, layout):
    s = D.new_slide(prs, layout, "부록 A. 이론 모델 상세식 (6)", "Reynolds 풀이 절점 — 격자 절점 수는 고정, 풀이 구간과 압력을 받는 절점이 크랭크각마다 바뀐다")
    D.picture(s, ROOT / "results" / "stage5" / "reynolds_grid" / "reynolds_nodes_curved.png", 0.3, 1.35, w=6.2, name="곡면 절점")
    D.picture(s, ROOT / "results" / "stage5" / "reynolds_grid" / "reynolds_nodes_flat.png", 6.8, 1.35, w=6.2, name="평면 절점")
    D.caption(s, 0.3, 6.35, 6.2, "곡면막: 위 = 캐비테이션 아닌 절점 수 (검은 선 121), 아래 = 풀이 구간 (deg)", size=10, color=BLACK)
    D.caption(s, 6.8, 6.35, 6.2, "평면막: 위 = 캐비테이션 아닌 절점 수 (검은 선 81), 아래 = 젖은 길이 (mm)", size=10, color=BLACK)
    D.text_box_in(
        s,
        0.3,
        6.62,
        12.7,
        0.4,
        [D.rich("격자는 매 스텝 풀이 구간 위에 121 / 81 절점을 균일하게 다시 깐다 → 절점 수는 일정하고 간격이 변한다. 닫힌 부분(h < 0.05 µm)은 구간에서 잘리고, 캐비테이션 절점은 압력 0 으로 하중을 받지 않는다.")],
        size=10,
        color=BLACK,
        name="절점 설명",
    )
    return s


def appendix_tangential(prs, layout):
    s = D.new_slide(prs, layout, "부록 A. 이론 모델 상세식 (7)", "평면막 속도 U 와 접선 방향 힘 — 유막 전단(Couette + Poiseuille)과 경계 마찰")
    fig = ASSET / "p17_fig.png"
    if not fig.exists():
        from PIL import Image

        im = Image.open(OLD_HI / "p17.png")
        k = im.width / 2000
        im.crop(tuple(int(v * k) for v in (727, 290, 1222, 692))).save(fig)
    D.picture(s, fig, 0.3, 1.35, h=3.6, name="접선 마찰 모식도")
    D.caption(s, 0.3, 4.98, 4.5, "토출측 부시의 접선 방향 유막 마찰 모식도", size=10, color=BLACK)
    c = D
    D.equations(
        s,
        5.1,
        1.35,
        8.0,
        3.3,
        [
            [("m", lambda: c.cat(c.v("U"), c.u(" = "), c.sub(c.dot(c.v("y")), c.v("k"))))],
            [("m", lambda: c.cat(c.sub(c.v("τ"), c.v("f")), c.paren(c.v("s")), c.u(" = "), c.frac(c.cat(c.v("μ"), c.v("U")), c.sub(c.v("h"), c.v("f"))), c.u(" + "), c.frac(c.sub(c.v("h"), c.v("f")), c.u("2")), c.frac(c.cat(c.u("d"), c.v("p")), c.cat(c.u("d"), c.v("s")))))],
            [("m", lambda: c.cat(c.sub(c.v("τ"), c.v("c")), c.paren(c.v("β")), c.u(" = "), c.frac(c.cat(c.v("μ"), c.paren(c.cat(c.dot(c.v("φ")), c.u(" − "), c.sub(c.dot(c.v("φ")), c.v("k")))), c.sub(c.v("R"), c.v("p"))), c.sub(c.v("h"), c.v("c"))), c.u(" − "), c.frac(c.sub(c.v("h"), c.v("c")), c.cat(c.u("2"), c.sub(c.v("R"), c.v("p")))), c.frac(c.cat(c.u("d"), c.v("p")), c.cat(c.u("d"), c.v("β")))))],
            [("m", lambda: c.cat(c.sub(c.v("F"), c.u("t,f")), c.u(" = −"), c.v("H"), c.nary("∫", c.cat(c.paren(c.cat(c.sub(c.v("τ"), c.v("f")), c.u(" + "), c.sub(c.v("μ"), c.v("b")), c.sub(c.v("p"), c.u("asp")))), c.u("d"), c.v("s")), c.u(""), c.u("")), c.u(",   "), c.sub(c.v("M"), c.u("t,f")), c.u(" = "), c.sub(c.v("d"), c.v("f")), c.sub(c.v("F"), c.u("t,f"))))],
            [("m", lambda: c.cat(c.sub(c.v("M"), c.u("t,c")), c.u(" = "), c.v("H"), c.sup(c.sub(c.v("R"), c.v("p")), c.u("2")), c.nary("∫", c.cat(c.paren(c.cat(c.sub(c.v("τ"), c.v("c")), c.u(" + "), c.sub(c.v("μ"), c.v("b")), c.sub(c.v("p"), c.u("asp")))), c.u("d"), c.v("β")), c.u(""), c.u(""))))],
        ],
        size=13,
        name="접선 힘 식",
    )
    D.prose(
        s,
        5.1,
        4.75,
        8.0,
        1.8,
        [
            ("b", "평면막: 베인은 실린더에 고정이라 미끄럼 속도는 부시의 베인 방향 속도 $U = \\dot y_k$ 하나 (부시 자세각 변화 $φ̇_k$ 는 쐐기·스퀴즈 항으로 들어감)."),
            ("b", "곡면막: 홈 원호와 부시 곡면의 상대 회전 $φ̇ − φ̇_k$ 가 전단을, 평균 $Ω = (φ̇ + φ̇_k)/2$ 가 쐐기를 만든다."),
            ("b", "전단 = Couette ($μU/h$) + Poiseuille ($h/2 · dp/dx$, 움직이는 벽 쪽 부호가 다름); 돌기 접촉 구간에서는 $μ_b p_{asp}$ 가 더해진다. 이 합이 운동방정식의 $\\b{F}_{fric}$, $M_{fric}$."),
        ],
        size=11,
    )
    return s


def appendix_zncc(prs, layout):
    s = D.new_slide(prs, layout, "부록 F. 영상 처리 상세", "ZNCC 와 RANSAC — 패치 추적의 신뢰도와 이상 패치 제외")
    c = D
    D.equations(
        s,
        0.4,
        1.45,
        6.2,
        0.9,
        [[("m", lambda: c.cat(c.u("ZNCC = "), c.frac(c.nary("∑", c.cat(c.paren(c.cat(c.v("I"), c.u(" − "), c.sub(c.v("μ"), c.v("I")))), c.paren(c.cat(c.v("T"), c.u(" − "), c.sub(c.v("μ"), c.v("T"))))), c.u(""), c.u("")), c.sqrt(c.cat(c.nary("∑", c.sup(c.paren(c.cat(c.v("I"), c.u(" − "), c.sub(c.v("μ"), c.v("I")))), c.u("2")), c.u(""), c.u("")), c.nary("∑", c.sup(c.paren(c.cat(c.v("T"), c.u(" − "), c.sub(c.v("μ"), c.v("T")))), c.u("2")), c.u(""), c.u("")))))))]],
        size=14,
        name="ZNCC 식",
    )
    D.prose(
        s,
        0.4,
        2.55,
        6.2,
        3.9,
        [
            ("h", "ZNCC (zero-mean normalized cross-correlation)"),
            ("b", "$I$: 현재 영상의 패치, $T$: 기준 프레임의 같은 패치(템플릿), $μ_I$, $μ_T$ 는 각 패치의 평균 밝기. 값은 −1–1, 1 이면 텍스처가 완전히 일치."),
            ("b", "평균을 빼고 표준편차로 나누므로 밝기의 선형 변화 $I → aI + b$ (조명 세기·노출 변화)에 값이 변하지 않는다 → 프레임마다 밝기가 달라도 같은 텍스처를 찾는다."),
            ("b", "임계값의 뜻: 이 값 아래면 그 패치는 다른 무늬(유막 간섭 무늬, 글레어, 이웃 몸체)를 보고 있다고 보고 버린다. 합성 벤치는 0.55."),
            ("b", "추적 위치는 ZNCC 최대점을 서브픽셀로 (업샘플 DFT 정합) 찾는다."),
        ],
        size=11,
    )
    D.prose(
        s,
        6.9,
        1.45,
        6.2,
        5.0,
        [
            ("h", "RANSAC (random sample consensus)"),
            ("b", "한 몸체의 패치 $N$ 개에서 강체 자세 $R$, $t$ (면내 3자유도)를 구할 때, 무작위로 최소 표본 2 개를 뽑아 자세를 계산하고 → 그 자세로 나머지 패치의 위치를 예측해 오차가 임계값 $ε$ 이하인 패치(합의 집합)를 센다."),
            ("b", "이를 반복해 합의 집합이 가장 큰 자세를 고르고, 그 집합만으로 최소제곱 강체 피팅(Umeyama)을 다시 한다."),
            ("b", "반복 횟수 $n$ = log(1 − $P$) / log(1 − $w^2$): 이상 패치 비율 $1 − w$, 성공 확률 $P$. 예: $w$ = 0.6, $P$ = 0.999 → 16 회. 임계값 $ε$ 은 정지 노이즈 바닥의 3배 정도 (수 µm)."),
            ("b", "왜 쓰나: 최소제곱 피팅은 이상 패치 하나에도 자세 전체가 끌려간다. 유막 무늬·글레어가 패치 일부를 덮는 실제 영상에서 이상 패치를 자세 계산 전에 걸러낸다."),
            ("b", "합성 벤치의 현재 구현은 결정론적 대안: ZNCC < 0.55 제외 → 피팅 → 잔차가 중앙값 + 3σ (최소 0.5 µm) 를 넘는 패치 제외 → 재피팅. 이상 패치가 많을 실제 영상에는 RANSAC 으로 바꾼다."),
        ],
        size=11,
    )
    return s


def add_history_row(slide) -> None:
    sh = next(s for s in slide.shapes if s.has_table)
    tbl = sh.table._tbl
    tbl.append(copy.deepcopy(tbl.tr_lst[-1]))
    row = sh.table.rows[len(sh.table.rows) - 1]
    texts = ("v2.0", "2026-10-06", "공통, 3장, 4장, 5장 (9자유도 정확도), 부록 A (5)–(7)·E (4)·F", "DRAFT_REVIEW_v4 반영: 노트·출처 삭제, c_f 정의 통일, 점 색, 실제 비율 GIF, 크랭크각별 9자유도 정확도, 부록 신설")
    for cell, text in zip(row.cells, texts, strict=True):
        p = cell.text_frame.paragraphs[0]
        for r in p.runs[1:]:
            r._r.getparent().remove(r._r)
        if p.runs:
            p.runs[0].text = text
    row.height = E(0.45)
    sh.height = sum(r.height for r in sh.table.rows)


def eq_slide35(slide) -> None:
    olds = [s for s in slide.shapes if s.shape_type == 7 and abs(s.top / 914400 - 4.30) < 0.08]
    for o in olds:
        x, y = o.left / 914400, o.top / 914400
        remove(o)
        c = D
        D.equations(slide, x, y, 3.2, 0.4, [[("m", lambda: c.cat(c.sub(c.v("h"), c.v("f")), c.u(" = "), c.sub(c.v("c"), c.v("f")), c.u(" + "), c.v("s"), c.sub(c.v("φ"), c.v("k")), c.u(",  "), c.sub(c.v("c"), c.v("f")), c.u(" = "), c.sub(c.v("d"), c.v("f")), c.u(" ± "), c.sub(c.v("x"), c.v("k")), c.u(" − "), c.sub(c.v("w"), c.v("v")), c.u("/2")))]], size=14, name="수식")
    log("35 (부록 A (1)): 평면막 간극식 h_f = c_f + sφ_k, c_f = d_f ± x_k − w_v/2")


def main() -> int:
    prs = Presentation(str(SRC))
    layout = next(lay for lay in prs.slide_layouts if lay.name == "Title Subtitle Content")
    slides = list(prs.slides)
    S = {k: s for k, s in enumerate(slides, 1)}
    n_notes = delete_notes(prs)
    log(f"공통: 슬라이드 노트 {n_notes}장 전부 삭제")
    slide6(S[6])
    slide7(S[7])
    slide8(S[8])
    slide9(S[9])
    slide10(S[10])
    _fbd(S[14], 1.0, 14)
    _fbd(S[15], -1.0, 15)
    slide18(S[18])
    slide19(S[19])
    slide22(S[22])
    slide24(S[24])
    slide26(S[26])
    slide27(S[27])
    slide31(S[31])
    slide32(S[32])
    slide37(S[37])
    slide38(S[38])
    eq_slide35(S[35])
    # slide 11 -> appendix A (5); old slide 30 -> appendix E (4); new 30; new appendices
    a5 = S[11]
    for sh in a5.placeholders:
        if sh.placeholder_format.idx == 0:
            p = sh.text_frame.paragraphs[0]
            p.runs[0].text = "부록 A. 이론 모델 상세식 (5)"
            for r in p.runs[1:]:
                r._r.getparent().remove(r._r)
    e4 = S[30]
    for sh in e4.placeholders:
        if sh.placeholder_format.idx == 0:
            p = sh.text_frame.paragraphs[0]
            p.runs[0].text = "부록 E. 합성 벤치 상세 (4) 보조 지표 — Cmeas"
            for r in p.runs[1:]:
                r._r.getparent().remove(r._r)
    new30 = slide30_new(prs, layout)
    a6 = appendix_nodes(prs, layout)
    a7 = appendix_tangential(prs, layout)
    f1 = appendix_zncc(prs, layout)
    log("11 → 부록 A (5) 유막 풀이 영역 (공간 차분 장 다음 부록, 19페이지에서 참조); 부록 A (6) Reynolds 풀이 절점 수–θ 그래프 (곡면·평면) 신설")
    log("부록 A (7) 평면막 속도 U 정의와 접선 방향 힘 (old PPT p.17·20 형식, 코드의 τ 부호 규칙), 부록 F ZNCC·RANSAC 신설")
    order = [s for s in slides if s not in (a5, e4)]
    i30 = order.index(S[31])
    order.insert(i30, new30)
    i_a4 = next(i for i, s in enumerate(order) if title_of(s).startswith("부록 A. 이론 모델 상세식 (4)"))
    order[i_a4 + 1 : i_a4 + 1] = [a5, a6, a7]
    i_e3 = next(i for i, s in enumerate(order) if title_of(s).startswith("부록 E. 합성 벤치 상세 (3)"))
    order[i_e3 + 1 : i_e3 + 1] = [e4, f1]
    for k, s in enumerate(order):
        D.move_slide(prs, s, k)
    n_seal = n_col = 0
    for k, s in enumerate(order, 1):
        if k <= 2:
            continue
        n_seal += replace_in_runs(s, r"(?<!지)시일", "실링")
        n_col += recolor_points(s, {id(v): i for i, v in S.items()}.get(id(s), 0))
        D.white_titles(s)
        D.fix_glyphs(s)
    for s in (new30, a6, a7, f1):
        V3.style_text_black(s)
    log(f"공통: '시일'(롤러–실린더 밀봉 접촉 = seal) → '실링' {n_seal}곳; 점 색 {n_col}곳 새 팔레트 (O 검정, O_j 초록, O_b 자홍, O_g 노랑, O_s 파랑, O_d 주황빨강), 흡입=파랑·토출=빨강 유지")
    add_history_row(next(s for s in order if title_of(s) == "변경 이력"))
    cover = order[0]
    v = by_name(cover, "버전·날짜·단계")
    if v is not None:
        p = v.text_frame.paragraphs[0]
        p.runs[0].text = "v2.0 · 2026-10-06 · 현 단계: 5장 가시화 시험 방법론 구축 (본 시험 전)"
        for r in p.runs[1:]:
            r._r.getparent().remove(r._r)
    if D.PENDING:
        return 2
    prs.save(str(OUT))
    print(f"wrote {OUT} ({len(order)} slides)")
    (ROOT / "docs" / "decks" / "swing_bush_work" / "v4_changes.txt").write_text("\n".join(CHANGES), encoding="utf-8")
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
