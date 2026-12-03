"""Four slides on the two open model improvements (user, 2026-10-09).

(1) the stepped vane in the flat film, (2) a finite-length (2-D Reynolds) crank-pin journal.
Each as "문제 상황 / 참고한 논문 / 구현 방법"; a paragraph is at most four 14 pt lines and a
slide holds at most two paragraphs (three or more go to the next slide). Built in the format of
the chamber-pressure slide of ``resulting_file_hand_editting.pptx`` (title band, 20 pt subtitle,
14 pt level-1 bullets, MathType equations); that deck is not touched.

Every literature statement was checked against the PDFs in ``docs/references`` (printed page
numbers in the tables):

* Hamrock et al., *Fundamentals of Fluid Film Lubrication*, 8.5 Parallel-Step Slider Bearing,
  pp. 188-190: pressure and flow continuous at the step (Eq. 8-60), side leakage neglected;
* Arghir, Roucou, Helene & Frene, J. Tribol. 125 (2003) 309-318, p. 310: Reynolds regime when the
  roughness spacing >> film thickness, pressure jumps at film discontinuities neglected;
* Jarray, Souchet, Henry & Fatu, IOP Conf. Ser.: Mater. Sci. Eng. 174 (2017) 012037, pp. 3-5:
  2-D Reynolds FEM for grooved seals, fixed-pressure boundaries, NS agreement within 0.01;
* Childs, Moes & van Leeuwen, J. Lubr. Technol. (Trans. ASME), April 1977, pp. 198-214: short
  bearing magnitude error (p. 199), pure-squeeze velocity Eq. (5) (p. 200), finite-length pi-film
  impedance Eqs. (29)-(33) (p. 202), cost 1:1.67 (p. 204), < 0.1 % at the equilibrium locus (p. 214);
* Raimondi & Boyd, ASLE Trans. 1 (1958) I-III: Reynolds condition (III p. 197), Table 2 (III
  p. 200), L/D interpolation Eq. [2] (II p. 178);
* Reason & Narang, ASLE Trans. 25 (1982) 429-444: steady load only (discussion, p. 442).

Model numbers: ledge share of the wetted flat length 36 % mean / 71 % at BDC
(``scripts/stepped_vane_domain_figure.py``); Ocvirk vs 2-D load and the Raimondi & Boyd check
(``scripts/journal_finite_vs_short.py``). Run with the sandbox off (Word COM for MathType)::

    python scripts/make_improvement_slides.py
"""

# Slide prose is kept one sentence group per string so it reads as on the slide.
# ruff: noqa: E501

from __future__ import annotations

import copy
import sys
from pathlib import Path

from pptx import Presentation
from pptx.util import Inches, Pt

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT))

import apply_review_v4 as V4  # noqa: E402
import make_swing_bush_deck as D  # noqa: E402
import mathtype_ole  # noqa: E402

SRC = ROOT / "docs/decks/swing_bush_work/baseline/resulting_file_hand_editting_2026-10-09_1635.pptx"
OUT = ROOT / "docs/decks/model_improvement_stepped_vane_journal_2d.pptx"
TEMPLATE_SLIDE = 11
EQ_PT = 14.0
TITLE = "4. 수치해석 모델 구축 – 개선 과제 "

# ---- MathML ------------------------------------------------------------------------------------


def up(word: str) -> str:
    return f'<mi mathvariant="normal">{word}</mi>'


def mml(body: str) -> str:
    return f'<math xmlns="http://www.w3.org/1998/Math/MathML">{body}</math>'


def d_by(f: str, x: str) -> str:
    return f"<mfrac><mrow><mo>∂</mo>{f}</mrow><mrow><mo>∂</mo>{x}</mrow></mfrac>"


GAP = '<mspace width="1em"/>'
H3 = "<msup><mi>h</mi><mn>3</mn></msup>"
REYNOLDS_2D = (
    f"{d_by('', '<mi>s</mi>')}<mrow><mo>(</mo>{H3}{d_by('<mi>p</mi>', '<mi>s</mi>')}<mo>)</mo></mrow>"
    f"<mo>+</mo>{d_by('', '<mi>z</mi>')}<mrow><mo>(</mo>{H3}{d_by('<mi>p</mi>', '<mi>z</mi>')}"
    f"<mo>)</mo></mrow><mo>=</mo><mn>6</mn><mi>μ</mi><mi>U</mi>{d_by('<mi>h</mi>', '<mi>s</mi>')}"
    f"<mo>+</mo><mn>12</mn><mi>μ</mi>{d_by('<mi>h</mi>', '<mi>t</mi>')}"
)
STEP_MATCH = (
    "<msup><mi>p</mi><mo>−</mo></msup><mo>=</mo><msup><mi>p</mi><mo>+</mo></msup><mo>,</mo>"
    f"{GAP}<msup><mi>q</mi><mo>−</mo></msup><mo>=</mo><msup><mi>q</mi><mo>+</mo></msup><mo>,</mo>{GAP}"
    "<mi>q</mi><mo>=</mo><mo>−</mo><mfrac>"
    + H3
    + "<mrow><mn>12</mn><mi>μ</mi></mrow></mfrac>"
    + d_by("<mi>p</mi>", "<mi>s</mi>")
    + "<mo>+</mo><mfrac><mrow><mi>U</mi><mi>h</mi></mrow><mn>2</mn></mfrac>"
)
REDUCED_RE = (
    "<msup><mi>Re</mi><mo>*</mo></msup><mo>=</mo><mfrac><mrow><mi>ρ</mi><mi>U</mi>"
    "<msup><mi>h</mi><mn>2</mn></msup></mrow><mrow><mi>μ</mi><mi>L</mi></mrow></mfrac>"
    "<mo>≈</mo><mn>2</mn><mo>×</mo><msup><mn>10</mn><mrow><mo>−</mo><mn>5</mn></mrow></msup>"
)
SQUEEZE_V = (
    "<msub><mi mathvariant='bold'>V</mi><mi>s</mi></msub><mo>=</mo><mi mathvariant='bold'>V</mi>"
    "<mo>−</mo><mover><mi>ω</mi><mo>¯</mo></mover><mi mathvariant='bold'>K</mi><mo>×</mo>"
    "<mi>C</mi><mi mathvariant='bold'>ε</mi>"
)
FORCE_W = (
    "<mi mathvariant='bold'>F</mi><mo>=</mo><mo>−</mo><mn>2</mn><mi>μ</mi><mi>L</mi>"
    "<msup><mrow><mo>(</mo><mfrac><mi>R</mi><mi>C</mi></mfrac><mo>)</mo></mrow><mn>3</mn></msup>"
    "<msub><mi>V</mi><mi>s</mi></msub><mi mathvariant='bold'>W</mi><mo>(</mo><mi>ε</mi><mo>,</mo>"
    "<mi>α</mi><mo>)</mo>"
)
W_FINITE = (
    "<mi>W</mi><mo>=</mo><msup><mrow><mo>{</mo><mn>0.150</mn><msup><mrow><mo>(</mo>"
    "<msup><mi>E</mi><mn>2</mn></msup><mo>+</mo><msup><mi>G</mi><mn>2</mn></msup><mo>)</mo></mrow>"
    "<mrow><mn>1</mn><mo>/</mo><mn>2</mn></mrow></msup><msup><mrow><mo>(</mo><mn>1</mn><mo>−</mo>"
    "<mi>ξ</mi><mo>)</mo></mrow><mrow><mn>3</mn><mo>/</mo><mn>2</mn></mrow></msup><mo>}</mo></mrow>"
    "<mrow><mo>−</mo><mn>1</mn></mrow></msup><mo>,</mo>" + GAP + "<mi>Q</mi><mo>=</mo><mo>(</mo>"
    "<mn>1</mn><mo>−</mo><mi>ξ</mi><mo>)</mo><msup><mrow><mo>(</mo><mi>L</mi><mo>/</mo><mi>D</mi>"
    "<mo>)</mo></mrow><mrow><mo>−</mo><mn>2</mn></mrow></msup>"
)

# ---- slide content ------------------------------------------------------------------------------

SLIDES = [
    {
        "title": TITLE + "(1) 단차 베인 평면막",
        "subtitle": "문제 상황과 참고한 논문",
        "paras": [
            "문제 상황 — 현재 평면막은 미끄럼 방향 $s$ 의 1-D Reynolds 식을 부시 높이 전체 ($H$ = 21 mm) "
            "로 적분한다. 실제 베인은 내경에서 15.4 mm 보다 깊은 곳에서는 위·아래 2.4 mm 단 (ledge) 만 "
            "부시와 맞닿고, 가운데 16.2 mm 는 리세스 4.0 MPa 에 열려 있다. 젖은 길이 중 단 구간이 평균 "
            "36 %, 하사점 (BDC, Bottom Dead Center) 에서 71 % 라서 그 구간의 유막 하중과 마찰을 크게 준다.",
            "참고한 논문 — 단차가 있는 막은 두 평행막을 압력 연속과 유량 연속으로 잇는다 (Hamrock et al.). "
            "단 폭 2.4 mm 가 막 두께 약 1 µm 보다 훨씬 커서 Reynolds 식이 그대로 성립하고, 단차에서는 "
            "압력 기울기만 끊긴다 (Arghir et al.). 그루브와 랜드가 섞인 면은 2-D Reynolds 식과 고정 압력 "
            "경계로 푼다 (Jarray et al.).",
        ],
        "figure": (ROOT / "results/stepped_vane/flat_film_domain_bdc.png", 2.95),
        "caption": "하사점 풀이 영역: 젖은 길이 11.47 mm 중 71 % 가 단",
        "table": [
            ["논문", "원문에서 확인한 내용", "쪽"],
            [
                "Hamrock et al., Fundamentals of Fluid Film Lubrication, 8.5 Parallel-Step Slider Bearing",
                "“there will be no discontinuity in pressure at the step”, “the flow rate at the "
                "step must be the same” (식 8-60). 측면 누설은 무시한 해",
                "188–190",
            ],
            [
                "Arghir, Roucou, Helene, Frene, J. Tribol. 125 (2003) 309–318",
                "거칠기 간격 ≫ 막 두께이면 Reynolds 식으로 기술되고 막 두께 불연속의 압력 불연속은 "
                "무시된다 (관성 무시 조건 Re* = Re·h/L < 1). 간격 ≈ 막 두께이면 Navier–Stokes 필요",
                "310",
            ],
            [
                "Jarray, Souchet, Henry, Fatu, IOP Conf. Ser.: Mater. Sci. Eng. 174 (2017) 012037",
                "그루브 실 (seal) 의 2-D Reynolds 유한요소법 (FEM, Finite Element Method) 해, "
                "입·출구 고정 압력, 단차 관성 보정 식 (2). Navier–Stokes 대비 상대오차 0.01 이내",
                "3–5",
            ],
        ],
    },
    {
        "title": TITLE + "(1) 단차 베인 평면막",
        "subtitle": "구현 방법",
        "paras": [
            "구현 방법 — 젖은 패드를 ($s$, $z$) 2-D Reynolds 식으로 푼다. 막 두께는 지금처럼 "
            "$h$ = $c_{f}$ + $sφ_{k}$ ($z$ 방향 일정) 이고, 단 구간에서는 두 띠 $z$ ∈ [0, 2.4], "
            "[$H$ − 2.4, $H$] mm 만 푼다. 경계는 $s$ 양 끝이 지금과 같은 리세스·챔버압, 단 사이와 $z$ 양 "
            "끝은 리세스 4.0 MPa. 보존형 유한체적법 (FVM, Finite Volume Method) 3점식을 5점식으로 넓히면 "
            "단차 면의 유량 연속이 자동으로 맞는다.",
            "적용 근거와 검증 — 감소 Reynolds 수 Re* = ρUh²/(μL) (막 안 관성력 대 점성력의 비) 는 약 "
            "2 × 10⁻⁵ 로 1 보다 훨씬 작아 단차의 관성 효과는 없다. 검증은 ① $z$ 방향 무한 극한에서 현재 "
            "1-D 해 ② 측면 누설이 없을 때 Hamrock 식 (8-68) ③ 격자 수렴. 미지수가 81 × 41 로 늘어 계산 "
            "시간을 재고, 크면 $z$ 방향 고유함수 전개로 줄인다.",
        ],
        "equations": [
            ("2-D Reynolds (평면막, $s$–$z$)", REYNOLDS_2D),
            ("단차 면 (Hamrock 식 8-60): 압력·유량 연속", STEP_MATCH),
            ("관성 확인 (U 0.54 m/s, h 1 µm, L 2.4 mm)", REDUCED_RE),
        ],
        "table": [
            ["항목", "값 · 상태"],
            ["단 사이 띠의 압력", "리세스 4.0 MPa (사용자 확인, 2026-10-09)"],
            ["부시 위·아래 끝 ($z$ = 0, $H$) 압력", "리세스 4.0 MPa 로 가정 — 확인 필요"],
            ["윤활유 밀도 ρ (Re* 계산용)", "970 kg/m³ 가정 (POE VG68 일반값)"],
            ["격자", "$s$ 81 × $z$ 41 (단 띠 각 9 절점 이상)"],
        ],
    },
    {
        "title": TITLE + "(2) 저널 2-D Reynolds",
        "subtitle": "문제 상황과 참고한 논문",
        "paras": [
            "문제 상황 — 크랭크 핀–롤러 보어 저널은 폭 대 지름 비 L/D = 21/28.24 = 0.744 인데, 축 방향 "
            "유동만 남기는 Ocvirk 짧은 베어링 식으로 풀고 있다. 같은 조건의 2-D 유한 길이 해보다 하중을 "
            "1.2 배 (편심비 ε = e/c = 0.1) – 3.8 배 (ε = 0.9) 크게 주므로 (아래 그림), 저널 편심과 저널 "
            "손실이 작게 나온다. 궤도에서는 squeeze 가 막 힘의 대부분을 만든다.",
            "참고한 논문 — Childs et al. 은 짧은 베어링이 하중 방향은 맞지만 크기를 크게 주고 고편심에서 "
            "오차가 급증한다고 밝히고, 저널 운동을 회전 좌표의 순수 squeeze 로 보아 막 힘을 squeeze 속도와 "
            "임피던스 (impedance) 의 곱으로 쓰는 유한 길이 식을 준다. Raimondi & Boyd 는 Reynolds 경계 "
            "유한 길이 해를 L/D = ∞, 1, ½, ¼ 표와 보간식으로 준다.",
        ],
        "figure": (ROOT / "results/journal_2d/sommerfeld_vs_eps.png", 2.6),
        "caption": "정상 하중, L/D 0.744: Sommerfeld 수 S = (R/C)²μN/P (작을수록 고하중). "
        "2-D 해는 Raimondi & Boyd 보간과 0.7 % 이내",
        "table": [
            ["논문", "원문에서 확인한 내용", "쪽"],
            [
                "Childs, Moes, van Leeuwen, J. Lubr. Technol. (Trans. ASME), April 1977, 198–214",
                "“the Ocvirk model ... predicts an erroneously large magnitude. The error in the "
                "magnitude increases sharply for high eccentricity ratios”. 순수 squeeze 속도 식 (5), "
                "유한 길이 π 막 임피던스 식 (29)–(33), 평형 궤적에서 수치해 대비 0.1 % 미만",
                "199, 200, 202, 214",
            ],
            [
                "Raimondi & Boyd, ASLE Trans. 1 (1958) I–III, 159–209",
                "압력이 음이 되지 않는 Reynolds 경계 (III), 표 2 의 S·φ (L/D = ∞, 1, ½, ¼), "
                "L/D 보간식 [2] (II). 이번 2-D 해: L/D 1, ½ 에서 S 오차 1.4 % 이내",
                "III 197, 200; II 178",
            ],
        ],
    },
    {
        "title": TITLE + "(2) 저널 2-D Reynolds",
        "subtitle": "구현 방법",
        "paras": [
            "구현 방법 — 저널 힘 함수의 Ocvirk 식을 Childs 의 유한 길이 π 막 임피던스로 바꾼다. 상태 "
            "($\\b{e}_{j}$, $\\b{ė}_{j}$) 에서 squeeze 속도 $\\b{V}_{s}$ 를 만들고 (식 5, $ω̄$ = 핀과 보어의 "
            "평균 각속도 = 현재의 Ω), ε 와 α 로 임피던스 W 를 구해 막 힘을 쓴다 (식 29–33). 격자가 "
            "없고 계산량은 Ocvirk 의 약 1.7 배다.",
            "검증 — Childs 의 0.1 % 오차는 정상 하중의 평형 궤적에서만 확인된 값이고, 우리 궤도는 "
            "squeeze 가 지배한다. 그래서 ① 정상 하중: Raimondi & Boyd 표·보간 ② 동하중: 이번 2-D 해와 "
            "squeeze 비율별 비교 ③ L/D → 0 에서 Ocvirk 와 일치를 확인하고, 오차가 크면 2-D 해로 만든 "
            "보정표를 쓴다.",
        ],
        "equations": [
            ("식 (5): 순수 squeeze 속도 (Childs, p. 200)", SQUEEZE_V),
            ("식 (24): 임피던스로 쓴 막 힘", FORCE_W),
            ("식 (31): 유한 길이 π 막 임피던스 크기 (p. 202)", W_FINITE),
        ],
        "table": [
            ["방법", "동하중 (squeeze)", "계산량", "판단"],
            ["Ocvirk 짧은 베어링 (현재)", "가능", "1", "L/D 0.744 에서 하중 1.2–3.8 배"],
            [
                "Childs 유한 길이 π 임피던스",
                "가능 (squeeze 속도로 통일)",
                "약 1.7 (p. 204)",
                "채택, 동하중 오차는 2-D 해로 확인",
            ],
            ["2-D Reynolds 직접 풀이", "가능", "가장 큼 (측정 예정)", "검증 기준, 보정표 생성"],
            ["Reason & Narang 결합 근사", "정상 하중만 (p. 442)", "≈ 1", "제외"],
        ],
    },
]

# ---- slide assembly -----------------------------------------------------------------------------


def keep_only(prs, number: int) -> None:
    ids = prs.slides._sldIdLst
    for k, sid in reversed(list(enumerate(list(ids), 1))):
        if k != number:
            prs.part.drop_rel(sid.rId)
            ids.remove(sid)


def clone_text_slide(prs, source):
    """Same layout, same title/body/number placeholders (text only, so no relationships)."""

    new = prs.slides.add_slide(source.slide_layout)
    tree = new.shapes._spTree
    for el in list(tree)[2:]:
        tree.remove(el)
    for sh in source.shapes:
        tree.append(copy.deepcopy(sh._element))
    return new


def fill_paragraph(para, text: str, size: float) -> None:
    for r in list(para.runs):
        r._r.getparent().remove(r._r)
    D.fill_runs(para, D.rich(text), size)


def set_title(slide, text: str) -> None:
    title = next(s for s in slide.shapes if s.name == "Title 1")
    para = title.text_frame.paragraphs[0]
    runs = para.runs
    runs[0].text = text
    for extra in runs[1:]:
        extra._r.getparent().remove(extra._r)


def set_body(slide, subtitle: str, paras: list[str]) -> None:
    body = next(s for s in slide.shapes if s.name == "Content Placeholder 2")
    body.left, body.top, body.width, body.height = (
        Inches(0.22),
        Inches(0.74),
        Inches(12.9),
        Inches(3.3),
    )
    tps = body.text_frame.paragraphs
    fill_paragraph(tps[0], subtitle, 20)
    template = copy.deepcopy(tps[1]._p)
    for extra in tps[1:]:
        extra._p.getparent().remove(extra._p)
    for text in paras:
        body.text_frame._txBody.append(copy.deepcopy(template))
        para = body.text_frame.paragraphs[-1]
        fill_paragraph(para, text, 14)
        para.space_before = Pt(6)


def add_table(slide, rows, x, y, widths, size=10.5):
    shape = slide.shapes.add_table(len(rows), len(rows[0]), Inches(x), Inches(y),
                                   Inches(sum(widths)), Inches(0.3 * len(rows)))  # fmt: skip
    table = shape.table
    for c, w in enumerate(widths):
        table.columns[c].width = Inches(w)
    for r, row in enumerate(rows):
        for c, text in enumerate(row):
            cell = table.cell(r, c)
            cell.margin_left = cell.margin_right = Inches(0.05)
            cell.margin_top = cell.margin_bottom = Inches(0.02)
            V4.set_cell(cell, text, size)
    shape.name = "근거 표"
    return shape


def build(prs, slide, spec) -> None:
    set_title(slide, spec["title"])
    set_body(slide, spec["subtitle"], spec["paras"])
    if "figure" in spec:
        path, height = spec["figure"]
        pic = D.picture(slide, path, 0.4, 3.5, h=height, name="그림")
        width = pic.width / 914400
        D.text_box_in(slide, 0.4, 3.5 + height + 0.02, width, 0.3, [D.rich(spec["caption"])],
                      size=10, color=D.GREY, name="그림 설명")  # fmt: skip
        x = 0.4 + width + 0.25
        rest = 13.0 - x
        cols = [rest * 0.30, rest * 0.56, rest * 0.14]
        add_table(slide, spec["table"], x, 3.6, cols)
    else:
        y = 3.5
        for label, eq in spec["equations"]:
            D.text_box_in(slide, 0.4, y, 6.4, 0.26, [D.rich(label)], size=11, color=D.GREY,
                          name="수식 설명")  # fmt: skip
            entry = mathtype_ole.cached(mml(eq))
            _, h = mathtype_ole.add_equation(slide, entry, 0.5, y + 0.27, EQ_PT, name="수식")
            y += 0.27 + h + 0.12
        widths = [2.3, 4.0] if len(spec["table"][0]) == 2 else [1.95, 1.65, 1.2, 1.6]
        add_table(slide, spec["table"], 6.6, 3.6, widths)


def main() -> int:
    equations = [mml(eq) for spec in SLIDES for _, eq in spec.get("equations", [])]
    mathtype_ole.convert_pending(equations)

    prs = Presentation(str(SRC))
    keep_only(prs, TEMPLATE_SLIDE)
    template = prs.slides[0]
    for sh in list(template.shapes):
        if sh.name not in {"Title 1", "Content Placeholder 2", "Slide Number Placeholder 3"}:
            V4.remove(sh)
    slides = [template] + [clone_text_slide(prs, template) for _ in SLIDES[1:]]
    for slide, spec in zip(slides, SLIDES, strict=True):
        build(prs, slide, spec)
    prs.save(str(OUT))
    print(f"wrote {OUT.relative_to(ROOT)} ({len(SLIDES)} slides)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
