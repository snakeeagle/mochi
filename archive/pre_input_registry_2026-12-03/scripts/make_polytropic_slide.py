"""One-slide copy: the chamber-pressure polytropic model explained (user, 2026-10-09).

The user asked for the provenance of the polytropic exponent n, what "const" stands for and which
refrigerant it assumes, and how the polytropic law follows from the isentropic one -- in the
format of the chamber-pressure slide (p.11 of ``resulting_file_hand_editting.pptx``): 20 pt
subtitle, 14 pt bullets under it, equations as MathType objects. p.11 has no room left, so this
builds a **new slide in p.11's format** ("챔버 압력 (2)") in a single-slide copy; p.11 itself is
not touched.

Numbers are CoolProp 8.0 HEOS for R410A (re-run 2026-10-09; the code keeps them hard-coded,
``mochi.common.chamber.DEFAULT_POLYTROPIC_EXPONENT`` and PHYSICS.md 3.2):

* port pressures 0.82 / 3.24 MPa = dew points 0.85 / 52.5 C;
* suction (saturated vapour): rho 31.43 kg/m^3, Z = 0.831, gamma = cp/cv = 1.376, local
  isentropic exponent k = rho c^2 / p = 1.103;
* endpoint exponent of the isentrope 0.82 -> 3.24 MPa: 1.0644 saturated, 1.0704 at 5 K
  superheat, 1.0752 at 10 K, 1.0828 at 20 K -> n = 1.07.

Run with the sandbox off (Word COM converts the MathML to MathType)::

    python scripts/make_polytropic_slide.py
"""

from __future__ import annotations

import copy
import sys
from pathlib import Path

from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT))

import apply_review_v4 as V4  # noqa: E402
import make_swing_bush_deck as D  # noqa: E402
import mathtype_ole  # noqa: E402

SRC = ROOT / "docs/decks/swing_bush_work/baseline/resulting_file_hand_editting_2026-10-09_1635.pptx"
OUT = ROOT / "docs/decks/resulting_file_hand_editting_p11_polytropic.pptx"
KEEP = 11
EQ_PT = 16.0

SUBTITLE = "Polytropic 모델 — 지수 $n$ 의 출처, const 의 의미, isentropic 관계에서의 유도"
BULLETS = [
    "냉매는 R410A. 물성은 CoolProp (오픈소스 냉매 물성 라이브러리) 의 HEOS (Helmholtz "
    "Equation of State, 실기체 상태방정식) 로 계산 — 흡입 0.82 MPa, 토출 3.24 MPa 는 "
    "각각 이슬점 0.85 °C, 52.5 °C 의 포화압",
    "const 의 의미: 압축실이 닫히는 순간 ($θ$ = 27.7°) 갇힌 가스의 상태. R410A 포화 증기, "
    "$p_{suc}$ = 0.82 MPa, 밀도 31.4 kg/m³, 체적 $V_{0}$ — 질량이 일정하므로 ⑤ 의 "
    "const = $p_{suc}V_{0}^{n}$",
    "① 이상기체의 단열 가역 (isentropic) 과정: 에너지식에 $pv = RT$ 를 넣으면 ② "
    "$pv^{γ}$ = const. 비열비 (heat capacity ratio) $γ = c_{p}/c_{v}$",
    "③ 실기체: 등엔트로피 지수 (isentropic exponent) $k$ 는 $γ$ 에 등온 압축 항을 곱한 값. "
    "R410A 흡입 상태는 $γ$ = 1.38 이지만 압축률 인자 (compressibility factor) "
    "$Z = pv/RT$ = 0.83 (이상기체 1 대비 실제 부피 비) 로 포화선에 가까워 $k$ = 1.10 으로 "
    "작아진다",
    "④ 지수 $n$: 흡입 상태에서 3.24 MPa 까지 실기체 등엔트로피 경로의 양 끝을 $pv^{n}$ = "
    "const 로 맞춘 유효값. 포화 흡입 1.064, 과열 5 K 1.070, 10 K 1.075 → $n$ = 1.07",
    "즉 $n$ 은 단열 가역 압축을 실기체로 계산한 값이다 ($n$ = 1 이면 등온, $n = k$ 이면 "
    "등엔트로피). 열전달·누설은 $n$ 에 넣지 않았다",
    "검증: 같은 경로의 엔탈피 상승 $Δh_{s}$ = 37.67 kJ/kg 와 P–V 선도 일 / 질량 = "
    "37.8 kJ/kg 이 0.4 % 일치",
]

#: (label, MathML body). MathType sets every <mi> italic unless mathvariant="normal", so the
#: descriptive words (const, suc, dis, ln) and the differential d are marked upright.
D_ = '<mi mathvariant="normal">d</mi>'
GAP = '<mspace width="1em"/>'


def up(word: str) -> str:
    return f'<mi mathvariant="normal">{word}</mi>'


P_SUC = f"<msub><mi>p</mi>{up('suc')}</msub>"
P_DIS = f"<msub><mi>p</mi>{up('dis')}</msub>"
DPDV = (
    "<mrow><mo>(</mo><mfrac><mrow><mo>∂</mo><mi>p</mi></mrow><mrow><mo>∂</mo><mi>v</mi></mrow>"
    "</mfrac><mo>)</mo></mrow>"
)
EQUATIONS = [
    (
        "① 이상기체 등엔트로피 (d$s$ = 0)",
        f"<mi>T</mi>{D_}<mi>s</mi><mo>=</mo><msub><mi>c</mi><mi>v</mi></msub>{D_}<mi>T</mi>"
        f"<mo>+</mo><mi>p</mi>{D_}<mi>v</mi><mo>=</mo><mn>0</mn><mo>,</mo>{GAP}"
        "<mi>p</mi><mi>v</mi><mo>=</mo><mi>R</mi><mi>T</mi>",
    ),
    (
        "② 적분하면",
        f"<mi>p</mi><msup><mi>v</mi><mi>γ</mi></msup><mo>=</mo>{up('const')}<mo>,</mo>{GAP}"
        "<mi>γ</mi><mo>=</mo><mfrac><msub><mi>c</mi><mi>p</mi></msub>"
        "<msub><mi>c</mi><mi>v</mi></msub></mfrac>",
    ),
    (
        "③ 실기체 등엔트로피 지수",
        "<mi>k</mi><mo>≡</mo><mo>−</mo><mfrac><mi>v</mi><mi>p</mi></mfrac>"
        f"<msub>{DPDV}<mi>s</mi></msub><mo>=</mo><mi>γ</mi>"
        "<mrow><mo>[</mo><mo>−</mo><mfrac><mi>v</mi><mi>p</mi></mfrac>"
        f"<msub>{DPDV}<mi>T</mi></msub><mo>]</mo></mrow>",
    ),
    (
        "④ 유효 지수 (등엔트로피 경로 양 끝, $s_{2} = s_{1}$)",
        f"<mi>n</mi><mo>=</mo><mfrac><mrow>{up('ln')}<mo>(</mo>{P_DIS}<mo>/</mo>{P_SUC}<mo>)</mo>"
        f"</mrow><mrow>{up('ln')}<mo>(</mo><msub><mi>v</mi><mn>1</mn></msub><mo>/</mo>"
        "<msub><mi>v</mi><mn>2</mn></msub><mo>)</mo></mrow></mfrac><mo>=</mo><mn>1.07</mn>",
    ),
    (
        "⑤ 챔버 압력 (11쪽 표의 압축 구간)",
        f"<mi>p</mi><msup><mi>V</mi><mi>n</mi></msup><mo>=</mo>{P_SUC}"
        f"<msubsup><mi>V</mi><mn>0</mn><mi>n</mi></msubsup><mo>=</mo>{up('const')}{GAP}<mo>⇒</mo>{GAP}"
        "<msub><mi>p</mi><mi>c</mi></msub><mo>(</mo><mi>θ</mi><mo>)</mo><mo>=</mo>"
        f"{P_SUC}<msup><mrow><mo>(</mo><mfrac><msub><mi>V</mi><mn>0</mn></msub>"
        "<mrow><msub><mi>V</mi><mi>c</mi></msub><mo>(</mo><mi>θ</mi><mo>)</mo></mrow></mfrac>"
        "<mo>)</mo></mrow><mi>n</mi></msup>",
    ),
]


def mml(body: str) -> str:
    return f'<math xmlns="http://www.w3.org/1998/Math/MathML">{body}</math>'


def keep_only(prs, number: int) -> None:
    ids = prs.slides._sldIdLst
    for k, sid in reversed(list(enumerate(list(ids), 1))):
        if k != number:
            prs.part.drop_rel(sid.rId)
            ids.remove(sid)


def fill_paragraph(para, text: str, size: float) -> None:
    for r in list(para.runs):
        r._r.getparent().remove(r._r)
    D.fill_runs(para, D.rich(text), size)


def main() -> int:
    mathtype_ole.convert_pending([mml(body) for _, body in EQUATIONS])

    prs = Presentation(str(SRC))
    keep_only(prs, KEEP)
    slide = prs.slides[0]
    keep = {"Title 1", "Content Placeholder 2", "Slide Number Placeholder 3"}
    for sh in list(slide.shapes):
        if sh.name not in keep:
            V4.remove(sh)

    title = next(s for s in slide.shapes if s.name == "Title 1")
    if not V4.para_replace(title, "챔버 압력", "챔버 압력 (2) Polytropic 모델"):
        raise ValueError("title text not found")

    body = next(s for s in slide.shapes if s.name == "Content Placeholder 2")
    body.left, body.top, body.width, body.height = (
        Inches(0.22),
        Inches(0.74),
        Inches(7.3),
        Inches(6.2),
    )
    paras = body.text_frame.paragraphs
    fill_paragraph(paras[0], SUBTITLE, 20)
    template = copy.deepcopy(paras[1]._p)
    for extra in paras[1:]:
        extra._p.getparent().remove(extra._p)
    for text in BULLETS:
        p = copy.deepcopy(template)
        body.text_frame._txBody.append(p)
        fill_paragraph(body.text_frame.paragraphs[-1], text, 14)

    # equations on the right, each under a 12 pt label
    x, y = 7.75, 1.0
    for k, (label, eq) in enumerate(EQUATIONS):
        D.text_box_in(
            slide, x, y, 5.3, 0.28, [D.rich(label)], size=12, color=D.GREY, name="수식 설명"
        )
        entry = mathtype_ole.cached(mml(eq))
        if entry is None:
            raise RuntimeError(f"equation {k} was not converted")
        _, h = mathtype_ole.add_equation(
            slide, entry, x + 0.1, y + 0.3, EQ_PT, name=f"수식 {k + 1}"
        )
        y += 0.3 + h + 0.22

    prs.save(str(OUT))
    print(f"wrote {OUT.relative_to(ROOT)} (equations end at y = {y:.2f} in)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
