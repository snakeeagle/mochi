"""One new slide after p.17 of the hand-edited deck: why the model is integrated with BDF.

User request (2026-10-11): (1) a stiff example ODE where BDF stays accurate/stable and the
explicit schemes do not, (2) evidence that the compressor 9-DOF model is stiff, shown as a
time history of the 9 DOF, (3) the method in at most four steps after the reference SciPy's
``BDF`` cites -- G. D. Byrne & A. C. Hindmarsh, "A polyalgorithm for the numerical solution
of ordinary differential equations", ACM TOMS 1(1), 71-101, 1975
(``docs/references/BDF.pdf``): predictor (eq. 2.4), BDF corrector (eq. 2.3/2.22), modified
Newton / chord iteration with P = I - (h/l_1) J (eq. 2.23-2.25), local-error estimate and
step/order selection (sec. 2.3).

The user's file ``docs/decks/resulting_file_hand_editting.pptx`` is NOT written (standing
rule, 2026-10-10). The script reads a copy of it and saves the whole deck with the new slide
as p.18 to ``docs/decks/resulting_file_hand_editting_p18_bdf.pptx``.

Figures and numbers come from ``scripts/make_bdf_stiffness_figures.py`` (which reads the
cache written by ``scripts/bdf_stiffness_compressor.py``).

Run with the sandbox off (Word COM converts the MathML to MathType)::

    python scripts/make_bdf_stiffness_slide.py [source.pptx]
"""

from __future__ import annotations

import json
import shutil
import sys
import tempfile
from pathlib import Path

from pptx import Presentation
from pptx.enum.shapes import MSO_SHAPE
from pptx.enum.text import MSO_ANCHOR, PP_ALIGN

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

import make_swing_bush_deck as D  # noqa: E402
import mathtype_ole  # noqa: E402

DECK = ROOT / "docs/decks/resulting_file_hand_editting.pptx"
OUT = ROOT / "docs/decks/resulting_file_hand_editting_p18_bdf.pptx"
FIGS = ROOT / "results/integrator_stiffness"
AFTER = 17  # the new slide becomes p.18
EQ_PT = 11.0

GAP = '<mspace width="0.6em"/>'


def up(word: str) -> str:
    return f'<mi mathvariant="normal">{word}</mi>'


def bold(letter: str) -> str:
    return f'<mi mathvariant="bold">{letter}</mi>'


S = bold("s")
F = bold("f")
S_N1 = f"<msub>{S}<mrow><mi>n</mi><mo>+</mo><mn>1</mn></mrow></msub>"
T_N1 = "<msub><mi>t</mi><mrow><mi>n</mi><mo>+</mo><mn>1</mn></mrow></msub>"
DT = f"{up('Δ')}<mi>t</mi>"

#: Step 2 (B&H eq. 2.3): the BDF corrector, implicit in s_{n+1}.
EQ_BDF = (
    "<munderover><mo>∑</mo><mrow><mi>j</mi><mo>=</mo><mn>0</mn></mrow><mi>k</mi></munderover>"
    f"<msub><mi>a</mi><mi>j</mi></msub><msub>{S}<mrow><mi>n</mi><mo>+</mo><mn>1</mn><mo>−</mo>"
    f'<mi>j</mi></mrow></msub><mo>=</mo>{DT}<mspace width="0.2em"/>{F}<mo>(</mo>{T_N1}<mo>,</mo>'
    f"{S_N1}<mo>)</mo>"
)
#: Step 3 (B&H eq. 2.23-2.24): chord Newton with the frozen Jacobian.
EQ_NEWTON = (
    f"<mo>(</mo><mi>I</mi><mo>−</mo><mi>c</mi><mi>J</mi><mo>)</mo>{up('Δ')}{S}<mo>=</mo>"
    f"<mo>−</mo>{bold('G')}<mo>,</mo>{GAP}<mi>J</mi><mo>=</mo>"
    f"<mfrac><mrow><mo>∂</mo>{F}</mrow><mrow><mo>∂</mo>{S}</mrow></mfrac>"
)
#: Step 4 (B&H sec. 2.3): local error from the predictor-corrector difference.
EQ_ERROR = (
    f"<mi>E</mi><mo>=</mo><msub><mi>C</mi><mi>k</mi></msub><mrow><mo>‖</mo>{S_N1}<mo>−</mo>"
    f"<msubsup>{S}<mrow><mi>n</mi><mo>+</mo><mn>1</mn></mrow><mo>*</mo></msubsup><mo>‖</mo></mrow>"
    "<mo>≤</mo><mn>1</mn>"
)
EQUATIONS = {"bdf": EQ_BDF, "newton": EQ_NEWTON, "error": EQ_ERROR}


def mml(body: str) -> str:
    return f'<math xmlns="http://www.w3.org/1998/Math/MathML">{body}</math>'


def step_box(slide, x, y, w, h, head, body, eq_key=None):
    box = D.box_in(
        slide,
        x,
        y,
        w,
        h,
        shape=MSO_SHAPE.ROUNDED_RECTANGLE,
        fill=D.WHITE,
        name=f"BDF 단계 {head[0]}",
    )
    box.adjustments[0] = 0.06
    D.text_box_in(
        slide, x + 0.1, y + 0.06, w - 0.2, 0.28, [D.rich(head)], size=14, name="단계 제목"
    )
    D.text_box_in(slide, x + 0.1, y + 0.36, w - 0.2, 0.6, [D.rich(body)], size=12, name="단계 설명")
    for r in slide.shapes[-2].text_frame.paragraphs[0].runs:
        r.font.bold = True
    if eq_key:
        entry = mathtype_ole.cached(mml(EQUATIONS[eq_key]))
        if entry is None:
            raise RuntimeError(f"equation {eq_key} was not converted")
        mathtype_ole.add_equation(slide, entry, x + 0.15, y + 0.78, EQ_PT, name=f"수식 {eq_key}")


def _sci(x: float) -> str:
    """1.2e+08 -> 1.2×10^8 in the rich() markup."""

    mant, exp = f"{x:.1e}".split("e")
    return f"{mant}×10$^{{{int(exp)}}}$"


def captions(n: dict) -> list[str]:
    tau_fast = 1.0 / n["lambda_fast"]
    return [
        r"$\b{y}'$ = $A\b{y}$, $λ$ = −1, −1000 (Byrne & Hindmarsh 식 1.4): "
        "explicit Euler·RK4 는 발산, BDF 는 오차 유지",
        "수렴 궤도 위 한 상태에서 9 DOF 속도 교란 → "
        f"{tau_fast * 1e9:.2f} ns ~ 0.1 ms 에 감쇠. 운동 주기 $T$ = {n['period'] * 1e3:.0f} ms",
        f"RK45 는 $Δt$ ≈ {n['rk_limit_dt'] * 1e9:.2f} ns 에 묶여 "
        rf"$\b{{f}}$ {n['rk_evals']:,} 회로 {n['rk_reached'] * 1e6:.2f} µs, "
        f"BDF 는 {n['bdf_win_nfev']} 회로 {n['rk_span'] * 1e6:.0f} µs",
    ]


def summary_text(n: dict) -> str:
    return (
        "Stiffness ratio $S$ = max|Re $λ$| / min|Re $λ$| (가장 빠른·느린 모드의 시간 척도 비): "
        f"예제 10$^{{3}}$, 압축기 {_sci(n['stiffness_ratio'])} → explicit 은 "
        f"$Δt$ ≲ {n['rk_limit_dt'] * 1e9:.1f} ns, BDF 는 운동 시간 척도의 $Δt$ 로 진행"
    )


def build(prs, numbers: dict) -> None:
    layout = next(lay for lay in prs.slide_layouts if lay.name == "Title Subtitle Content")
    slide = D.new_slide(
        prs,
        layout,
        "4. 수치해석 모델 구축 – 시간 차분 방법 선정 (stiff ODE)",
        "Stiff 운동방정식: explicit 방법은 $Δt$ 가 가장 빠른 모드에 묶임 → implicit BDF 사용",
    )
    D.white_titles(slide)

    heads = [
        "① 예제 stiff ODE: 고정 $Δt$ = 3 ms",
        "② 압축기 9-DOF: 속도 교란 응답",
        "② 압축기 9-DOF: 같은 상태에서 $Δt$",
    ]
    pics = ["toy_fixed_step_error.png", "compressor_kick_response.png", "compressor_step_size.png"]
    caps = captions(numbers)
    w = 4.15
    for k in range(3):
        x = 0.25 + k * (w + 0.2)
        D.text_box_in(slide, x, 1.22, w, 0.3, [D.rich(heads[k])], size=14, name="그림 제목")
        for r in slide.shapes[-1].text_frame.paragraphs[0].runs:
            r.font.bold = True
        D.picture(slide, FIGS / pics[k], x, 1.5, w=w, name=f"그림 {k + 1}")
        D.text_box_in(
            slide, x, 4.4, w, 0.4, [D.rich(caps[k])], size=11, color=D.GREY, name="그림 설명"
        )

    D.text_box_in(
        slide,
        0.25,
        4.84,
        12.8,
        0.3,
        [
            D.rich(
                "③ BDF (Backward Differentiation Formula) 계산 방법 "
                "(Byrne & Hindmarsh, ACM Trans. Math. Softw., 1975 — SciPy BDF 의 참고문헌)"
            )
        ],
        size=14,
        name="방법 제목",
    )
    for r in slide.shapes[-1].text_frame.paragraphs[0].runs:
        r.font.bold = True
    steps = [
        (
            "1. 예측 (predictor)",
            "과거 해 $\\b{s}_{n}, …, \\b{s}_{n−k}$ 를 지나는 다항식을 $t_{n+1}$ 로 외삽 → "
            "$\\b{s}^{*}_{n+1}$ ($\\b{f}$ 평가 없음)",
            None,
        ),
        (
            "2. BDF 보정식 (corrector)",
            "다항식 기울기가 $t_{n+1}$ 의 운동방정식을 만족. "
            "미지수 $\\b{s}_{n+1}$ 가 양변에 → implicit",
            "bdf",
        ),
        (
            "3. 수정 Newton 반복 (chord)",
            "잔차 $\\b{G}$ = 0 을 Newton 으로 풀이. $J$ 와 LU 분해는 여러 스텝 재사용",
            "newton",
        ),
        (
            "4. 오차 판정과 $Δt$, 차수 $k$ 조정",
            "통과하면 채택, 아니면 $Δt$ 축소. 차수 $k$ = 1–5 중 $Δt$ 가 가장 큰 쪽 선택",
            "error",
        ),
    ]
    bw, gap = 3.1, 0.13
    for k, (head, body, eq) in enumerate(steps):
        step_box(slide, 0.25 + k * (bw + gap), 5.14, bw, 1.25, head, body, eq)
        if k:
            D.box_in(
                slide,
                0.25 + k * (bw + gap) - gap,
                5.14 + 0.55,
                gap,
                0.1,
                shape=MSO_SHAPE.RIGHT_ARROW,
                fill=D.BLACK,
                line=None,
                name="화살표",
            )

    summary = D.text_box_in(
        slide, 0.25, 6.43, 12.8, 0.5, [D.rich(summary_text(numbers))], size=16, name="요약 문장"
    )
    summary.text_frame.vertical_anchor = MSO_ANCHOR.TOP
    summary.text_frame.paragraphs[0].alignment = PP_ALIGN.LEFT
    D.move_slide(prs, slide, AFTER)


def main(argv: list[str]) -> int:
    numbers = json.loads((FIGS / "compressor_numbers.json").read_text(encoding="utf-8"))
    mathtype_ole.convert_pending([mml(body) for body in EQUATIONS.values()])

    src = Path(argv[0]) if argv else DECK
    with tempfile.TemporaryDirectory() as tmp:
        copy = Path(tmp) / "source.pptx"
        shutil.copyfile(src, copy)  # read-only use of the user's file
        prs = Presentation(str(copy))
        n_before = len(prs.slides)
        build(prs, numbers)
        prs.save(str(OUT))
    print(f"wrote {OUT.relative_to(ROOT)}: {n_before} -> {n_before + 1} slides, new p.{AFTER + 1}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
