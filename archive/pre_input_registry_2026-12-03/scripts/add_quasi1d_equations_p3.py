"""Add the quasi-1-D flat-film equations to p.3 of the improvement deck (user, 2026-10-09).

p.3 of ``model_improvement_stepped_vane_journal_2d.pptx`` carries the user's own drawing of the
stepped-vane domain (1-D Reynolds on the full-thickness part, short bearing on the two ledges,
4 MPa at the step). This script only adds, to the right of that drawing, the implementation as
MathType equations with 11 pt labels -- every existing shape is kept as the user left it, and
the deck is backed up first and a re-run rebuilds from that backup. Re-running ``make_improvement_slides.py`` would lose the user's p.3,
so the equations live here.

The scheme (scratchpad comparison at BDC, steady wedge: within 0.2 % of a 2-D finite-volume
reference, where 1-D over the full height H is +139 % and 1-D with the band at 4 MPa +53 %):

* full-thickness part s_step <= s <= L_f: 1-D Reynolds in s, p(s_step) = p_rec, p(L_f) = p_ch;
* ledges 0 <= s < s_step: at each s a short strip in z, p = p_rec on both z edges,
  p = p_rec + G(s) z (z - b), G = (6 mu U dh/ds + 12 mu dh/dt) / (2 h^3); no s condition;
* s-diffusion on the ledges is ~ (b / s_step)^2 = (2.4 / 8.1)^2 = 0.09 of the z-diffusion.

Run with the sandbox off (Word COM converts the MathML to MathType)::

    python scripts/add_quasi1d_equations_p3.py
"""

from __future__ import annotations

import shutil
import sys
from pathlib import Path

from pptx import Presentation

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT))

import make_swing_bush_deck as D  # noqa: E402
import mathtype_ole  # noqa: E402

DECK = ROOT / "docs/decks/model_improvement_stepped_vane_journal_2d.pptx"
BACKUP = ROOT / "docs/decks/swing_bush_work/baseline/model_improvement_2026-10-09_pre_p3_equations.pptx"
COPY = ROOT / "docs/decks/model_improvement_stepped_vane_journal_2d_p3eq.pptx"
SLIDE = 3
EQ_PT = 14.0
X, Y0 = 5.0, 0.95

GAP = '<mspace width="1em"/>'
H3 = "<msup><mi>h</mi><mn>3</mn></msup>"


def up(word: str) -> str:
    return f'<mi mathvariant="normal">{word}</mi>'


def sub(base: str, word: str) -> str:
    return f"<msub><mi>{base}</mi>{up(word)}</msub>"


def mml(body: str) -> str:
    return f'<math xmlns="http://www.w3.org/1998/Math/MathML">{body}</math>'


def d_by(f: str, x: str, order: str = "") -> str:
    num = f"<msup><mo>∂</mo><mn>{order}</mn></msup>" if order else "<mo>∂</mo>"
    den = f"<mo>∂</mo><msup>{x}<mn>{order}</mn></msup>" if order else f"<mo>∂</mo>{x}"
    return f"<mfrac><mrow>{num}{f}</mrow><mrow>{den}</mrow></mfrac>"


P_REC, P_CH = sub("p", "rec"), sub("p", "ch")
S_STEP, L_F = sub("s", "step"), "<msub><mi>L</mi><mi>f</mi></msub>"
SOURCE = (
    f"<mn>6</mn><mi>μ</mi><mi>U</mi>{d_by('<mi>h</mi>', '<mi>s</mi>')}"
    f"<mo>+</mo><mn>12</mn><mi>μ</mi>{d_by('<mi>h</mi>', '<mi>t</mi>')}"
)
G_S = "<mi>G</mi><mo>(</mo><mi>s</mi><mo>)</mo>"
STRIP = (
    f"<mrow><mo>(</mo>{P_REC}<mi>b</mi><mo>−</mo><mi>G</mi>"
    "<mfrac><msup><mi>b</mi><mn>3</mn></msup><mn>6</mn></mfrac><mo>)</mo></mrow>"
)

EQUATIONS = [
    (
        "① 전체 두께 구간 ($s_{step}$ ≤ $s$ ≤ $L_{f}$): $s$ 방향 1-D Reynolds, $z$ 에 무관",
        f"{d_by('', '<mi>s</mi>')}<mrow><mo>(</mo>{H3}{d_by('<mi>p</mi>', '<mi>s</mi>')}<mo>)</mo>"
        f"</mrow><mo>=</mo>{SOURCE}<mo>,</mo>{GAP}<mi>p</mi><mo>(</mo>{S_STEP}<mo>)</mo><mo>=</mo>"
        f"{P_REC}<mo>,</mo>{GAP}<mi>p</mi><mo>(</mo>{L_F}<mo>)</mo><mo>=</mo>{P_CH}",
    ),
    (
        "② 단 띠 (0 ≤ $s$ < $s_{step}$): 각 $s$ 에서 $z$ 방향 short bearing, $s$ 방향 경계조건 없음",
        f"{H3}{d_by('<mi>p</mi>', '<mi>z</mi>', '2')}<mo>=</mo>{SOURCE}<mo>,</mo>{GAP}"
        f"<mi>p</mi><mo>(</mo><mi>s</mi><mo>,</mo><mn>0</mn><mo>)</mo><mo>=</mo>"
        f"<mi>p</mi><mo>(</mo><mi>s</mi><mo>,</mo><mi>b</mi><mo>)</mo><mo>=</mo>{P_REC}",
    ),
    (
        "③ 닫힌 해 (띠 폭 $b$ = 2.4 mm, 격자 없음)",
        f"<mi>p</mi><mo>(</mo><mi>s</mi><mo>,</mo><mi>z</mi><mo>)</mo><mo>=</mo>{P_REC}<mo>+</mo>"
        f"{G_S}<mi>z</mi><mo>(</mo><mi>z</mi><mo>−</mo><mi>b</mi><mo>)</mo><mo>,</mo>{GAP}"
        f"{G_S}<mo>=</mo><mfrac><mrow>{SOURCE}</mrow><mrow><mn>2</mn>{H3}</mrow></mfrac>",
    ),
    (
        "④ $s$ 방향 확산 무시 근거: 확산 항의 비",
        f"<mfrac><mrow>{d_by('', '<mi>s</mi>')}<mo>(</mo>{H3}{d_by('<mi>p</mi>', '<mi>s</mi>')}"
        f"<mo>)</mo></mrow><mrow>{d_by('', '<mi>z</mi>')}<mo>(</mo>{H3}"
        f"{d_by('<mi>p</mi>', '<mi>z</mi>')}<mo>)</mo></mrow></mfrac><mo>∼</mo>"
        f"<msup><mrow><mo>(</mo><mfrac><mi>b</mi>{S_STEP}</mfrac><mo>)</mo></mrow><mn>2</mn></msup>"
        "<mo>=</mo><msup><mrow><mo>(</mo><mfrac><mn>2.4</mn><mn>8.1</mn></mfrac><mo>)</mo></mrow>"
        "<mn>2</mn></msup><mo>≈</mo><mn>0.09</mn>",
    ),
    (
        "⑤ 부시 평면막 법선력 (단 띠 2개 + 리세스 띠 + 전체 두께 구간)",
        f"<mi>F</mi><mo>=</mo><msubsup><mo>∫</mo><mn>0</mn>{S_STEP}</msubsup><mo>[</mo><mn>2</mn>"
        f"{STRIP}<mo>+</mo>{P_REC}<mo>(</mo><mi>H</mi><mo>−</mo><mn>2</mn><mi>b</mi><mo>)</mo>"
        f"<mo>]</mo><mi mathvariant='normal'>d</mi><mi>s</mi><mo>+</mo><mi>H</mi>"
        f"<msubsup><mo>∫</mo>{S_STEP}{L_F}</msubsup><mi>p</mi><mo>(</mo><mi>s</mi><mo>)</mo>"
        "<mi mathvariant='normal'>d</mi><mi>s</mi>",
    ),
]
NOTE = [
    "하사점 정상 쐐기 (막 1.10 → 0.90 µm): 2-D 기준해 995 N, 위 방식 994 N (−0.1 %)",
    "비교: 높이 전체 1-D +139 %, 1-D + 리세스 띠 4 MPa +53 %",
]


def main() -> int:
    mathtype_ole.convert_pending([mml(eq) for _, eq in EQUATIONS])
    lock = DECK.with_name("~$" + DECK.name)
    out = COPY if lock.exists() else DECK
    if not BACKUP.exists():  # re-runs start again from the user's p.3 without the equations
        shutil.copy2(DECK, BACKUP)

    prs = Presentation(str(BACKUP))
    slide = prs.slides[SLIDE - 1]
    y = Y0
    for k, (label, eq) in enumerate(EQUATIONS):
        D.text_box_in(slide, X, y, 8.0, 0.26, [D.rich(label)], size=11, color=D.GREY,
                      name="수식 설명")  # fmt: skip
        entry = mathtype_ole.cached(mml(eq))
        if entry is None:
            raise RuntimeError(f"equation {k + 1} was not converted")
        _, h = mathtype_ole.add_equation(slide, entry, X + 0.1, y + 0.27, EQ_PT,
                                         name=f"수식 {k + 1}")  # fmt: skip
        y += 0.27 + h + 0.14
    D.text_box_in(slide, X, y, 8.0, 0.5, [D.rich(line) for line in NOTE], size=11, color=D.GREY, name="검증 메모")
    prs.save(str(out))
    print(f"backup {BACKUP.relative_to(ROOT)}; wrote {out.relative_to(ROOT)} (ends at y = {y:.2f} in)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
