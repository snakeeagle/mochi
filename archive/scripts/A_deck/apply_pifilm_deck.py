"""Put the 2026-10-08/09 crank-pin journal fixes on the pre-test prediction slides.

User request (2026-10-09): explain on the prediction slides (resulting_file_original p.20-22,
which are p.24-26 of the user's hand-edited deck) what the journal fixes changed. The hand-edited
deck is open in PowerPoint, so this writes a **copy** and touches only those three slides:

* p.24 (baseline 1800 rpm): the two figures, the numbers line, and a new "모델 변경" box;
* p.25 (four gaps): the five GIFs, the summary numbers, and a one-line change note;
* p.26 (speed sweep): the two figures, the table, the losses line, and a before/after box.

Two fixes: (1) the journal spin sense -- pin clockwise, rotor bore counter-clockwise, so the
shear speed is omega(1 + dphi/dtheta) and the entrainment is clockwise; (2) the Ocvirk pi-film
cut where the pressure changes sign instead of over a fixed [0, pi]. Numbers come from
``scripts/compare_journal_sign_deck.py`` (results/data/journal_sign/deck_numbers.dat).

Usage::

    python scripts/apply_pifilm_deck.py
"""

from __future__ import annotations

import sys
from pathlib import Path

from pptx import Presentation

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT))

import apply_review_v4 as V4  # noqa: E402
import make_swing_bush_deck as D  # noqa: E402

BASELINE = ROOT / "docs/decks/swing_bush_work/baseline"
SRC = BASELINE / "resulting_file_hand_editting_2026-10-09_snapshot.pptx"
OUT = ROOT / "docs/decks/resulting_file_hand_editting_pifilm.pptx"
FIGS = ROOT / "docs/decks/swing_bush_work/figs"
STAGE5 = ROOT / "results/stage5"
GREY = D.GREY

LOG: list[str] = []


def shape(slide, name: str, index: int = 0):
    found = [s for s in slide.shapes if s.name == name]
    return found[index]


def replace(shape_, old: str, new: str) -> None:
    if not V4.para_replace(shape_, old, new):
        raise ValueError(f"{shape_.name}: '{old}' not found")
    LOG.append(f"{shape_.name}: {old} -> {new}")


def picture(slide, name: str, path: Path) -> None:
    V4.replace_picture(slide, shape(slide, name), path, name)
    LOG.append(f"{name}: picture <- {path.relative_to(ROOT)}")


def slide24(slide) -> None:
    picture(slide, "Picture 4", STAGE5 / "sweep_out_curved_separation.png")
    picture(slide, "Picture 5", STAGE5 / "sweep_out_eccentricity.png")
    box = shape(slide, "TextBox 8")
    replace(box, "10–210°", "12–206°")
    replace(box, "0.89 µm", "0.87 µm")
    replace(box, "27–67 µm", "30–65 µm")
    replace(box, "25–28 µm", "23–28 µm")
    replace(box, "< 0.003°", "< 0.001°")
    D.text_box_in(
        slide,
        0.4,
        5.95,
        12.5,
        0.6,
        [
            D.rich(
                "모델 변경 (2026-10-08, 09), 크랭크 핀–롤러 보어 저널(journal): "
                "① 회전 방향 부호 — 상대 전단 속도 $ω$(1 + d$φ$/d$θ$)  "
                "② Ocvirk π-film 양압 구간을 압력 부호가 바뀌는 각에서 해석적으로 절단 "
                "(squeeze·역방향 쐐기(wedge) 반영)"
            ),
            D.rich(
                "결과: 부시 간극·편심은 거의 그대로, 롤러 쪽 변화 — 저널 편심비 최대 0.48 → 0.59, "
                "실링 법선력 평균 315 → 0 N (롤러가 실린더에서 뜸), 손실 합 73.9 → 67.8 W"
            ),
        ],
        size=10.5,
        color=GREY,
        name="모델 변경",
    )
    LOG.append("p.24: added box '모델 변경'")


def slide25(slide) -> None:
    gifs = {
        "부시 위치 GIF": FIGS / "v4_position22/position22.gif",
        "선도 GIF curved_in": FIGS / "v3_film22/curved_in/curved_in.gif",
        "선도 GIF flat_in": FIGS / "v3_film22/flat_in/flat_in.gif",
        "선도 GIF curved_out": FIGS / "v3_film22/curved_out/curved_out.gif",
        "선도 GIF flat_out": FIGS / "v3_film22/flat_out/flat_out.gif",
    }
    for name, path in gifs.items():
        picture(slide, name, path)
    summary = shape(slide, "요약 문장")
    replace(summary, "24–178°", "26–180°")
    replace(summary, "0.5–3.7", "0.5–5.9")
    replace(summary, "0.9–1.2", "0.9–1.1")
    D.text_box_in(
        slide,
        0.38,
        6.29,
        4.2,
        0.3,
        [D.rich("저널 수정 후: 흡입측 곡면 최대 간극 3.7 → 5.9 µm")],
        size=10,
        color=GREY,
        name="모델 변경",
    )
    LOG.append("p.25: added note '모델 변경'")


ROWS = (
    ("1800", "-0.25 / 0.87", "12–206°", "30–65"),
    ("3600", "-0.25 / 0.93", "14–222°", "23–68"),
    ("5400", "-0.25 / 0.95", "16–228°", "21–70"),
    ("7200", "-0.25 / 1.01", "16–232°", "11–71"),
)


def slide26(slide) -> None:
    picture(slide, "Picture 4", STAGE5 / "work_per_cycle_vs_speed.png")
    picture(slide, "Picture 5", STAGE5 / "power_vs_speed.png")
    table = shape(slide, "Table 6").table
    for r, row in enumerate(ROWS, start=1):
        for c, text in enumerate(row):
            if table.cell(r, c).text != text:
                V4.set_cell(table.cell(r, c), text)
                LOG.append(f"Table 6 ({r}, {c}) -> {text}")
    box = shape(slide, "TextBox 7")
    replace(
        box,
        "기계 손실: 사이클당 일도 회전수와 함께 증가 (유막 전단이 속도에 비례)",
        "기계 손실: 사이클당 2.3 / 2.2 / 2.6 / 3.2 J — 부시 손실은 사이클당 줄고 "
        "저널 손실은 회전수에 비례해 늘며, 실링 접촉은 5400 rpm 이상에서 다시 생김",
    )
    D.text_box_in(
        slide,
        9.2,
        5.3,
        3.95,
        1.45,
        [
            D.rich("저널 수정 전 → 후 (2026-10-08, 09)"),
            D.rich("손실 합 (W): 73.9 → 67.8, 149.4 → 130.1, 244.8 → 233.8, 366.7 → 387.1"),
            D.rich("실링 법선력 평균 (N): 315 → 0, 286 → 1, 204 → 31, 141 → 64"),
            D.rich("표의 부시 값 변화: 접촉 구간 ±4°, 편심 ±3 µm 이내"),
        ],
        size=11,
        color=GREY,
        name="모델 변경",
    )
    LOG.append("p.26: added box '모델 변경'")


def main() -> int:
    prs = Presentation(str(SRC))
    for number, edit in ((24, slide24), (25, slide25), (26, slide26)):
        slide = prs.slides[number - 1]
        title = slide.shapes.title.text_frame.text
        if "시험 전 예측" not in title:
            raise ValueError(f"p.{number} is not a prediction slide: {title}")
        edit(slide)
    prs.save(str(OUT))
    print(f"wrote {OUT.relative_to(ROOT)}")
    for line in LOG:
        print("  " + line)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
