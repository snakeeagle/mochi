"""O_b black, O hollow (user, 2026-10-06): O_b magenta and O_d red-orange were hard to tell apart.

Edits the user's deck in place -- point fills, the slide-6 point table, the slide-7 colour key and
the figures that draw the points -- and nothing else.

Usage::

    PYTHONPATH=src python scripts/recolor_ob_black.py
"""

from __future__ import annotations

import re
import sys
from pathlib import Path

from pptx import Presentation
from pptx.util import Pt

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT))

import apply_review_v4 as A  # noqa: E402

DECK = ROOT / "docs" / "decks" / "resulting_file.pptx"
FIGS = A.FIGS
PICTURES = {
    "GIF 전체": FIGS / "v4_kin_overall" / "kin_overall.gif",
    "GIF 롤러 확대": FIGS / "v4_kin_roller" / "kin_roller.gif",
    "몸체 기호 그림": FIGS / "bodies" / "bodies_theta045_v4.png",
    "부시 위치 GIF": FIGS / "v4_position22" / "position22.gif",
    "9자유도 오차 그림": A.BENCH / "figs" / "orbit_dof_error_3x3.png",
}


def is_fbd(slide) -> bool:
    """Free-body slides call the bush-centre dot '점 O' -- that one is O_s / O_d, not O."""

    return "자유물체도" in "".join(sh.text_frame.text for sh in slide.placeholders if sh.has_text_frame)


def main() -> int:
    prs = Presentation(str(DECK))
    n = 0
    for slide in prs.slides:
        fbd = is_fbd(slide)
        for sh in list(A.shapes_of(slide)):
            m = re.match(r"점(?: 색)? (O[jbgsd]?)$", sh.name)
            if m and m.group(1) == "Ob":
                sh.fill.solid()
                sh.fill.fore_color.rgb = A.BLACK
                n += 1
            elif m and m.group(1) == "O" and not fbd:
                sh.fill.solid()
                sh.fill.fore_color.rgb = A.WHITE
                sh.line.color.rgb = A.BLACK
                sh.line.width = Pt(1.0)
                n += 1
            elif sh.name == "원점·기준점 표":
                for row in sh.table.rows:
                    key = row.cells[1].text_frame.text.strip()
                    if key in ("O", "Ob"):
                        row.cells[0].fill.solid()
                        row.cells[0].fill.fore_color.rgb = A.WHITE if key == "O" else A.BLACK
                        n += 1
            elif sh.name == "원 윤곽 범례":
                A.para_replace(sh, "실린더 보어", "실린더 보어 (점선, 속 빈 점)")
            elif sh.name in PICTURES:
                A.replace_picture(slide, sh, PICTURES[sh.name], sh.name)
                n += 1
    prs.save(str(DECK))
    print(f"recoloured / replaced {n}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
