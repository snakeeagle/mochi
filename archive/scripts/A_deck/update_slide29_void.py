"""Slide 29 follow-up (2026-10-06): the uniform-brightness synthetic view now renders the open
space around the three parts black (only the boundaries between bush, roller and vane stay
invisible). Edits the user's deck in place: the picture, the caption and the "밝기 동일"
column of the error table -- nothing else on the slide or in the deck.
"""

from __future__ import annotations

import json
import math
from pathlib import Path

from pptx import Presentation

ROOT = Path(__file__).resolve().parents[1]
DECK = ROOT / "docs" / "decks" / "resulting_file.pptx"
BENCH = ROOT / "results" / "bench"


def bench(name: str) -> dict:
    return json.loads((BENCH / "cache" / f"{name}.json").read_text(encoding="utf-8"))


def set_text(cell_or_frame, text: str) -> None:
    """Replace the text but keep the first run's formatting."""

    tf = getattr(cell_or_frame, "text_frame", cell_or_frame)
    p = tf.paragraphs[0]
    p.runs[0].text = text
    for r in p.runs[1:]:
        r._r.getparent().remove(r._r)
    for extra in tf.paragraphs[1:]:
        extra._p.getparent().remove(extra._p)


def fmt_err(c_true: float, c_err: float) -> str:
    return f"{c_true + c_err:.2f} µm (오차 {c_err:+.2f} µm, {100 * c_err / c_true:+.1f} %)"


def main() -> None:
    b, cu = bench("baseline_uniform"), bench("contact_uniform")
    r = b["dof_rms"]
    g = b["gap_rms_um"]
    width = [s for s in b["scale_width"] if s == s]
    n_ok = len(width)
    n_all = len(b["scale_width"])
    if n_ok:
        med = sorted(width)[n_ok // 2]
        width_txt = f"{n_ok}/{n_all}장, 편향 {100 * (med / b['scale_true'] - 1):+.1f} % → 미사용"
    else:
        width_txt = "에지 대비 없음 → 쓰지 않음"
    iou_min = min(v for d in b["iou"].values() for v in d.values() if not math.isnan(v))
    col = {
        1: f"{r[0] * 1e3:.2f}, {r[1] * 1e3:.2f}",
        2: f"{r[2] * 1e6:.0f}",
        3: f"{r[3] * 1e3:.2f}, {r[4] * 1e3:.2f} / {r[5] * 1e6:.0f}",
        4: f"{r[6] * 1e3:.2f}, {r[7] * 1e3:.2f} / {r[8] * 1e6:.0f}",
        5: f"{g['in_curved_um']:.2f} / {g['out_curved_um']:.2f}",
        6: f"{g['in_flat_um']:.2f} / {g['out_flat_um']:.2f}",
        7: f"{100 * (b['scale_orbit'] / b['scale_true'] - 1):+.3f} %",
        8: width_txt,
        9: fmt_err(20.0, cu["20.0"]["c_err"]),
        10: fmt_err(10.0, cu["10.0"]["c_err"]),
        11: f"{iou_min:.3f}",
    }
    prs = Presentation(str(DECK))
    slide = next(s for s in prs.slides if any(sh.name == "합성 영상" for sh in s.shapes))
    shapes = {sh.name: sh for sh in slide.shapes}
    tbl = next(sh for sh in slide.shapes if sh.has_table and sh.table.cell(0, 2).text_frame.text == "밝기 동일")
    for row, text in col.items():
        set_text(tbl.table.cell(row, 2), text)
    # picture: swap the image part's bytes, keep position, size and crop
    pic = shapes["합성 영상"]
    part = pic.part.related_part(pic._element.blipFill.blip.rEmbed)
    part._blob = (BENCH / "expected_view_uniform_090.png").read_bytes()
    set_text(
        shapes["그림 설명"],
        "합성 영상 θ = 90°: 세 부품 밝기 동일·경계 비가시, 빈 공간 검정 (21.6 µm/px, PSF σ 1 px, 8-bit)",
    )
    prs.save(str(DECK))
    for k, v in col.items():
        print(k, v)


if __name__ == "__main__":
    main()
