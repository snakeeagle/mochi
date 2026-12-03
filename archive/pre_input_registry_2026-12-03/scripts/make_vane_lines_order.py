"""Two parallel laser lines on the vane end face: drawing, quotation request, measurement record.

Simplified follow-up of the method 2 marker order (make_marker_order.py --blueprint). Many shops
could not make the 250 um markers, so only the vane gets a length reference: two straight lines,
parallel to the vane flanks, whose centre-to-centre spacing (nominal 6.000 mm) is measured and then
used to scale the microscope and rig images of the vane. Bush and roller marks are dropped.

Frame (same as method 2, cylinder drawing view A): origin O = middle of the vane tip,
+x toward the suction hole side, +y toward the bore. Lines at x = +-3000 um, y = 6900..16900 um.

Run:  PYTHONPATH=src python scripts/make_vane_lines_order.py
      PYTHONPATH=src python scripts/make_vane_lines_order.py --v2

--v2 puts the same two lines on the revised cylinder sheet (source/Cylinde_marking_v2.dxf: front
view 1:1, detail B 3:1, section A-A, views turned 0.1 deg by the CAD export) and writes only the
drawing, its previews and vane_lines_check_v2.json; the quotation request and measurement record
are not rewritten (the line coordinates did not change).
"""

from __future__ import annotations

import argparse
import dataclasses
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import make_marker_order as mo  # noqa: E402

from mochi.common.geometry import RotaryGeometry, prescribed_state  # noqa: E402

OUT = mo.OUT_BASE / "method3_vane_lines"
DXF = OUT / "vane_lines_blueprint_cylinder.dxf"
QUOTE = OUT / "vane_lines_quote_request.docx"
BOOK = OUT / "vane_lines_measurement_record.xlsx"

LINE_X_UM = 3000.0  # lines at x = +-3000 um (1000 um in from each 8000 um-wide vane flank)
LINE_Y_UM = (6900.0, 16900.0)  # 10 mm long, from the tip (origin O)
LINE_WIDTH_UM = (30.0, 50.0)
SPACING_UM = 2.0 * LINE_X_UM
SPACING_TOL_UM = 50.0  # loose: the measured spacing is what we use
POSITION_TOL_UM = 100.0  # absolute position of each line
PARALLEL_UM = 3.0  # desired, over the 10 mm length (user, 2026-11-27; was 10)
HEIGHT_UM = 1.0  # desired relief limit (annealing mark, no material removed)
CHECK_Y_UM = (7400.0, 11900.0, 16400.0)  # spacing check: 500 um in from both ends, and the middle


def lines_body(tip_mm: float) -> list[tuple[str, tuple[float, float], tuple[float, float]]]:
    out = []
    for name, sx in (("L1", 1.0), ("L2", -1.0)):
        x = sx * LINE_X_UM * 1e-3
        out.append((name, (x, tip_mm + LINE_Y_UM[0] * 1e-3), (x, tip_mm + LINE_Y_UM[1] * 1e-3)))
    return out


class _Pt:  # what clearance_on_view needs from a mark
    def __init__(self, ident: str, x: float, y: float) -> None:
        self.ident, self.x_mm, self.y_mm = ident, x, y


def dim(msp, v, p1, p2, base, angle, text, location=None):
    kw = dict(location=v.at(*location)) if location is not None else {}
    msp.add_linear_dim(
        base=v.at(*base),
        p1=v.at(*p1),
        p2=v.at(*p2),
        angle=angle + v.rot_deg,
        dimstyle="MK_UM",
        text=text,
        override=mo.sheet_dim_override(1.3),
        dxfattribs={"layer": "MARK_DIM"},
        **kw,
    ).render()


def notes(v2: bool = False) -> list[str]:
    a, b = LINE_WIDTH_UM
    return [
        "치수 단위: µm (도면 원래 치수 포함). 빨간 선 L1, L2 = 레이저 마킹 직선 2개.",
        f"선 폭 {a:.0f}-{b:.0f} µm, 길이 {LINE_Y_UM[1] - LINE_Y_UM[0]:.0f} µm, "
        "베인 측면과 평행.",
        f"두 선 중심 간격 {SPACING_UM:.0f} ± {SPACING_TOL_UM:.0f} µm "
        "(당사는 실측 간격을 씀).",
        f"평행도: 길이 전체에서 간격 변화 {PARALLEL_UM:.0f} µm 이내 희망.",
        f"각 선의 절대 위치: ±{POSITION_TOL_UM:.0f} µm.",
        "어닐링 (변색) 마킹: 재료 제거와 돌출 없음 (가능 수준 회신).",
        "베인 측면, 모따기, 습동면에는 마킹 금지.",
        *(mo.CYL_V2_FACE_NOTE if v2 else mo.FACE_NOTE_CYLINDER),
    ]


def drawing(ezdxf, g: RotaryGeometry, v2: bool = False) -> dict:
    if v2:  # four rows: two columns are enough
        bp = dataclasses.replace(mo.CYL_V2, table_columns=2)
    else:
        bp = next(b for b in mo.BLUEPRINTS if b.part == "cylinder")
    tag = "_v2" if v2 else ""
    doc = ezdxf.readfile(mo.BLUEPRINT_SOURCE / bp.source)
    known = {(e.code, e.message) for e in doc.audit().errors}
    views = [mo.snap_view(doc, v, bp.anchor) for v in bp.views]
    tip = prescribed_state(g, 0.0).vane_tip_m[1] * 1e3
    lines = lines_body(tip)
    # Clearance of every point along both lines to the drawn edges, in each view.
    samples = [
        _Pt(f"{n}@{y:.2f}", a[0], y)
        for n, a, c in lines
        for y in np.linspace(a[1], c[1], 101)
    ]
    segments = mo.sheet_segments(doc)
    clearance = {}
    for v in views:
        seen = mo.clearance_on_view(segments, v, samples)
        worst = min(seen, key=seen.get)
        clearance[v.name] = {"min_clearance_mm": round(seen[worst], 4), "at": worst}
        if seen[worst] < 0.8:
            raise ValueError(f"view {v.name}: {worst} only {seen[worst]:.3f} mm from an edge")
    if v2:  # the view angle, checked on the mirrored tip fillet
        miss = {w.name: mo.check_mirror_anchor(doc, w, bp.anchor) for w in views}
        if max(miss.values()) > 0.005:
            raise ValueError(f"view angle: mirrored tip fillet misses by {miss} mm")
    mo.blueprint_setup(doc)
    converted = mo.cylinder_v2_dimensions(doc) if v2 else mo.dimensions_in_um(doc)
    msp = doc.modelspace()
    for v in views:
        for _, a, c in lines:
            msp.add_line(v.at(*a), v.at(*c), dxfattribs={"layer": "MARKER", "lineweight": 35})
    origins = (mo.TableOrigin("O", 0.0, tip, 1.0, ""),)
    mo.draw_origins(msp, "cylinder", views, origins)

    v = views[-1]
    half = 4.0  # flank on the sheet (drawing width 8000 um)
    bore = g.cylinder_radius_m * 1e3
    h = bp.label_text
    msp.add_arc(
        v.at(0.0, 0.0),
        v.scale * bore,
        80.0 + v.rot_deg,
        100.0 + v.rot_deg,
        dxfattribs={"layer": "MARK_REF"},
    )
    msp.add_line(v.at(0.0, tip - 0.6), v.at(0.0, bore + 0.4), dxfattribs={"layer": "MARK_ORIGIN"})
    mo.sheet_text(msp, "x = 0", v.at(0.15, bore - 1.2), h, "MIDDLE_LEFT", "MARK_ORIGIN")
    for name, a, c in lines:
        side = 1.0 if a[0] > 0 else -1.0
        mo.sheet_text(
            msp, name, v.at(a[0] - side * 0.25, c[1] - 0.4), h,
            "MIDDLE_RIGHT" if side > 0 else "MIDDLE_LEFT", "MARK_LABEL",
        )
    (_, r0, r1), (_, l0, l1) = lines
    y_sp = r0[1] + 1.2
    dim(msp, v, l0[0:1] + (y_sp,), (r0[0], y_sp), (0.0, y_sp), 0,
        f"{SPACING_UM:.0f} ± {SPACING_TOL_UM:.0f} µm (실측값 사용)")
    dim(msp, v, (half, r0[1] + 0.3), (r0[0], r0[1] + 0.3), (0.0, r0[1] - 0.9), 0,
        f"{(half - r0[0]) * 1e3:.0f} µm", location=(half + 1.4, r0[1] - 0.9))
    dim(msp, v, (0.0, tip), r0, (half + 1.6, 0.0), 90, f"{LINE_Y_UM[0]:.0f} µm")
    dim(msp, v, r0, r1, (half + 1.6, 0.0), 90, f"{LINE_Y_UM[1] - LINE_Y_UM[0]:.0f} µm")
    section = None
    if v2:
        section = mo.section_on_sheet(
            msp, r0[1], r1[1], "직선 L1, L2", tip
        )
    mo.notes_block(msp, bp, notes(v2))
    rows = [
        (f"{n} {end}", round(p[0] * 1e3), round((p[1] - tip) * 1e3))
        for n, a, c in lines
        for end, p in (("시작", a), ("끝", c))
    ]
    mo.coordinate_table(
        msp, rows, bp,
        ["선 끝점 좌표 (µm). 원점 O = 베인 끝 (튀어나온 끝) 가운데.",
         "+x = 흡입부 구멍 쪽 (오른쪽), +y = 보어 쪽."],
    )
    new = [e.message for e in doc.audit().errors if (e.code, e.message) not in known]
    if new:
        raise RuntimeError(f"DXF audit errors {new}")
    dxf = DXF.with_name(DXF.stem + tag + DXF.suffix)
    doc.saveas(dxf)

    # Previews only: black dimension text and a font with Hangul on this machine.
    mo.black_dimension_text(doc)
    try:  # the sheet's own text styles name Windows fonts: a Hangul font for this machine
        from ezdxf.fonts import fonts as ezfonts

        face = ezfonts.find_font_face("NotoSansCJK-Regular.ttc")
        if face is not None and "Noto" in str(face.family):
            for style in doc.styles:
                style.dxf.font = "NotoSansCJK-Regular.ttc"
    except Exception:  # noqa: BLE001
        pass
    mo.preview(doc, OUT / f"preview_vane_lines{tag}.png", 16.5, (0, 420, 0, 297))
    top = tip + LINE_Y_UM[1] * 1e-3
    lo, hi = v.at(-half - 1.0, tip - 1.15), v.at(half + 4.3, top + 1.5)
    mo.preview(
        doc, OUT / f"preview_vane_lines{tag}_{v.name}.png", 7.0, (lo[0], hi[0], lo[1], hi[1])
    )
    if v2:
        mo.preview(
            doc, OUT / "preview_vane_lines_v2_section.png", 8.0, (295.0, 360.0, 120.0, 280.0)
        )
    out = {
        "source": bp.source,
        "drawing": dxf.name,
        "views": {
            w.name: {
                "origin_mm": [round(c, 4) for c in w.origin],
                "scale": w.scale,
                "rot_deg": w.rot_deg,
            }
            for w in views
        },
        "origin_O_body_mm": [0.0, round(tip, 4)],
        "lines_um": rows,
        "line_to_flank_um": round((half - LINE_X_UM * 1e-3) * 1e3),  # drawing width
        "clearance_to_drawn_edge": clearance,
        "dimensions_um": converted,
    }
    if section is not None:
        out["section_A-A"] = section
    return out


def quote() -> None:
    from docx.shared import Pt

    doc, table, bullets, figure, _ = mo.quote_document()
    a, b = LINE_WIDTH_UM
    length = LINE_Y_UM[1] - LINE_Y_UM[0]
    doc.add_paragraph("베인 끝면 직선 2개 레이저 마킹 견적 요청서 (실물 도면 기준, 초안)",
                      style="Title")
    table(
        [["요청처", "", "업체명", ""], ["담당자 / 연락처", "", "납기 희망일", ""]],
        [32, 53, 32, 53],
        header=False,
    )

    doc.add_heading("1. 요청 내용", level=1)
    doc.add_paragraph(
        "지급품 실린더의 베인 끝면 한쪽에 레이저 어닐링 (변색) 마킹으로 평행한 직선 2개를 "
        "새기는 가공의 견적을 요청합니다. 위치는 당사 실린더 도면 위에 그린 첨부 도면 "
        "(Drawing Exchange Format (DXF), 치수 단위 µm)을 따릅니다."
    )
    table(
        [
            ["품목 (수량)", "재질", "가공 내용", "좌표 원점"],
            ["실린더 베인 끝면 (1개)", "STS440C",
             f"직선 2개 (L1, L2), 각 길이 {length:.0f} µm, 선 폭 {a:.0f}-{b:.0f} µm",
             "베인 끝 가운데 (O)"],
        ],
        [40, 24, 66, 40],
    )

    doc.add_heading("2. 요구 사항", level=1)
    doc.add_paragraph("필수 항목").runs[0].bold = True
    table(
        [
            ["항목", "요구 사항"],
            ["선 위치",
             f"L1: x = +{LINE_X_UM:.0f} µm, L2: x = -{LINE_X_UM:.0f} µm, 둘 다 y = "
             f"{LINE_Y_UM[0]:.0f}-{LINE_Y_UM[1]:.0f} µm (베인 측면과 평행). 각 선의 절대 위치 "
             f"±{POSITION_TOL_UM:.0f} µm."],
            ["두 선 간격",
             f"선 중심 사이 {SPACING_UM:.0f} ± {SPACING_TOL_UM:.0f} µm. 당사는 가공 후 실측한 "
             "간격을 쓰므로 공칭값과 조금 달라도 됩니다."],
            ["선 모양",
             f"선 폭 {a:.0f}-{b:.0f} µm로 길이 전체에서 일정하게, 끊김 없는 직선. "
             "선 끝은 깔끔하게 (번짐 최소)."],
            ["공정",
             f"어닐링 (변색) 마킹. 재료 제거, 돌출, 버(burr) 없음 (높이차 {HEIGHT_UM:.0f} µm "
             "이하 희망, 가능 수준 회신)."],
            ["금지",
             "도면에 지정한 끝면 한쪽만 마킹. 베인 측면, 모따기, 습동면 마킹 금지. "
             "습동면 클램핑 금지."],
            ["첨부", f"{DXF.name} (실물 도면 위 직선, 치수 µm), {BOOK.name} (선택 회신용)"],
        ],
        [36, 134],
        label_col=True,
    )
    doc.add_paragraph("가능하면 (어려우면 견적에 '불가'로 표시해 주시면 됩니다)").runs[0].bold = True
    table(
        [
            ["항목", "요청 내용"],
            ["평행도", f"길이 전체에서 두 선 간격 변화 {PARALLEL_UM:.0f} µm 이내. "
             "어려우면 가능한 수준을 회신."],
            ["간격 측정",
             f"선 중심 간격을 y = {', '.join(f'{y:.0f}' for y in CHECK_Y_UM)} µm 세 곳에서 "
             f"측정하여 {BOOK.name}의 노란 칸에 기입, 측정 장비 기재. 측정이 어려우면 당사가 "
             "직접 측정합니다."],
            ["사전 시편", "같은 재질 시편에 같은 직선을 새겨 확대 사진을 먼저 회신."],
            ["납품 자료", "가공 부위 확대 사진."],
            ["견적 구분", "가공비와 측정비를 나누어 회신."],
        ],
        [36, 134],
        label_col=True,
    )

    doc.add_heading("3. 직선이 필요한 이유", level=1)
    doc.add_paragraph(
        "현미경 사진과 압축기 운전 영상에서 베인의 크기를 정확히 재려면 길이 기준이 필요합니다. "
        "베인에는 모따기 때문에 경계가 분명한 기준 길이가 없으므로, 끝면에 평행한 직선 2개를 "
        "새기고 그 중심 간격을 길이 기준으로 씁니다. 그래서 두 선의 간격 (실측값)과 "
        "평행도가 가장 중요하고, 절대 위치는 관대해도 됩니다."
    ).runs[0].font.size = Pt(10)

    doc.add_heading("4. 직선 위치 (첨부 도면의 확대도)", level=1)
    figure(OUT / "preview_vane_lines_A.png", 85,
           f"그림 1. 베인 끝면 ({DXF.name}, 확대도 A). 원점 O = 베인 끝 가운데")
    path = QUOTE
    from docx import Document

    if path.exists() and Document(path).core_properties.last_modified_by not in ("", "python-docx"):
        path = path.with_name(path.stem + "_generated.docx")
        print("kept the hand-edited quote; the new one is", path)
    doc.save(path)


def book() -> None:
    from openpyxl import Workbook
    from openpyxl.styles import Alignment, Border, Font, PatternFill, Side
    from openpyxl.workbook.properties import CalcProperties

    font, bold = Font(name="Arial", size=10), Font(name="Arial", size=10, bold=True)
    title = Font(name="Arial", size=14, bold=True)
    given = Font(name="Arial", size=10, color="0000FF")
    vendor = PatternFill("solid", fgColor="FFFF00")
    ours = PatternFill("solid", fgColor="DDEBF7")
    grey = PatternFill("solid", fgColor="E7E6E6")
    thin = Side(style="thin", color="999999")
    box = Border(left=thin, right=thin, top=thin, bottom=thin)
    centre = Alignment(horizontal="center", vertical="center", wrap_text=True)

    wb = Workbook()
    wb.calculation = CalcProperties(fullCalcOnLoad=True)
    ws = wb.active
    ws.title = "안내"
    ws["A1"] = "베인 직선 2개 측정 기록표"
    ws["A1"].font = title
    for i, text in enumerate([
        "업체 회신은 선택입니다. 측정이 가능하면 노란 칸만 입력해 주십시오 (비워 두어도 됩니다).",
        "파란 칸은 당사가 현미경 사진과 운전 영상에서 잰 값을 넣는 칸입니다.",
        "단위는 모두 µm. 좌표 원점 O와 축은 도면 (vane_lines_blueprint_cylinder.dxf)과 같습니다.",
        "간격 = 두 선 (L1, L2)의 선 폭 중심 사이 거리, x 방향 (베인 측면에 수직).",
    ], start=3):
        ws.cell(i, 1, text).font = font
    ws["A8"] = "측정 정보 (업체, 선택)"
    ws["A8"].font = bold
    for i, name in enumerate(["측정 업체", "측정일", "측정 장비", "반복 측정 오차 (µm)"], 9):
        ws.cell(i, 1, name).font = font
        c = ws.cell(i, 3)
        c.fill, c.border, c.font = vendor, box, font
    ws["A14"] = "공칭값과 공차 (µm)"
    ws["A14"].font = bold
    for i, (name, value) in enumerate([
        ("간격 공칭", SPACING_UM), ("간격 공차 (±)", SPACING_TOL_UM),
        ("평행도 희망 (간격 변화)", PARALLEL_UM), ("선 폭 하한", LINE_WIDTH_UM[0]),
        ("선 폭 상한", LINE_WIDTH_UM[1]),
    ], 15):
        ws.cell(i, 1, name).font = font
        c = ws.cell(i, 3, value)
        c.font, c.border = given, box
    ws.column_dimensions["A"].width = 26
    ws.column_dimensions["C"].width = 16

    m = wb.create_sheet("간격")
    heads = ["측정 위치 y (µm)", "공칭 간격", "업체 실측", "당사 현미경", "당사 운전 영상",
             "현미경 - 업체", "운전 영상 - 현미경"]
    for j, text in enumerate(heads, 1):
        c = m.cell(1, j, text)
        c.font, c.fill, c.border, c.alignment = bold, grey, box, centre
    for i, y in enumerate(CHECK_Y_UM, 2):
        vals = [y, "='안내'!$C$15", None, None, None,
                f'=IF(AND(ISNUMBER(C{i}),ISNUMBER(D{i})),D{i}-C{i},"")',
                f'=IF(AND(ISNUMBER(D{i}),ISNUMBER(E{i})),E{i}-D{i},"")']
        for j, val in enumerate(vals, 1):
            c = m.cell(i, j, val)
            c.font, c.border, c.alignment = font, box, centre
            c.number_format = "0.0"
        m.cell(i, 3).fill = vendor
        m.cell(i, 4).fill = m.cell(i, 5).fill = ours
    r = 2 + len(CHECK_Y_UM)
    m.cell(r, 1, "평균").font = bold
    m.cell(r + 1, 1, "평행도 (최대 - 최소)").font = bold
    for j, col in ((3, "C"), (4, "D"), (5, "E")):
        rng = f"{col}2:{col}{r - 1}"
        m.cell(r, j, f'=IF(COUNT({rng})>0,AVERAGE({rng}),"")')
        m.cell(r + 1, j, f'=IF(COUNT({rng})>1,MAX({rng})-MIN({rng}),"")')
        for k in (r, r + 1):
            m.cell(k, j).number_format = "0.0"
            m.cell(k, j).border, m.cell(k, j).font = box, font
    m.cell(r + 3, 1, "평균 간격이 공칭 ± 공차 안인가 (업체)").font = font
    m.cell(r + 3, 3, f'=IF(ISNUMBER(C{r}),IF(ABS(C{r}-\'안내\'!$C$15)<=\'안내\'!$C$16,'
                     '"OK","확인"),"")').font = font
    for j, w in enumerate([18, 12, 12, 13, 15, 14, 18], 1):
        m.column_dimensions[chr(64 + j)].width = w

    s = wb.create_sheet("선 상태")
    heads = ["항목", "L1 (+x)", "L2 (-x)", "비고"]
    for j, text in enumerate(heads, 1):
        c = s.cell(1, j, text)
        c.font, c.fill, c.border, c.alignment = bold, grey, box, centre
    rows = [
        ("선 폭 (µm)", f"공칭 {LINE_WIDTH_UM[0]:.0f}-{LINE_WIDTH_UM[1]:.0f}"),
        ("선 중심 x 위치 (µm)", f"공칭 ±{LINE_X_UM:.0f}, 공차 ±{POSITION_TOL_UM:.0f}"),
        ("시작 y (µm)", f"공칭 {LINE_Y_UM[0]:.0f}"),
        ("끝 y (µm)", f"공칭 {LINE_Y_UM[1]:.0f}"),
        ("높이차 (µm)", f"{HEIGHT_UM:.0f} 이하 희망, + 돌출 / - 파임"),
    ]
    for i, (name, note) in enumerate(rows, 2):
        s.cell(i, 1, name).font = font
        for j in (2, 3):
            c = s.cell(i, j)
            c.fill, c.border, c.font = vendor, box, font
        s.cell(i, 4, note).font = font
    s.column_dimensions["A"].width = 22
    s.column_dimensions["D"].width = 34
    wb.save(BOOK)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--v2", action="store_true", help="revised cylinder sheet, drawing only")
    args = parser.parse_args()
    import ezdxf

    OUT.mkdir(parents=True, exist_ok=True)
    if args.v2:
        report = drawing(ezdxf, RotaryGeometry.default(), v2=True)
        (OUT / "vane_lines_check_v2.json").write_text(
            json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8"
        )
        print(json.dumps(report, ensure_ascii=False, indent=1))
        return
    report = drawing(ezdxf, RotaryGeometry.default())
    quote()
    book()
    report["files"] = sorted(p.name for p in OUT.iterdir())
    (OUT / "vane_lines_check.json").write_text(
        json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    print(json.dumps(report, ensure_ascii=False, indent=1))


if __name__ == "__main__":
    main()
