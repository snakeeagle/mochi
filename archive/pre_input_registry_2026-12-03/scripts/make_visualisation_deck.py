"""Deck for one visualisation case with manual contours: the manual-contour clearances (film
GIFs), what the contours can and cannot resolve, and the automatic edge chain measured against
them.

    python scripts/make_visualisation_deck.py "field_kit/results/Pressure condition 2/2700 RPM"

Reads the newest ``manual_*`` and ``measure_*`` folders of the case (bench/runs.py), writes the
comparison figures (one plot per file, PNG + Tecplot .dat) to
``<case>/comparison_<frames>f_<inset>`` (logged in ``runs.txt``) and the deck to
``<case>/<condition>_<rpm>rpm_수동윤곽_간극.pptx``. Built on the lab template.
"""

from __future__ import annotations

import csv
import json
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / "src")]

from lxml import etree  # noqa: E402
from pptx import Presentation  # noqa: E402
from pptx.dml.color import RGBColor  # noqa: E402
from pptx.enum.text import MSO_ANCHOR, PP_ALIGN  # noqa: E402
from pptx.oxml.ns import qn  # noqa: E402
from pptx.util import Inches, Pt  # noqa: E402

from bench import field as F  # noqa: E402
from bench import runs as R  # noqa: E402

TEMPLATE = ROOT / "docs" / "templates" / "Lab_Presentation_format_New_20240509.pptx"
LATIN, HANGUL, MATH = "Arial", "맑은 고딕", "Times New Roman"
BLACK = RGBColor(0x1B, 0x25, 0x30)
GREY = RGBColor(0x5C, 0x60, 0x68)
HEADER = RGBColor(0xE7, 0xEA, 0xEE)
WHITE = RGBColor(0xFF, 0xFF, 0xFF)
GOOD = RGBColor(0xE6, 0xF2, 0xE6)

# Automatic chain BEFORE the edge mode (tracker "dense", vane dark lines, constant-speed crank),
# same record and metric, run 2026-10-25 (scratch cmp_auto.py): kept as constants, the dense
# run takes minutes and is not the kit default any more.
BEFORE = {
    "scale_um": 17.801,
    "crank_rms_deg": 5.90,
    "crank_max_deg": 15.73,
    "dist_px": {"groove": 5.6, "BS": 6.9, "BD": 2.3},
}


# --- text helpers (Arial / 맑은 고딕, symbols Times New Roman italic) -----------------------


def _font(run, family, size, *, italic=False, bold=False, color=BLACK, baseline=None):
    run.font.size = Pt(size)
    run.font.italic = italic
    run.font.bold = bold
    run.font.color.rgb = color
    rpr = run._r.get_or_add_rPr()
    for tag in ("a:latin", "a:ea", "a:cs"):
        for old in rpr.findall(qn(tag)):
            rpr.remove(old)
        etree.SubElement(rpr, qn(tag)).set("typeface", family)
    if baseline is not None:
        rpr.set("baseline", str(baseline))


def runs_of(spec: str) -> list[tuple[str, str]]:
    """Mini markup: {v:x} italic symbol, {u:x} upright symbol, {s:x} italic subscript,
    {r:x} upright subscript, {p:x} superscript; text: Hangul -> 맑은 고딕, else Arial."""

    out, i = [], 0
    while i < len(spec):
        if spec[i] == "{" and spec[i + 2] == ":":
            j = spec.index("}", i)
            out.append((spec[i + 3 : j], spec[i + 1]))
            i = j + 1
            continue
        j = i
        while j < len(spec) and not (spec[j] == "{" and j + 2 < len(spec) and spec[j + 2] == ":"):
            j += 1
        out.append((spec[i:j], "t"))
        i = j
    return out


def fill(paragraph, spec: str, size: float, color=BLACK, bold=False):
    for text, kind in runs_of(spec):
        if kind == "t":
            # split Hangul / Latin so each gets its font
            buf, cur = "", None
            for ch in text:
                k = "ko" if "가" <= ch <= "힣" or "ㄱ" <= ch <= "ㆎ" else "en"
                if cur is not None and k != cur and ch != " ":
                    _put(paragraph, buf, cur, size, color, bold)
                    buf = ""
                cur = k if ch != " " or cur is None else cur
                buf += ch
            if buf:
                _put(paragraph, buf, cur or "en", size, color, bold)
        else:
            _put(paragraph, text, kind, size, color, bold)


def _put(paragraph, text, kind, size, color, bold):
    run = paragraph.add_run()
    run.text = text
    if kind == "ko":
        _font(run, HANGUL, size, color=color, bold=bold)
    elif kind == "en":
        _font(run, LATIN, size, color=color, bold=bold)
    elif kind == "v":
        _font(run, MATH, size, italic=True, color=color, bold=bold)
    elif kind == "u":
        _font(run, MATH, size, color=color, bold=bold)
    elif kind == "s":
        _font(run, MATH, size, italic=True, color=color, baseline=-25000)
    elif kind == "r":
        _font(run, MATH, size, color=color, baseline=-25000)
    elif kind == "p":
        _font(run, MATH, size, color=color, baseline=30000)


def text_box(
    slide, x, y, w, h, lines, *, size=18, color=BLACK, align=PP_ALIGN.LEFT, bullet=True, space=6
):
    box = slide.shapes.add_textbox(int(Inches(x)), int(Inches(y)), int(Inches(w)), int(Inches(h)))
    tf = box.text_frame
    tf.word_wrap = True
    tf.margin_left = tf.margin_right = tf.margin_top = tf.margin_bottom = 0
    for k, line in enumerate(lines):
        para = tf.paragraphs[0] if k == 0 else tf.add_paragraph()
        para.alignment = align
        para.space_after = Pt(space)
        sub = line.startswith("- ")
        body = line[2:] if sub else line
        if bullet:
            fill(para, ("– " if sub else "• ") + body, size - (2 if sub else 0), color)
            para.level = 1 if sub else 0
        else:
            fill(para, body, size, color)
    return box


def caption(slide, x, y, w, spec):
    return text_box(
        slide, x, y, w, 0.35, [spec], size=14, color=GREY, bullet=False, align=PP_ALIGN.CENTER
    )


def summary(slide, spec):
    text_box(slide, 0.5, 6.62, 12.3, 0.5, [spec], size=18, bullet=False)


def title(slide, t: str, sub: str):
    fill(slide.shapes.title.text_frame.paragraphs[0], t, 28, color=WHITE)
    body = next(ph for ph in slide.placeholders if ph.placeholder_format.idx == 1)
    body.left, body.top, body.width, body.height = (
        Inches(0.22),
        Inches(0.74),
        Inches(12.89),
        Inches(0.5),
    )
    fill(body.text_frame.paragraphs[0], sub, 20)


def picture(slide, path: Path, x, y, w=None, h=None):
    kw = {}
    if w is not None:
        kw["width"] = int(Inches(w))
    if h is not None:
        kw["height"] = int(Inches(h))
    return slide.shapes.add_picture(str(path), int(Inches(x)), int(Inches(y)), **kw)


def table(slide, x, y, widths, header, rows, *, size=14, row_h=0.36, good_col=None):
    shape = slide.shapes.add_table(
        len(rows) + 1,
        len(widths),
        int(Inches(x)),
        int(Inches(y)),
        int(Inches(sum(widths))),
        int(Inches(row_h * (len(rows) + 1))),
    )
    t = shape.table
    for c, w in enumerate(widths):
        t.columns[c].width = int(Inches(w))
    for r in range(len(rows) + 1):
        t.rows[r].height = int(Inches(row_h))
        for c in range(len(widths)):
            cell = t.cell(r, c)
            cell.fill.solid()
            cell.fill.fore_color.rgb = HEADER if r == 0 else (GOOD if c == good_col else WHITE)
            cell.vertical_anchor = MSO_ANCHOR.MIDDLE
            cell.margin_top = cell.margin_bottom = int(Inches(0.02))
            cell.text_frame.text = ""
            p = cell.text_frame.paragraphs[0]
            p.alignment = PP_ALIGN.CENTER if c else PP_ALIGN.LEFT
            fill(p, header[c] if r == 0 else rows[r - 1][c], size, bold=(r == 0))
    return shape


# --- data -------------------------------------------------------------------------------------


def _table_csv(path: Path) -> dict[str, np.ndarray]:
    with path.open(encoding="utf-8-sig") as fh:
        rows = list(csv.DictReader(fh))
    return {k: np.array([float(r[k]) for r in rows]) for k in rows[0]}


def comparison(case: Path, man: Path, auto: Path) -> dict:
    """Comparison figures and the numbers for the deck (manual vs the edge chain)."""

    from bench import manual as M
    from bench import truth as T
    from bench.pipeline import edges as E
    from bench.pipeline import register as RG

    rpm = json.loads((man / "case.json").read_text(encoding="utf-8"))["rpm"]
    T.select_orbit(rpm)
    t0 = time.time()
    s = json.loads((auto / "settings_used.json").read_text(encoding="utf-8"))
    rois = M.read_roiset(next(case_bmp(case).glob("RoiSet*.zip")))
    ins = s.get("edge_inset_mm")
    mf = M.fit(rois, rpm, None if ins is None else {**M.DEFAULT_INSET_MM, **ins})  # same insets
    files = F.frame_files(case_bmp(case), s)
    images = [F.read_frame(p, s) for p in files]
    inset = {**M.DEFAULT_INSET_MM, **(ins or {})}
    out = R.new_dir(case, R.name("comparison", len(images), R.inset_tag(inset)))
    every = max(1, len(images) // 60)
    median = np.median(np.array(images[::every], np.float32), axis=0)
    vane = RG.vane_edges(median, float(s["scale_um_per_px"]) * 1e-3)
    seed = np.radians(_table_csv(auto / "crank_angle.csv")["theta_seed_deg"])
    cam = F.vane_registration(images, s, rpm)[0]
    er = E.run(
        images, cam, vane.tilt_deg, (vane.left_px, vane.right_px), seed, s.get("edge_inset_mm")
    )

    def w_auto(px, k):  # each frame levelled and registered on its own vane
        q = E.rotate_points(px, images[0].shape, er.tilts[k])
        c = er.cams[k]
        return np.c_[
            (q[:, 0] - c.width / 2 + 0.5) * c.scale_mm + c.x0,
            c.y0 - (q[:, 1] - c.height / 2 + 0.5) * c.scale_mm,
        ]

    outl = {b: M.Outline(T.OUTLINES[b]) for b in ("BS", "BD")}
    rg = T.GEOMETRY.cutout_radius_m * 1e3
    dist = {
        "manual": {"groove": [], "BS": [], "BD": []},
        "auto": {"groove": [], "BS": [], "BD": []},
    }
    for k, f in enumerate(mf.frames):
        for key, th, d, to_w, sc in (
            ("manual", mf.theta[k], mf.dof[k], mf.camera.to_world, mf.camera.s),
            ("auto", er.theta[k], er.dof[k], lambda px, k=k: w_auto(px, k), er.cam.scale_mm),
        ):
            og = T.groove_centre_mm(float(th), d)
            dd = np.hypot(*(to_w(rois["R_curve"][f]) - og).T) - (rg + mf.inset_mm["groove"])
            dist[key]["groove"].append(np.sqrt(np.mean(dd**2)) / sc)
            for b, tag, ins, ix in (
                ("BS", "B_S", "suction bush", 3),
                ("BD", "B_D", "discharge bush", 6),
            ):
                pts = np.vstack(
                    [rois[f"{tag}_{e}"][f] for e in ("arc", "flat") if f in rois[f"{tag}_{e}"]]
                )
                dd = outl[b].inside(
                    T.Pose(d[ix + 2], d[ix], d[ix + 1]).to_body(to_w(pts)), mf.inset_mm[ins]
                )
                dist[key][b].append(np.sqrt(np.mean(dd**2)) / sc)
    dth = (np.degrees(er.theta - mf.theta) + 180) % 360 - 180
    seed_err = (np.degrees(seed - mf.theta) + 180) % 360 - 180
    frame = np.arange(1, len(mf.frames) + 1)
    plt = F._pyplot()
    fig, ax = plt.subplots(figsize=(5.0, 3.2))
    ax.axhline(0, color="#000000", lw=0.6)
    ax.plot(frame, seed_err, "s-", ms=3, lw=0.9, color="#8a9099", label="개선 전 (등속 윤곽 맞춤)")
    ax.plot(frame, dth, "o-", ms=3, lw=1.2, color="#c0392b", label="개선 후 (가장자리 + 홈 중심)")
    ax.set_xlabel("프레임 번호", fontfamily="Malgun Gothic")
    ax.set_ylabel(r"$\theta_{\mathrm{auto}} - \theta_{\mathrm{manual}}$ (°)")
    ax.legend(
        loc="lower center",
        bbox_to_anchor=(0.5, 1.0),
        ncol=2,
        frameon=False,
        prop={"family": "Malgun Gothic", "size": 8},
    )
    fig.tight_layout()
    fig.savefig(out / "crank_error_auto_vs_manual.png", dpi=170)
    plt.close(fig)
    F._write_table(
        out / "crank_error_auto_vs_manual",
        "Crank angle, automatic minus manual (deg): before (constant-speed outline fit) "
        "and after (edges + groove centre)",
        ["frame", "theta_manual_deg", "err_before_deg", "err_after_deg"],
        [
            [int(frame[i]), float(np.degrees(mf.theta[i]) % 360), float(seed_err[i]), float(dth[i])]
            for i in range(len(frame))
        ],
    )
    from bench.pipeline import gap as G

    gaps = {}
    for key, th, dof in (("manual", mf.theta, mf.dof), ("auto", er.theta, er.dof)):
        g = [G.gaps(float(t), d) for t, d in zip(th, dof, strict=True)]
        gaps[key] = {k: np.array([x[k] for x in g]) for k in F.GAPS}
    for k in F.GAPS:
        fig, ax = plt.subplots(figsize=(5.0, 3.2))
        o1, o2 = np.argsort(np.degrees(mf.theta) % 360), np.argsort(np.degrees(er.theta) % 360)
        ax.axhline(0, color="#000000", lw=0.6)
        ax.plot(
            (np.degrees(mf.theta) % 360)[o1],
            gaps["manual"][k][o1],
            "o-",
            ms=3,
            lw=1.0,
            color="#1f2933",
            label="수동 윤곽",
        )
        ax.plot(
            (np.degrees(er.theta) % 360)[o2],
            gaps["auto"][k][o2],
            "s--",
            ms=3,
            lw=1.0,
            color="#c0392b",
            label="자동 (가장자리)",
        )
        ax.set_xlim(0, 360)
        ax.set_xlabel(r"크랭크각 $\theta$ (°)", fontfamily="Malgun Gothic")
        ax.set_ylabel(r"최소 간극 ($\mu$m)", fontfamily="Malgun Gothic")
        ax.set_title(F.GAP_TITLES[k], fontfamily="Malgun Gothic", fontsize=10, pad=22)
        ax.legend(
            loc="lower center",
            bbox_to_anchor=(0.5, 1.0),
            ncol=2,
            frameon=False,
            prop={"family": "Malgun Gothic", "size": 8},
        )
        fig.tight_layout()
        fig.savefig(out / f"clearance_{k[:-3]}_manual_vs_auto.png", dpi=170)
        plt.close(fig)
    F._write_table(
        out / "clearance_manual_vs_auto",
        "Minimum clearance per frame (um): manual contours and the automatic edge chain",
        ["frame", "theta_manual_deg", "theta_auto_deg"]
        + [f"{k[:-3]}_{m}_um" for k in F.GAPS for m in ("manual", "auto")],
        [
            [
                int(frame[i]),
                float(np.degrees(mf.theta[i]) % 360),
                float(np.degrees(er.theta[i]) % 360),
            ]
            + [float(gaps[m][k][i]) for k in F.GAPS for m in ("manual", "auto")]
            for i in range(len(frame))
        ],
    )
    gap_rms = {
        k: float(np.sqrt(np.mean((gaps["auto"][k] - gaps["manual"][k]) ** 2))) for k in F.GAPS
    }
    R.record(
        out,
        "comparison",
        t0,
        {"rpm": rpm},
        s,
        frames=len(images),
        inset=inset,
        scale_um=er.cam.scale_mm * 1e3,
        gaps={k[:-3]: float(np.median(v)) for k, v in gaps["auto"].items()},
        note=f"수동 {man.name} vs 자동 {auto.name}; 크랭크각 RMS {np.sqrt(np.mean(dth**2)):.1f}°; "
        "간극 RMS " + " / ".join(f"{gap_rms[k]:.1f}" for k in F.GAPS) + " um",
    )
    return {
        "rpm": rpm,
        "mf": mf,
        "er": er,
        "dist": {m: {b: float(np.median(v)) for b, v in d.items()} for m, d in dist.items()},
        "crank_rms": float(np.sqrt(np.mean(dth**2))),
        "crank_max": float(np.abs(dth).max()),
        "gap_median": {m: {k: float(np.median(v)) for k, v in g.items()} for m, g in gaps.items()},
        "gap_rms": gap_rms,
        "out": out,
    }


def case_bmp(case: Path) -> Path:
    """results/<condition>/<case>  ->  bmp_input/<condition>/<case>."""

    return case.parents[1].parent / "bmp_input" / case.parent.name / case.name


# --- deck -------------------------------------------------------------------------------------


def _crop(src: Path, box, dst: Path, scale=1.0) -> Path:
    from PIL import Image

    im = Image.open(src).crop(box)
    if scale != 1.0:
        im = im.resize((int(im.width * scale), int(im.height * scale)), Image.LANCZOS)
    im.save(dst)
    return dst


def build(case: Path) -> Path:
    man = R.newest(case, "manual", "case.json")
    auto = R.newest(case, "measure", "dof_9.csv")
    c = comparison(case, man, auto)
    mf, er = c["mf"], c["er"]
    cond, rpm = case.parent.name, c["rpm"]
    work = c["out"]
    prs = Presentation(str(TEMPLATE))
    # keep the template's title slide (slide 1), drop the samples
    ids = prs.slides._sldIdLst
    for sid in list(ids)[1:]:
        prs.part.drop_rel(sid.rId)
        ids.remove(sid)
    layout = next(lay for lay in prs.slide_layouts if lay.name == "Title Subtitle Content")

    # 1. title
    s0 = prs.slides[0]
    for sh in list(s0.shapes):
        if not sh.has_text_frame:
            continue
        t = sh.text_frame.text
        if (
            t.startswith("Applied Fluid Mechanics Lab\nPresentation")
            or t.startswith("Applied Fluid Mechanics Lab\x0bPresentation")
            or "Presentation Format" in t
        ):
            sh.text_frame.text = ""
            fill(
                sh.text_frame.paragraphs[0],
                f"{cond} {rpm} rpm 가시화: 수동 윤곽 기반 부시 간극과 자동 인식 개선",
                32,
                bold=True,
            )
        elif t.startswith("Conference name"):
            sh.text_frame.text = ""
            fill(sh.text_frame.paragraphs[0], "R22 회전 압축기 부시 가시화 시험 | 2026-10-25", 16)
            sh.text_frame.paragraphs[0].alignment = PP_ALIGN.RIGHT
        elif t.startswith("Name, Name"):
            sh.text_frame.text = ""
        elif t.startswith(("Please insert", "Please emphasize", "You can either")):
            sh._element.getparent().remove(sh._element)
    for sh in list(s0.shapes):
        if sh.shape_type == 9 and sh.width < Inches(0.2):  # the speaker-hint arrow
            sh._element.getparent().remove(sh._element)
    band = _crop(
        man / "fit" / "fit_001.png", (0, 34 + 120, 1280, 34 + 120 + 360), work / "title_band.png"
    )
    pic = picture(s0, band, 0.0, 0.0, w=13.333, h=3.87)
    s0.shapes._spTree.remove(pic._element)
    s0.shapes._spTree.insert(2, pic._element)

    # 2. data
    sl = prs.slides.add_slide(layout)
    title(sl, "영상과 수동 윤곽", "44장 한 회전, 일곱 개 윤곽을 프레임마다 표시")
    picture(
        sl,
        _crop(man / "fit" / "fit_001.png", (0, 34, 1280, 1058), work / "frame1.png"),
        0.7,
        1.4,
        w=5.6,
    )
    caption(sl, 0.4, 5.95, 6.2, "프레임 1: 노란 점 = 수동 윤곽, 빨간 선 = 점에 맞춘 도면 윤곽")
    text_box(
        sl,
        6.8,
        1.5,
        6.1,
        4.9,
        [
            "영상: 1280 × 1024 px, 44장 = 크랭크 0.98 회전",
            "- 프레임 속도 미기록: 2000 frame/s로 두면 2741 rpm",
            "윤곽 7개 (ImageJ 다중 점 ROI, 점마다 프레임 번호)",
            "- Vane_D, Vane_S: 베인 양쪽 측면",
            "- B_D / B_S _flat, _arc: 토출 / 흡입 부시의 평면과 곡면",
            "- R_curve: 롤러 그루브 원 양쪽",
            "영상 왼쪽이 토출 쪽 (도면과 같은 방향)",
            "프레임당 점 9 ~ 49개, 점 산포 약 1.6 px",
        ],
    )
    summary(sl, "모든 프레임에 일곱 윤곽이 있어 프레임마다 부시와 그루브를 강체로 맞출 수 있다.")

    # 3. edges are chamfer boundaries
    sl = prs.slides.add_slide(layout)
    title(
        sl, "표시된 가장자리는 모따기 경계", "도면 윤곽을 부품별 거리 {v:δ}만큼 안쪽으로 줄여 맞춤"
    )
    frame1 = man / "fit" / "fit_001.png"
    picture(
        sl,
        _crop(frame1, (360, 34 + 380, 480, 34 + 500), work / "zoom_flat.png", 3.0),
        0.5,
        1.5,
        w=3.3,
    )
    caption(sl, 0.5, 4.85, 3.3, "베인–토출 부시 평면 (120 × 120 px)")
    picture(
        sl,
        _crop(frame1, (180, 34 + 380, 300, 34 + 500), work / "zoom_arc.png", 3.0),
        4.0,
        1.5,
        w=3.3,
    )
    caption(sl, 4.0, 4.85, 3.3, "토출 부시 곡면–그루브")
    ins = mf.inset_mm
    table(
        sl,
        7.7,
        1.55,
        [2.6, 1.3, 1.3],
        ["부품", "{v:δ} (mm)", "잔차 (µm)"],
        [
            ["베인", f"{ins['vane']:.3f}", f"{np.median(mf.rms_um['vane']):.0f}"],
            ["롤러 그루브", f"{ins['groove']:.3f}", f"{np.median(mf.rms_um['groove']):.0f}"],
            [
                "흡입 부시",
                f"{ins['suction bush']:.3f}",
                f"{np.median(mf.rms_um['suction bush']):.0f}",
            ],
            [
                "토출 부시",
                f"{ins['discharge bush']:.3f}",
                f"{np.median(mf.rms_um['discharge bush']):.0f}",
            ],
        ],
    )
    text_box(
        sl,
        7.7,
        3.6,
        5.2,
        2.8,
        [
            "두 부품 사이 어두운 띠 폭 약 0.3 mm (16 ~ 20 px)",
            "- 설계 간극: 평면 {v:c}{r:f} = 13 µm, 곡면 {v:c}{r:c} = 28.5 µm",
            "점은 막이 아니라 각 끝면의 밝은 면 경계",
            "{v:δ}는 44장 전체에서 부품마다 하나로 추정",
        ],
        size=16,
    )
    summary(sl, "가장자리 점은 막 위치가 아니므로, 모따기만큼 줄인 도면 윤곽으로 위치를 맞췄다.")

    # 4. registration and crank angle
    sl = prs.slides.add_slide(layout)
    title(sl, "배율과 크랭크각", "그루브 중심의 행정으로 배율, 회전 속도 변동까지 포함한 크랭크각")
    picture(sl, man / "crank_angle.png", 0.4, 1.45, w=6.1)
    picture(sl, man / "crank_step.png", 6.8, 1.45, w=6.1)
    caption(sl, 0.4, 5.25, 6.1, "프레임별 크랭크각 {v:θ}")
    caption(sl, 6.8, 5.25, 6.1, "프레임당 증가 Δ{v:θ}: 압축 구간에서 느려짐")
    text_box(
        sl,
        0.6,
        5.7,
        12.2,
        0.9,
        [
            f"배율 {mf.camera.s * 1e3:.3f} µm/px = 모델 행정 8.997 mm / 그루브 중심 이동 {mf.stroke_px:.1f} px; "
            f"영상 기울기 {np.degrees(mf.camera.psi):+.2f}°",
        ],
        size=16,
    )
    summary(
        sl,
        f"Δ{{v:θ}}는 {np.diff(np.degrees(mf.theta)).min():.1f} ~ {np.diff(np.degrees(mf.theta)).max():.1f}°/frame로, 등속 가정은 크랭크각을 최대 16° 틀리게 한다.",
    )

    # 5-6. film GIFs
    for side, name in (("in", "흡입"), ("out", "토출")):
        sl = prs.slides.add_slide(layout)
        title(
            sl,
            f"{name} 부시 막 간극 (수동 윤곽)",
            "곡면 {v:h}({v:β}{r:bush})와 평면 {v:h}({v:s}), 크랭크 한 회전 동안",
        )
        picture(sl, man / f"film_profile_{side}_curved.gif", 0.4, 1.5, w=6.1)
        picture(sl, man / f"film_profile_{side}_flat.gif", 6.8, 1.5, w=6.1)
        caption(sl, 0.4, 5.45, 6.1, "{v:β}{r:bush}: 부시 표면 각도, 마우스 쪽 +")
        caption(sl, 6.8, 5.45, 6.1, "{v:s}: 평면 패드 중심에서 거리, 마우스 쪽 +")
        g = c["gap_median"]["manual"]
        summary(
            sl,
            f"최소 간극 중앙값: 곡면 {g[side + '_curved_um']:.0f} µm, 평면 {g[side + '_flat_um']:.0f} µm — 수준의 한계는 8장 참조.",
        )

    # 7. minimum clearances manual vs auto
    sl = prs.slides.add_slide(layout)
    title(sl, "최소 간극: 수동 윤곽과 자동 인식", "네 막의 최소 간극, 크랭크각에 따라")
    for i, k in enumerate(F.GAPS):
        picture(
            sl,
            work / f"clearance_{k[:-3]}_manual_vs_auto.png",
            0.5 + (i % 2) * 6.3,
            1.35 + (i // 2) * 2.62,
            h=2.55,
        )
    summary(
        sl,
        "자동 인식의 최소 간극은 수동 윤곽과 중앙값 7 µm 이내, 프레임별 RMS 17 ~ 33 µm로 일치한다.",
    )

    # 8. limits
    sl = prs.slides.add_slide(layout)
    title(sl, "수동 윤곽으로 알 수 있는 것과 없는 것", "간극의 절대 수준은 수십 µm 불확실")
    text_box(
        sl,
        0.6,
        1.5,
        12.1,
        4.9,
        [
            "곡면 간극이 음수 (흡입 −59 µm, 토출 −105 µm 중앙값): 물리적으로 불가능한 수준",
            "- 부시 평면과 곡면의 모따기가 같다는 가정에 수준이 걸림 (가정이 0.05 mm 틀리면 간극 50 µm 이동)",
            "- 배율 0.2 % 오차 = 8 mm 적층에서 16 µm",
            "- 그루브 중심 궤적이 베인과 0.5° 어긋남 (원근 또는 표시 편향): 좌우 위치 60 µm RMS",
            "부시 평면 표시선이 베인에 대해 15 ~ 27 mrad 기울어진 프레임 (부시가 창 아래쪽에 일부만 보일 때)",
            "- 평면 간극 13 µm로는 2 mrad 이상 기울 수 없음 → 표시 산포",
            "믿을 수 있는 것: 크랭크각, 회전 속도 변동, 사이클 동안의 상대 변화 (점 산포 30 µm / √점 수 ≈ 7 µm)",
        ],
        size=17,
    )
    summary(sl, "절대 간극을 µm로 얻으려면 부시·롤러 끝면 마커와 모따기 치수 측정이 필요하다.")

    # 9. automatic improvement
    sl = prs.slides.add_slide(layout)
    title(sl, "자동 인식 개선: 수동 윤곽 기준", 'field kit의 새 방식 tracker "edges"')
    d, b = c["dist"], BEFORE
    table(
        sl,
        0.5,
        1.5,
        [3.6, 1.65, 1.65, 1.65],
        ["항목", "개선 전", "개선 후", "수동"],
        [
            [
                "배율 (µm/px)",
                f"{b['scale_um']:.3f}",
                f"{er.cam.scale_mm * 1e3:.3f}",
                f"{mf.camera.s * 1e3:.3f}",
            ],
            [
                "크랭크각 오차 RMS / 최대 (°)",
                f"{b['crank_rms_deg']:.1f} / {b['crank_max_deg']:.1f}",
                f"{c['crank_rms']:.1f} / {c['crank_max']:.1f}",
                "기준",
            ],
            [
                "윤곽 거리, 그루브 (px)",
                f"{b['dist_px']['groove']:.1f}",
                f"{d['auto']['groove']:.1f}",
                f"{d['manual']['groove']:.1f}",
            ],
            [
                "윤곽 거리, 흡입 부시 (px)",
                f"{b['dist_px']['BS']:.1f}",
                f"{d['auto']['BS']:.1f}",
                f"{d['manual']['BS']:.1f}",
            ],
            [
                "윤곽 거리, 토출 부시 (px)",
                f"{b['dist_px']['BD']:.1f}",
                f"{d['auto']['BD']:.1f}",
                f"{d['manual']['BD']:.1f}",
            ],
        ],
        good_col=2,
        size=14,
    )
    caption(
        sl,
        0.5,
        3.75,
        8.6,
        "윤곽 거리: 수동 점과 각 방법이 맞춘 윤곽 사이 RMS, 44장 중앙값 (수동 = 표시 산포 하한)",
    )
    picture(sl, work / "crank_error_auto_vs_manual.png", 9.75, 1.4, w=3.4)
    caption(sl, 9.75, 3.65, 3.4, "크랭크각 오차, 프레임별")
    text_box(
        sl,
        0.6,
        4.3,
        12.2,
        2.2,
        [
            "영상 수평 보정: 베인 기울기만큼 회전 (+0.71°)",
            "배율: 베인 자체의 밝은 면 경계 + {v:δ}{r:vane} (기존: 어두운 띠 중심 → 부시 쪽으로 치우침)",
            "크랭크각: 프레임마다 ±15° 탐색 → 그루브 중심을 모델 궤적에 맞춤, 속도 변동 3차 조화항",
            "위치: 밝은 면 경계에 {v:δ}만큼 줄인 도면 윤곽을 맞춤 (그루브 원, 부시 {v:x}, {v:y}, {v:φ})",
        ],
        size=16,
    )
    summary(
        sl,
        "자동 인식이 수동 표시 산포 수준(약 2 px)까지 와서, 수동 표시 없이 같은 결과를 얻는다 (가장자리 단계 9초, 측정 전체 약 3분).",
    )

    # 10. overlay comparison
    sl = prs.slides.add_slide(layout)
    title(sl, "수동 맞춤과 자동 인식 비교", "프레임 20 (하사점 근처)")
    picture(
        sl,
        _crop(man / "fit" / "fit_020.png", (0, 34, 1280, 1058), work / "man20.png"),
        0.7,
        1.4,
        w=5.6,
    )
    picture(
        sl,
        _crop(auto / "fit" / "fit_020.png", (0, 34, 1280, 1058), work / "auto20.png"),
        7.0,
        1.4,
        w=5.6,
    )
    caption(sl, 0.4, 5.95, 6.2, "수동: 노란 점에 맞춘 도면 윤곽")
    caption(sl, 6.7, 5.95, 6.2, "자동: 수평 보정한 영상의 가장자리에 맞춘 도면 윤곽")
    summary(sl, "두 방법의 윤곽이 같은 경계를 따른다; 자동 결과는 프레임별 PNG와 GIF로 남는다.")

    # 11. next
    sl = prs.slides.add_slide(layout)
    title(sl, "다음 단계", "절대 간극과 모델 비교를 위해")
    text_box(
        sl,
        0.6,
        1.5,
        12.1,
        4.9,
        [
            "제품 압력 조건값(흡입·토출·리세스) 확인 → 같은 압력의 모델 궤도 계산 후 비교",
            "프레임 속도 확인 (지금 2000 frame/s 가정, 평균 2741 rpm)",
            "모따기 치수 측정 (베인, 부시 평면·곡면, 그루브) → {v:δ}를 측정값으로 고정",
            "부시·롤러 끝면 마커 (미세 스펙클 도장, 레이저 점) → µm 운동 직접 측정",
            "새 영상은 field kit 1_measure.bat 하나로 같은 결과 (RoiSet zip이 있으면 수동 결과도)",
        ],
        size=18,
    )
    summary(sl, "자동 인식은 수동 표시를 대체할 수 있고, 남은 불확실성은 모따기와 원근 보정이다.")

    out = case / f"{cond}_{rpm}rpm_수동윤곽_간극.pptx"
    try:
        prs.save(str(out))
    except PermissionError:
        out = out.with_name(out.stem + "_new.pptx")
        prs.save(str(out))
    return out


def main(argv: list[str]) -> int:
    case = (
        Path(argv[0]).resolve()
        if argv
        else ROOT / "field_kit" / "results" / "Pressure condition 2" / "2700 RPM"
    )
    print(f"wrote {build(case)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
