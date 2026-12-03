"""Contour-check deck for a long automatic record: every frame with the true contours placed by
the edge chain with the drawing chamfer C0.1 (red) and the chamfer boundary found from the image
alone (blue), as GIFs, plus how far apart the two sit over the record.

    python scripts/make_contour_check_deck.py "field_kit/results/Pressure condition 2/2700 RPM"

Red: CAD outlines at the fitted poses (vane, groove circle, both bushes) -- the edge chain fits
them inset by ``edge_inset_mm`` (0.1 mm, drawing C0.1 at 45 deg seen end-on) to the image edges,
then they are drawn at the true contour. Blue: starting from each red point moved 0.1 mm inward,
the steepest dark -> bright step along the normal within +-8 px (edges.boundary), no model
involved. If the chamfer band is 0.1 mm wide everywhere, blue runs 0.1 mm inside red.

Figures (one plot per file, PNG + Tecplot .dat) and GIFs go to
``<case>/contour_check_<frames>f_<inset>`` (logged in ``runs.txt``, bench/runs.py); the deck
to ``<case>/<condition>_<rpm>rpm_윤곽감지_검증.pptx``. Built on the lab template.
"""

from __future__ import annotations

import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / "scripts"), str(ROOT / "src")]

from make_visualisation_deck import (  # noqa: E402
    TEMPLATE,
    WHITE,
    caption,
    case_bmp,
    fill,
    picture,
    summary,
    table,
    text_box,
    title,
)
from pptx import Presentation  # noqa: E402
from pptx.enum.text import PP_ALIGN  # noqa: E402
from pptx.util import Inches  # noqa: E402

from bench import field as F  # noqa: E402
from bench import manual as M  # noqa: E402
from bench import runs as R  # noqa: E402
from bench import truth as T  # noqa: E402
from bench.pipeline import edges as E  # noqa: E402
from bench.pipeline import gap as G  # noqa: E402

KIT = ROOT / "field_kit"
BODIES = ("vane", "groove", "BS", "BD")
BODY_KO = {"vane": "베인", "groove": "롤러 그루브", "BS": "흡입 부시", "BD": "토출 부시"}
INSET_KEY = {"vane": "vane", "groove": "groove", "BS": "suction_bush", "BD": "discharge_bush"}
GREYS = 64  # GIF grey levels (fewer levels -> smaller GIF)
RED, BLUE = GREYS, GREYS + 1
CROP_PX = 360
OVERVIEW_EVERY = 2  # overview GIF: every 2nd frame (deck size)
GIF_MS = 100


# --- tracking ---------------------------------------------------------------------------------


def track(case: Path, limit: int | None = None):
    bmp = case_bmp(case)
    s = F.load_settings(KIT / "settings.json", bmp)
    if limit:
        s["max_frames"] = limit
    rpm = F.rpm_of(bmp)
    T.select_orbit(rpm if rpm in T.available_rpms() else int(s["model_rpm"]))
    files = F.frame_files(bmp, s)
    images = [F.read_frame(p, s) for p in files]
    print(f"{len(files)} frames, tracking ...", flush=True)
    cam, seed, _, vane = F.vane_registration(images, s, rpm)
    ins = {**E.DEFAULT_INSET_MM, **(s.get("edge_inset_mm") or {})}
    er = E.run(images, cam, vane.tilt_deg, (vane.left_px, vane.right_px), seed, ins)
    return s, rpm, files, images, er, ins


def contours(er, k: int) -> dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]]:
    """True contours (world mm), body-inward normals and a visibility mask, per body."""

    th, d = float(er.theta[k]), er.dof[k]
    out = {}
    p, n = E._outline(T.OUTLINES["F"], 0.03, 0.0)
    out["vane"] = (p, n, np.ones(len(p), bool))
    a = np.arange(0.0, 2 * np.pi, 0.03 / E.R_GROOVE)
    u = np.c_[np.cos(a), np.sin(a)]
    p = T.groove_centre_mm(th, d) + E.R_GROOVE * u
    out["groove"] = (p, u, np.abs(p[:, 0]) > E.VANE_MM / 2 + 0.15)  # behind the vane: unseen
    for b, ix in (("BS", 3), ("BD", 6)):
        pose = T.Pose(d[ix + 2], d[ix], d[ix + 1])
        q, nb = E._outline(T.OUTLINES[b], 0.03, 0.0)
        out[b] = (pose.to_world(q), nb @ E._rot(pose.angle).T, np.ones(len(q), bool))
    return out


def detect(er, img: np.ndarray, k: int, ins: dict) -> dict:
    """Per body: red points, blue points (NaN where no edge) and the blue offset inside red."""

    e = E.EdgeImage(img, er.cams[k])
    res = {}
    for b, (p, n, vis) in contours(er, k).items():
        start = p + ins[INSET_KEY[b]] * n
        shift = E.boundary(e, start, n)
        shift[~vis] = np.nan
        off = ins[INSET_KEY[b]] + shift  # mm inside the true contour
        res[b] = (p, p + off[:, None] * n, off)
    return res


# --- drawing ----------------------------------------------------------------------------------


def _palette() -> list[int]:
    g = np.linspace(0, 255, GREYS).astype(int)
    pal = [v for x in g for v in (x, x, x)] + [235, 30, 30, 40, 120, 255]
    return pal + [0] * (768 - len(pal))


def _canvas(img: np.ndarray, box, scale: float):
    from PIL import Image

    c0, r0, c1, r1 = box
    im = Image.fromarray(img[r0:r1, c0:c1])
    if scale != 1.0:
        im = im.resize((int((c1 - c0) * scale), int((r1 - r0) * scale)), Image.LANCZOS)
    q = (np.asarray(im, np.float32) * (GREYS - 1) / 255 + 0.5).astype(np.uint8)
    out = Image.fromarray(q, "P")
    out.putpalette(_palette())
    return out


def _draw(canvas, cam, det: dict, box, scale: float, width: int) -> None:
    from PIL import ImageDraw

    dr = ImageDraw.Draw(canvas)
    c0, r0 = box[0], box[1]

    def px(w):
        q = cam.to_pixel(w)
        return np.c_[(q[:, 0] - c0) * scale, (q[:, 1] - r0) * scale]

    for red, blue, off in det.values():
        ok = np.isfinite(off)
        bp = px(np.where(ok[:, None], blue, 0.0))
        run = []
        for i in range(len(off)):  # blue: consecutive detected points
            if ok[i] and (not run or np.hypot(*(bp[i] - run[-1])) < 4 * scale):
                run.append(bp[i])
                continue
            if len(run) > 1:
                dr.line([tuple(v) for v in run], fill=BLUE, width=width)
            run = [bp[i]] if ok[i] else []
        if len(run) > 1:
            dr.line([tuple(v) for v in run], fill=BLUE, width=width)
        rp = px(np.vstack([red, red[:1]]))
        dr.line([tuple(v) for v in rp], fill=RED, width=width)


def gifs(out: Path, files, images, er, ins) -> dict:
    """Overview GIF (half size) and one tracking crop per bush; returns the offsets per frame."""

    from PIL import Image

    imgs = E.level(images, er.tilts)
    h, w = imgs[0].shape
    frames = {"overview": [], "BS": [], "BD": []}
    stats = []
    for k, img in enumerate(imgs):
        det = detect(er, img, k, ins)
        stats.append({b: det[b][2] for b in BODIES})
        if k % OVERVIEW_EVERY == 0:
            frames["overview"].append(_canvas(img, (0, 0, w, h), 0.5))
            _draw(frames["overview"][-1], er.cams[k], det, (0, 0, w, h), 0.5, 1)
        for b in ("BS", "BD"):
            c = er.cams[k].to_pixel(det[b][0]).mean(0)
            c0 = int(np.clip(c[0] - CROP_PX / 2, 0, w - CROP_PX))
            r0 = int(np.clip(c[1] - CROP_PX / 2, 0, h - CROP_PX))
            box = (c0, r0, c0 + CROP_PX, r0 + CROP_PX)
            frames[b].append(_canvas(img, box, 1.0))
            _draw(frames[b][-1], er.cams[k], det, box, 1.0, 1)
        if k % 50 == 0:
            print(f"  overlay {k + 1}/{len(imgs)}", flush=True)
    paths = {}
    for key, fr in frames.items():
        paths[key] = out / f"contour_{key}.gif"
        fr[0].save(paths[key], save_all=True, append_images=fr[1:], duration=GIF_MS, loop=0)
        fr[0].convert("RGB").save(out / f"contour_{key}_frame001.png")
    # one still per bush at full scale x2 for the legend slide
    k = len(imgs) // 2
    for b in ("BS", "BD"):
        im = frames[b][k].resize((CROP_PX * 2, CROP_PX * 2), Image.NEAREST)
        im.convert("RGB").save(out / f"contour_{b}_still.png")
    return {"stats": stats, "gifs": paths, "still_frame": k + 1}


# --- figures ----------------------------------------------------------------------------------


def figures(out: Path, er, stats, fps: float, rpm: int, ins: dict) -> dict:
    plt = F._pyplot()
    n = len(stats)
    frame = np.arange(1, n + 1)
    med = {
        b: np.array([np.nanmedian(s[b]) if np.isfinite(s[b]).any() else np.nan for s in stats])
        for b in BODIES
    }
    cov = {b: np.array([np.isfinite(s[b]).mean() for s in stats]) for b in BODIES}
    F._write_table(
        out / "edge_offset",
        "Blue (image-only chamfer boundary) inside red (true contour), median per frame (mm); "
        "coverage = share of contour points with an edge found",
        ["frame"] + [f"{b}_offset_mm" for b in BODIES] + [f"{b}_coverage" for b in BODIES],
        [
            [int(frame[i])]
            + [float(med[b][i]) for b in BODIES]
            + [float(cov[b][i]) for b in BODIES]
            for i in range(n)
        ],
    )
    colors = {"vane": "#555555", "groove": "#2a7ab9", "BS": "#c0392b", "BD": "#e08a1e"}
    fig, ax = plt.subplots(figsize=(7.0, 3.4))
    for b in BODIES:
        ax.plot(frame, med[b], ".", ms=2.5, color=colors[b], label=BODY_KO[b])
    ax.axhline(ins["vane"], color="k", lw=0.8, ls="--")
    ax.set_xlabel("프레임 번호")
    ax.set_ylabel("파란 선의 빨간 선 안쪽 거리 (mm)")
    ax.set_xlim(0, n + 1)
    ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1.0), frameon=False, fontsize=9)
    fig.tight_layout()
    fig.savefig(out / "edge_offset.png", dpi=170)
    plt.close(fig)

    th = np.unwrap(er.theta)
    dth = np.degrees(np.diff(th))
    cyc = np.floor((th - th[0]) / (2 * np.pi)).astype(int)
    F._write_table(
        out / "crank_angle",
        f"Crank angle per frame, edge chain; speed from the frame rate {fps:g} frame/s",
        ["frame", "theta_deg", "cycle", "dtheta_deg", "speed_rpm"],
        [
            [
                int(frame[i]),
                float(np.degrees(er.theta[i]) % 360),
                int(cyc[i]),
                float(dth[i - 1]) if i else float("nan"),
                float(dth[i - 1] * fps / 6.0) if i else float("nan"),
            ]
            for i in range(n)
        ],
    )
    fig, ax = plt.subplots(figsize=(7.0, 3.0))
    ax.plot(frame[1:], dth * fps / 6.0, "-", lw=0.8, color="#c0392b")
    ax.axhline(rpm, color="k", lw=0.8, ls="--")
    ax.set_xlabel("프레임 번호")
    ax.set_ylabel("회전수 (rpm)")
    ax.set_xlim(0, n + 1)
    fig.tight_layout()
    fig.savefig(out / "speed.png", dpi=170)
    plt.close(fig)

    gm = [G.gaps(float(t), d) for t, d in zip(er.theta, er.dof, strict=True)]
    F._write_table(
        out / "clearance_4",
        "Minimum clearance of the four bush films per frame, edge chain, C0.1 insets (um)",
        ["frame", "theta_deg", "cycle"] + list(F.GAPS),
        [
            [int(frame[i]), float(np.degrees(er.theta[i]) % 360), int(cyc[i])]
            + [float(gm[i][k]) for k in F.GAPS]
            for i in range(n)
        ],
    )
    cmap = plt.get_cmap("viridis")
    spread = {}
    for key in F.GAPS:
        v = np.array([g[key] for g in gm])
        fig, ax = plt.subplots(figsize=(5.6, 3.2))
        for c in range(cyc.max() + 1):
            m = cyc == c
            ax.plot(
                np.degrees(er.theta[m]) % 360,
                v[m],
                ".",
                ms=3,
                color=cmap(c / max(cyc.max(), 1)),
                label=f"{c + 1}",
            )
        ax.set_xlabel("크랭크각 θ (°)")
        ax.set_ylabel("최소 간극 (µm)")
        ax.set_xlim(0, 360)
        ax.legend(
            title="사이클",
            loc="upper left",
            bbox_to_anchor=(1.01, 1.0),
            frameon=False,
            fontsize=7,
            title_fontsize=8,
        )
        fig.tight_layout()
        fig.savefig(out / f"clearance_{key[:-3]}_cycles.png", dpi=170)
        plt.close(fig)
        # cycle-to-cycle spread: SD within 10-deg crank bins, median over bins
        bins = (np.degrees(er.theta) % 360 // 10).astype(int)
        sd = [np.std(v[bins == j]) for j in range(36) if (bins == j).sum() >= 3]
        spread[key] = (float(np.median(v)), float(np.median(sd)))
    allv = {b: np.concatenate([s[b] for s in stats]) for b in BODIES}
    return {
        "offset": {
            b: (
                float(np.nanmedian(allv[b])),
                float(np.nanpercentile(allv[b], 25)),
                float(np.nanpercentile(allv[b], 75)),
                float(np.isfinite(allv[b]).mean()),
            )
            for b in BODIES
        },
        "frame_median_sd": {b: float(np.nanstd(med[b])) for b in BODIES},
        "speed": (
            float(np.mean(dth) * fps / 6.0),
            float(np.min(dth) * fps / 6.0),
            float(np.max(dth) * fps / 6.0),
        ),
        "revs": float((th[-1] - th[0]) / (2 * np.pi)),
        "spread": spread,
        "cycles": int(cyc.max() + 1),
    }


def vs_manual(case: Path, rpm: int, er, ins: dict) -> dict | None:
    """Crank angle and clearances of the edge chain vs the manual contours (first record)."""

    roi = sorted(case_bmp(case).glob("RoiSet*.zip"))
    if not roi:
        return None
    rois = M.read_roiset(roi[0])
    mf = M.fit(rois, rpm, ins)
    idx = np.array(mf.frames)
    dth = (np.degrees(er.theta[idx] - mf.theta) + 180) % 360 - 180
    gaps = {}
    for key in F.GAPS:
        va = np.array([G.gaps(float(er.theta[i]), er.dof[i])[key] for i in idx])
        vm = np.array([G.gaps(float(t), d)[key] for t, d in zip(mf.theta, mf.dof, strict=True)])
        gaps[key] = (
            float(np.median(va)),
            float(np.median(vm)),
            float(np.sqrt(np.mean((va - vm) ** 2))),
        )
    return {
        "n": len(idx),
        "crank_rms": float(np.sqrt(np.mean(dth**2))),
        "crank_max": float(np.abs(dth).max()),
        "gaps": gaps,
    }


# --- deck -------------------------------------------------------------------------------------


def build(case: Path, limit: int | None = None) -> Path:
    t0 = time.time()
    s, rpm, files, images, er, ins = track(case, limit)
    out = R.new_dir(case, R.name("contour_check", len(files), R.inset_tag(ins)))
    fps = float(s["frame_rate_fps"])
    g = gifs(out, files, images, er, ins)
    del images
    fig = figures(out, er, g["stats"], fps, rpm, ins)
    man = vs_manual(case, rpm, er, ins)
    cond = case.parent.name

    prs = Presentation(str(TEMPLATE))
    ids = prs.slides._sldIdLst
    for sid in list(ids)[1:]:
        prs.part.drop_rel(sid.rId)
        ids.remove(sid)
    layout = next(lay for lay in prs.slide_layouts if lay.name == "Title Subtitle Content")
    s0 = prs.slides[0]
    for sh in list(s0.shapes):
        if not sh.has_text_frame:
            continue
        t = sh.text_frame.text
        if "Presentation" in t and "Applied Fluid Mechanics Lab" in t or "Presentation Format" in t:
            sh.text_frame.text = ""
            fill(
                sh.text_frame.paragraphs[0],
                f"{cond} {rpm} rpm 10 사이클: 자동 윤곽 감지 검증 (모따기 C0.1)",
                32,
                bold=True,
            )
        elif t.startswith("Conference name"):
            sh.text_frame.text = ""
            fill(sh.text_frame.paragraphs[0], "R22 회전 압축기 부시 가시화 시험 | 2026-10-26", 16)
            sh.text_frame.paragraphs[0].alignment = PP_ALIGN.RIGHT
        elif t.startswith("Name, Name"):
            sh.text_frame.text = ""
        elif t.startswith(("Please insert", "Please emphasize", "You can either")):
            sh._element.getparent().remove(sh._element)
    for sh in list(s0.shapes):
        if sh.shape_type == 9 and sh.width < Inches(0.2):
            sh._element.getparent().remove(sh._element)

    n = len(files)
    sp, revs = fig["speed"], fig["revs"]
    # 2. data and legend
    sl = prs.slides.add_slide(layout)
    title(
        sl,
        "데이터와 표시 방법",
        "빨간 선 = 모따기 C0.1 반영 실제 윤곽, 파란 선 = 영상만으로 찾은 모따기 경계",
    )
    picture(sl, out / "contour_BD_still.png", 0.5, 1.45, h=4.7)
    caption(
        sl, 0.5, 6.17, 4.7, f"프레임 {g['still_frame']} 토출 부시 부근 (360 × 360 px, 2배 확대)"
    )
    text_box(
        sl,
        5.7,
        1.5,
        7.2,
        5.0,
        [
            f"영상: {n}장 (1280 × 1024 px), {fps:g} frame/s, 목표 {rpm} rpm",
            f"- 크랭크 {revs:.2f} 회전, 평균 {sp[0]:.0f} rpm (프레임별 {sp[1]:.0f} ~ {sp[2]:.0f})",
            '빨간 선: 자동 감지 (tracker "edges")가 맞춘 도면 윤곽',
            "- 모따기 경계에 도면 윤곽을 0.1 mm 줄여 맞춘 뒤, 줄이기 전 실제 윤곽으로 표시",
            "- 베인, 롤러 그루브 원, 흡입·토출 부시",
            "파란 선: 영상만으로 찾은 모따기 경계",
            "- 빨간 선에서 0.1 mm 안쪽 점을 기준으로 법선 ±8 px 안의 가장 급한 어둠 → 밝음 경계",
            "- 경계가 약하면 (1 grey level/px 미만) 표시하지 않음",
            "모따기 폭이 어디서나 0.1 mm면 파란 선은 빨간 선 안쪽 0.1 mm (5.6 px)를 따라간다",
        ],
        size=16,
    )
    summary(sl, "두 선의 간격이 0.1 mm에서 벗어나는 곳이 모따기 가정 또는 자동 맞춤이 틀린 곳이다.")

    # 3. overview GIF
    sl = prs.slides.add_slide(layout)
    title(
        sl,
        f"전체 화면 {n}장 중 {OVERVIEW_EVERY}장에 1장",
        "프레임마다 자동 감지 윤곽 (빨강)과 영상 경계 (파랑), 절반 크기",
    )
    picture(sl, g["gifs"]["overview"], 0.5, 1.4, h=5.1)
    off = fig["offset"]
    text_box(
        sl,
        7.1,
        1.5,
        5.8,
        4.9,
        [
            "파란 선이 빨간 선 안쪽에 있는 거리 (모든 프레임과 점의 중앙값):",
            *[
                f"- {BODY_KO[b]}: {off[b][0]:.3f} mm (사분위 {off[b][1]:.3f} ~ {off[b][2]:.3f}), "
                f"경계 검출 {off[b][3] * 100:.0f} %"
                for b in BODIES
            ],
            "C0.1이 맞으면 모두 0.100 mm",
            f"재생 {GIF_MS} ms/장 (실제의 {GIF_MS / 1000 * fps / OVERVIEW_EVERY:.0f}배 느림)",
            "부시 확대 GIF (다음 장)는 모든 프레임",
        ],
        size=16,
    )
    summary(sl, "윤곽이 10 사이클 내내 부품을 따라가는지, 두 선의 간격이 일정한지를 본다.")

    # 4. bush crops
    sl = prs.slides.add_slide(layout)
    title(sl, "부시 확대", "부시를 따라 움직이는 360 × 360 px 창, 원래 해상도")
    picture(sl, g["gifs"]["BS"], 0.6, 1.4, h=4.8)
    caption(sl, 0.6, 6.22, 4.8, "흡입 부시 (영상 오른쪽)")
    picture(sl, g["gifs"]["BD"], 6.0, 1.4, h=4.8)
    caption(sl, 6.0, 6.22, 4.8, "토출 부시 (영상 왼쪽)")
    text_box(
        sl,
        11.2,
        1.5,
        1.9,
        4.8,
        [
            "빨강: C0.1 반영 윤곽",
            "파랑: 영상 경계",
            "곡면 쪽은 그루브 원과 부시 곡면이 함께 보인다",
        ],
        size=14,
    )
    summary(sl, "부시 곡면과 평면에서 파란 선이 빨간 선과 나란히 가는지 확인한다.")

    # 5. offset over the record
    sl = prs.slides.add_slide(layout)
    title(
        sl,
        "모따기 경계 간격의 프레임별 변화",
        "파란 선이 빨간 선 안쪽에 있는 거리, 프레임마다 중앙값",
    )
    picture(sl, out / "edge_offset.png", 0.4, 1.4, w=8.2)
    table(
        sl,
        8.9,
        1.5,
        [1.6, 1.25, 1.25],
        ["부품", "중앙값 (mm)", "프레임 간 SD (mm)"],
        [[BODY_KO[b], f"{off[b][0]:.3f}", f"{fig['frame_median_sd'][b]:.3f}"] for b in BODIES],
        size=13,
    )
    text_box(
        sl,
        8.9,
        3.6,
        4.1,
        2.8,
        [
            "점선: C0.1 (0.1 mm)",
            "SD = 표준편차 (standard deviation)",
            "부품별 간격이 0.1 mm와 다르면 그 부품의 실제 모따기 폭이 C0.1과 다르거나 윤곽 자세가 어긋난 것",
        ],
        size=14,
    )
    summary(
        sl,
        "간격이 프레임마다 흔들리지 않으면 자동 감지는 안정적이고, 0.1 mm와의 차이는 모따기 폭 차이다.",
    )

    # 6. speed
    sl = prs.slides.add_slide(layout)
    title(sl, "크랭크각과 회전수", f"{fps:g} frame/s 기준, 프레임당 크랭크각 증가에서 회전수")
    picture(sl, out / "speed.png", 0.4, 1.5, w=8.4)
    text_box(
        sl,
        9.1,
        1.6,
        3.9,
        4.6,
        [
            f"{revs:.2f} 회전 ({fig['cycles']} 사이클 구간)",
            f"평균 {sp[0]:.0f} rpm (목표 {rpm})",
            f"프레임별 {sp[1]:.0f} ~ {sp[2]:.0f} rpm",
            "크랭크각 = 선형 + 3차 고조파 (회전 속도 변동), 그루브 중심을 모델 궤적에 맞춤",
        ],
        size=16,
    )
    summary(sl, "회전 속도 변동이 사이클마다 반복되는지 본다.")

    # 7. cycle repeatability
    sl = prs.slides.add_slide(layout)
    title(sl, "사이클 반복성", "최소 간극을 크랭크각에 대해 사이클별 색으로 겹침 (C0.1)")
    for j, key in enumerate(F.GAPS):
        x, y = 0.3 + (j % 2) * 6.5, 1.35 + (j // 2) * 2.62
        picture(sl, out / f"clearance_{key[:-3]}_cycles.png", x, y, h=2.55)
        text_box(
            sl,
            x + 4.55,
            y + 0.9,
            1.8,
            0.6,
            [F.GAP_TITLES[key].replace(" 최소 간극", "")],
            size=14,
            bullet=False,
        )
    summary(
        sl,
        "같은 크랭크각에서 사이클 간 흩어짐이 자동 감지의 반복 정밀도다 (절대 수준은 아직 미검증).",
    )

    # 8. numbers
    sl = prs.slides.add_slide(layout)
    title(sl, "정리", "자동 감지 반복성과 수동 윤곽 대비 (첫 44장)")
    rows = []
    for key in F.GAPS:
        med, sd = fig["spread"][key]
        row = [F.GAP_TITLES[key].replace(" 최소 간극", ""), f"{med:.1f}", f"{sd:.1f}"]
        if man:
            a, m_, r = man["gaps"][key]
            row += [f"{m_:.1f}", f"{r:.1f}"]
        rows.append(row)
    head = ["막", "중앙값 (µm)", "사이클 간 SD (µm)"]
    widths = [2.8, 1.7, 2.0]
    if man:
        head += ["수동 중앙값 (µm)", "수동 대비 RMS (µm)"]
        widths += [2.0, 2.2]
    table(sl, 0.5, 1.5, widths, head, rows, size=14)
    lines = ["사이클 간 SD: 크랭크각 10° 구간마다 사이클 간 표준편차의 중앙값"]
    if man:
        lines += [
            f"수동 윤곽 대비 크랭크각 오차 (첫 {man['n']}장): RMS {man['crank_rms']:.1f}°, "
            f"최대 {man['crank_max']:.1f}°",
            "RMS = 제곱평균제곱근 (root mean square). 수동 윤곽도 같은 C0.1로 맞춤",
        ]
    text_box(sl, 0.5, 4.0, 12.3, 2.4, lines, size=16)
    summary(
        sl, "반복 정밀도와 수동 대비 오차를 함께 보고, 모따기 폭은 면별 실측으로 확정해야 한다."
    )

    for sl in prs.slides:
        if sl.shapes.title is not None and sl != s0:
            for p in sl.shapes.title.text_frame.paragraphs:
                for r in p.runs:
                    r.font.color.rgb = WHITE
    path = (out if limit else case) / f"{cond}_{rpm}rpm_윤곽감지_검증.pptx"
    try:
        prs.save(str(path))
    except PermissionError:
        path = path.with_name(path.stem + "_new.pptx")
        prs.save(str(path))
    R.record(
        out,
        "contour_check",
        t0,
        {"rpm": rpm},
        s,
        frames=len(files),
        inset=ins,
        scale_um=er.cam.scale_mm * 1e3,
        note="파랑-빨강 간격 중앙값 "
        + " / ".join(f"{fig['offset'][b][0]:.3f}" for b in BODIES)
        + f" mm (베인/그루브/흡입/토출); 발표자료 {path.name}",
    )
    return path


def main(argv: list[str]) -> int:
    case = Path(argv[0]).resolve() if argv else KIT / "results" / "Pressure condition 2" / "2700 RPM"
    print(f"wrote {build(case, int(argv[1]) if len(argv) > 1 else None)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
