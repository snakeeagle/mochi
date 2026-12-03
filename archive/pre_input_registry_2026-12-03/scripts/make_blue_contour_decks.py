"""One eight-slide deck on the manual ("blue") contours measured without the CAD outlines.

    python scripts/make_blue_contour_decks.py ["field_kit/results/Pressure condition 2/2700 RPM"]

(1) calibration from the visible vane width 7.798 mm between the dark-gap edges (q = 0.3), (2) frame-to-frame repeatability of the
blue contours over the cycle, (3) bush flat / arc shape and dimensions, (4) clearances measured
straight from the contours moved 0.1 mm (C0.1) along their normals. Analysis:
scripts/blue_contour_analysis.py. Each step writes a work folder (bench/runs.py naming, figures
one plot per file, PNG + Tecplot .dat, logged in runs.txt) and adds two slides to the single
deck DECK in the case folder, built on the lab template.
"""

from __future__ import annotations

import dataclasses
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / "scripts"), str(ROOT / "src")]

import blue_contour_analysis as B  # noqa: E402
from make_visualisation_deck import (  # noqa: E402
    TEMPLATE,
    caption,
    picture,
    summary,
    table,
    text_box,
    title,
)
from pptx import Presentation  # noqa: E402

from bench import field as F  # noqa: E402
from bench import manual as M  # noqa: E402
from bench import runs as R  # noqa: E402
from vane_dark_frame import QS, run_blocks  # noqa: E402
from vane_dark_trim import trim_fit  # noqa: E402
from vane_fit_frame import FLANKS, fit_frame  # noqa: E402
from vane_method_repeat import GRID, curves  # noqa: E402

COL = {"BS": "#1f6fb4", "BD": "#c0392b", "Vane_D": "#7f8c8d", "Vane_S": "#2c3e50"}
FACE_KO = {"flat": "평면", "arc": "곡면"}
GAP_KO = {
    "in_curved": "흡입 곡면",
    "in_flat": "흡입 평면",
    "out_curved": "토출 곡면",
    "out_flat": "토출 평면",
}
GROOVE_R = 7.998  # roller groove radius given by the user (code CAD 8.0005)
DECK = "제품압력_2700rpm_수동윤곽_분석.pptx"
MANUAL_CAD_UM = {"in_curved": -87.4, "in_flat": 49.4, "out_curved": -125.6, "out_flat": -30.6}


def _plt():
    plt = F._pyplot()
    plt.rcParams["font.size"] = 11
    return plt


def _save(fig, path: Path):
    fig.tight_layout()
    fig.savefig(path, dpi=170)
    import matplotlib.pyplot as plt

    plt.close(fig)
    return path


def _deck() -> Presentation:
    prs = Presentation(str(TEMPLATE))
    ids = prs.slides._sldIdLst
    for sid in list(ids):
        prs.part.drop_rel(sid.rId)
        ids.remove(sid)
    return prs


def _slide(prs, t, sub):
    layout = next(lay for lay in prs.slide_layouts if lay.name == "Title Subtitle Content")
    sl = prs.slides.add_slide(layout)
    title(sl, t, sub)
    return sl


def _save_deck(prs, path: Path) -> Path:
    try:
        prs.save(str(path))
    except PermissionError:
        path = path.with_name(path.stem + "_new.pptx")
        prs.save(str(path))
    return path


# --- (1) calibration --------------------------------------------------------------------------

DARK_Q = 0.3
CUT_PX = 3.0
# other edge definitions, measured earlier (runs.txt): (label, width px, frame SD px, frames)
OTHER_EDGES = [
    ("기울기 최대점 ±14 px, 3 px 밖 제외", 432.86, 0.23, "10장"),
    ("어두운 경계 q = 0.2, 3 px 밖 제외", 436.36, None, "프레임 1"),
    ("어두운 경계 q = 0.1, 3 px 밖 제외", 437.61, None, "프레임 1"),
]


def calibrate_dark(bmp, rois, frames):
    """Scale and tilt from the dark-gap onset of both vane flanks in every frame: q = 0.3,
    9-row blocks about the manual flank lines, two parallel lines (one slope) per frame with
    blocks beyond 3 px dropped and refitted (scripts/vane_dark_trim.py). Scale = 7.798 mm over
    the mean width, tilt = mean slope; ``flank`` holds the kept edge points of all frames
    (main() puts the manual flank points back for the contour analysis)."""

    s = F.load_settings(ROOT / "field_kit" / "settings.json", bmp)
    files = F.frame_files(bmp, s)
    j = QS.index(DARK_Q) + 1
    fits, pts_all, keeps = [], [], []
    for f in frames:
        img = F.read_frame(files[f], s).astype(float)
        res, _ = run_blocks(img, fit_frame(rois, f), 9)
        pts = {v: res[v][~np.isnan(res[v][:, j])][:, [j, 0]] for v in FLANKS}
        ft, keep, _ = trim_fit(pts, CUT_PX)
        fits.append(ft)
        pts_all.append(pts)
        keeps.append(keep)
    w = np.array([ft["width_px"] for ft in fits])
    b = float(np.mean([ft["b"] for ft in fits]))
    cal = B.Calib(
        s=B.VANE_VISIBLE_MM / float(w.mean()),
        tilt=float(np.arctan(b)),
        a={v: float(np.mean([ft["a"][v] for ft in fits])) for v in FLANKS},
        width_px=float(w.mean()),
        width_frame_px=w,
        flank={
            v: np.vstack([p[v][k[v]] for p, k in zip(pts_all, keeps, strict=True)]) for v in FLANKS
        },
    )
    kept = float(np.mean([np.concatenate([k[v] for v in FLANKS]).mean() for k in keeps]))
    return cal, [curves(p, ft, k) for p, ft, k in zip(pts_all, fits, keeps, strict=True)], kept


def deck1(prs, case, rois, frames, cal, cal_man, local, kept, t0):
    out = R.new_dir(case, R.name("calibration", len(frames), f"dark{DARK_Q:g}"))
    plt = _plt()
    s_um = cal.s * 1e3
    w = cal.width_frame_px
    fr = np.array(frames) + 1
    fig, ax = plt.subplots(figsize=(6.2, 3.4))
    ax.plot(fr, w, "o-", ms=3, color="#2c3e50")
    ax.axhline(w.mean(), color="#c0392b", lw=1, ls="--")
    ax.set_xlabel("프레임 번호")
    ax.set_ylabel("베인 폭 (px)")
    _save(fig, out / "vane_width_per_frame.png")
    F._write_table(
        out / "vane_width_per_frame",
        f"Vane width per frame from the dark-gap onset (q = {DARK_Q}, 9-row blocks, blocks beyond "
        f"{CUT_PX:g} px dropped), px and mm at the mean-width scale {s_um:.3f} um/px",
        ["frame", "width_px", "width_mm"],
        [[int(f), float(a), float(a * cal.s)] for f, a in zip(fr, w, strict=True)],
    )
    a = np.array([c["width"] for c in local])
    mean = np.nanmean(a, 0)
    sd = np.nanstd(a, 0)
    ok = ~np.isnan(mean)
    fig, ax = plt.subplots(figsize=(6.2, 3.4))
    ax.fill_between(GRID[ok], (mean - sd)[ok], (mean + sd)[ok], color="#7fb3e0", lw=0)
    ax.plot(GRID[ok], mean[ok], "-", color=COL["BS"], lw=1.6)
    ax.axhline(cal.width_px, color="#c0392b", lw=1, ls="--")
    ax.set_xlabel("영상 세로 위치 (px)")
    ax.set_ylabel("국소 베인 폭 (px)")
    _save(fig, out / "vane_local_width.png")
    F._write_table(
        out / "vane_local_width",
        "Local vane width (distance between the two dark-gap edges at the same image row, px), "
        f"mean and SD over {len(frames)} frames",
        ["row_px", "width_mean_px", "width_sd_px"],
        [
            [float(r), float(m), float(d)]
            for r, m, d in zip(GRID[ok], mean[ok], sd[ok], strict=True)
        ],
    )
    lo, hi = float(np.nanmin(mean)), float(np.nanmax(mean))
    bow_pct = (hi - lo) / 2 / cal.width_px * 100
    widths = [cal.width_px] + [r[1] for r in OTHER_EDGES]

    sl = _slide(
        prs,
        "베인 폭 기준 캘리브레이션",
        f"보이는 베인 폭 7.798 mm (7.998 − 2 × C0.1), 가장자리 = 어두운 틈 경계 q = {DARK_Q}",
    )
    picture(sl, out / "vane_width_per_frame.png", 0.4, 1.45, w=6.6)
    caption(sl, 0.4, 5.15, 6.6, f"프레임별 베인 폭 ({len(frames)}장), 점선 = 평균")
    text_box(
        sl,
        7.3,
        1.5,
        5.7,
        4.2,
        [
            f"가장자리: 틈 쪽 어두운 밝기 + {DARK_Q} × (밝은 면 − 어두운 밝기) 를 처음 넘는 위치",
            "9줄 평균 블록, 두 측면을 기울기가 같은 평행선으로 맞춤, 3 px 밖 블록 제외 후 재맞춤"
            f" (블록 {kept * 100:.0f} % 사용)",
            f"폭 {cal.width_px:.2f} ± {w.std():.2f} px (프레임 간 표준편차, 범위 "
            f"{w.min():.2f}–{w.max():.2f})",
            f"→ 배율 {s_um:.3f} µm/px, 영상 기울기 {np.degrees(cal.tilt):+.3f}°",
            f"기존 수동 점: {cal_man.width_px:.2f} px, {cal_man.s * 1e3:.3f} µm/px, 프레임 간 "
            f"{cal_man.width_frame_px.std():.2f} px",
        ],
        size=15,
    )
    summary(sl, f"어두운 경계 기준 배율은 {s_um:.3f} µm/px이고, 프레임 간 폭 차이는 1 px 이내다.")

    sl = _slide(prs, "캘리브레이션 점검", "가장자리 정의와 영상에 고정된 측면 휨")
    rows = [
        [
            f"어두운 경계 q = {DARK_Q}, 3 px 밖 제외 (채택)",
            f"{cal.width_px:.2f}",
            f"{s_um:.3f}",
            f"{w.std():.2f}",
            f"{len(frames)}장",
        ],
        [
            "수동 점",
            f"{cal_man.width_px:.2f}",
            f"{cal_man.s * 1e3:.3f}",
            f"{cal_man.width_frame_px.std():.2f}",
            f"{len(frames)}장",
        ],
    ] + [
        [lab, f"{wp:.2f}", f"{B.VANE_VISIBLE_MM / wp * 1e3:.3f}", f"{sd_:.2f}" if sd_ else "—", n]
        for lab, wp, sd_, n in OTHER_EDGES
    ]
    table(
        sl,
        0.4,
        1.45,
        [3.9, 1.05, 1.15, 1.2, 1.0],
        ["가장자리 정의", "폭 (px)", "µm/px", "프레임 간 (px)", "자료"],
        rows,
        size=12,
        row_h=0.4,
    )
    picture(sl, out / "vane_local_width.png", 8.95, 1.45, w=4.2)
    caption(sl, 8.95, 3.85, 4.2, "세로 위치별 폭 (평균 ± 표준편차)")
    text_box(
        sl,
        0.4,
        4.3,
        12.6,
        2.15,
        [
            f"같은 정의 안에서는 1 px 이내로 반복되지만, 정의에 따라 폭이 {min(widths):.1f}–"
            f"{max(widths):.1f} px로 달라짐",
            f"폭이 세로 위치에 따라 {lo:.1f}–{hi:.1f} px (±{bow_pct:.1f} %): 모든 정의, 모든 프레임, "
            "시험 촬영에서 같은 모양 → 영상에 고정 (광학 왜곡 또는 모따기 형상)",
            "그루브 행정은 9 DOF (저널 편심) 에 따라 달라져 검증 기준에서 제외",
            "남은 검증: 고정 치수 조합 (베인 폭 + 그루브 지름, 모따기 치우침 상쇄) 또는 격자 촬영",
        ],
        size=14,
    )
    summary(sl, "이후 슬라이드는 이 배율을 쓴다. 남은 불확실성은 가장자리 정의와 위치별 휨이다.")
    path = case / DECK
    R.record(
        out,
        "calibration",
        t0,
        {"rpm": 2700},
        frames=len(frames),
        scale_um=s_um,
        note=f"베인 폭 7.798 mm, 어두운 경계 q={DARK_Q} (3 px 밖 제외): {cal.width_px:.2f} ± "
        f"{w.std():.2f} px; 발표자료 {path.name}",
    )
    return path


# --- (2) repeatability ------------------------------------------------------------------------


def deck2(prs, case, rois, frames, cal, theta_deg, bushes, t0):
    out = R.new_dir(case, R.name("contour_repeat", len(frames), "manual"))
    plt = _plt()
    import matplotlib as mpl

    cmap = mpl.colormaps["viridis"]
    norm = mpl.colors.Normalize(0, 360)
    dev = {k: B.deviations(b) for k, b in bushes.items()}
    for key, b in bushes.items():
        fmean = B._smooth(*b.flat_mean, 4)
        amean = B._smooth(*b.arc_mean, 4)
        # aligned bush-local points drawn back in the image orientation (levelled, y up) at the
        # mean bush position, true scale
        tag = B.SIDES[key][0]
        frames_nto = [
            B._initial(cal.level(rois[f"{tag}_flat"][f]), cal.level(rois[f"{tag}_arc"][f]), 1)[2:]
            for f in frames
        ]
        n_, t_, o_ = (np.mean(a, 0) for a in zip(*frames_nto, strict=True))
        n_, t_ = n_ / np.hypot(*n_), t_ / np.hypot(*t_)

        def world(p, o_=o_, n_=n_, t_=t_):
            return o_ + np.outer(p[:, 0], n_) + np.outer(p[:, 1], t_)

        fig, ax = plt.subplots(figsize=(3.6, 5.6))
        rows = []
        for k, (pf, pa) in enumerate(zip(b.flat, b.arc, strict=True)):
            col = cmap(norm(theta_deg[k] % 360))
            wf = world(pf[np.argsort(pf[:, 1])])
            wa = world(pa[np.argsort(B._phi(pa, b.centre))])
            ax.plot(*wf.T, "-", lw=0.6, color=col)
            ax.plot(*wa.T, "-", lw=0.6, color=col)
            rows += [[k + 1, float(theta_deg[k] % 360), 0, *map(float, p)] for p in wf]
            rows += [[k + 1, float(theta_deg[k] % 360), 1, *map(float, p)] for p in wa]
        vv = np.linspace(*b.flat_mean[0][[0, -1]], 100)
        ax.plot(*world(np.c_[fmean(vv), vv]).T, "k-", lw=0.8)
        pp = np.linspace(*b.arc_mean[0][[0, -1]], 100)
        arc = b.centre + amean(pp)[:, None] * np.c_[np.cos(pp), np.sin(pp)]
        ax.plot(*world(arc).T, "k-", lw=0.8)
        ax.set_aspect("equal")
        ax.set_xlabel("x (mm, 영상 가로)")
        ax.set_ylabel("y (mm, 영상 세로)")
        sm = mpl.cm.ScalarMappable(norm=norm, cmap=cmap)
        fig.colorbar(sm, ax=ax, label="크랭크각 θ (°)", shrink=0.8)
        _save(fig, out / f"overlay_{key}.png")
        F._write_table(
            out / f"overlay_{key}",
            f"{key} manual contour points per frame after rigid alignment, drawn in the image "
            "orientation (levelled, y up) at the mean bush position (mm); face 0 = flat, 1 = arc",
            ["frame", "theta_deg", "face", "x_mm", "y_mm"],
            rows,
        )
    vf, gf = B.vane_floor(rois, frames, cal), B.groove_floor(rois, frames, cal)
    series = {
        "베인 토출 쪽 (고정)": vf["Vane_D"],
        "베인 흡입 쪽 (고정)": vf["Vane_S"],
        "그루브 원": gf,
        "흡입 부시 평면": dev["BS"]["stats"]["flat"],
        "흡입 부시 곡면": dev["BS"]["stats"]["arc"],
        "토출 부시 평면": dev["BD"]["stats"]["flat"],
        "토출 부시 곡면": dev["BD"]["stats"]["arc"],
    }
    style = ["--", "--", ":", "-", "-", "-", "-"]
    cols = ["#7f8c8d", "#2c3e50", "#8e44ad", COL["BS"], "#7fb3e0", COL["BD"], "#e6a29a"]
    fig, ax = plt.subplots(figsize=(7.0, 3.6))
    th = theta_deg % 360
    o = np.argsort(th)
    tab = []
    for (name, st), ls, c in zip(series.items(), style, cols, strict=True):
        m = st["area_mm2"] / st["length_mm"] * 1e3
        ax.plot(th[o], m[o], ls, marker="o", ms=2.5, lw=1.0, color=c, label=name)
        tab.append(m)
    ax.set_xlim(0, 360)
    ax.set_xlabel("크랭크각 θ (°)")
    ax.set_ylabel("면적 차이 / 길이 (µm)")
    ax.legend(loc="center left", bbox_to_anchor=(1.01, 0.5), frameon=False, fontsize=9)
    _save(fig, out / "area_vs_crank.png")
    F._write_table(
        out / "area_vs_crank",
        "Area between each frame's contour and the pooled mean, per unit length (um); vane and "
        "groove = marking floor",
        [
            "frame",
            "theta_deg",
            "vane_D",
            "vane_S",
            "groove",
            "BS_flat",
            "BS_arc",
            "BD_flat",
            "BD_arc",
        ],
        [[k + 1, float(th[k])] + [float(m[k]) for m in tab] for k in range(len(frames))],
    )
    sl = _slide(
        prs,
        "수동 윤곽의 한 사이클 반복성",
        "44 프레임을 강체 이동으로 겹침 (실제 배율, 영상 방향, C0.1 제외)",
    )
    picture(sl, out / "overlay_BD.png", 0.6, 1.4, h=4.75)
    caption(sl, 0.6, 6.15, 3.4, "토출 부시")
    picture(sl, out / "overlay_BS.png", 4.4, 1.4, h=4.75)
    caption(sl, 4.4, 6.15, 3.4, "흡입 부시")
    text_box(
        sl,
        8.4,
        1.5,
        4.6,
        3.0,
        [
            "프레임마다 회전 + 이동만으로 평균 형상에 맞춤 (CAD 없음)",
            "검은 선 = 평균 형상, 색 = 크랭크각",
        ],
        size=15,
    )
    summary(sl, "실제 배율에서는 44장의 부시 윤곽이 거의 한 선으로 겹친다 (차이 수십 µm).")
    sl = _slide(
        prs,
        "윤곽 변동의 정량 비교",
        "면적 차이 = 프레임 윤곽과 평균 형상 사이 면적 (|편차|를 윤곽 길이로 적분)",
    )
    picture(sl, out / "area_vs_crank.png", 0.3, 1.4, w=7.4)
    caption(sl, 0.3, 5.25, 7.4, "프레임별 면적 차이 / 윤곽 길이 (= 평균 편차)")
    names = list(series)
    rows = []
    for name in names:
        st = series[name]
        rows.append(
            [
                name,
                f"{np.median(st['rms_um']):.0f}",
                f"{np.median(st['area_mm2']):.3f}",
                f"{np.median(st['area_mm2'] / st['length_mm']) * 1e3:.0f}",
                f"{np.max(st['area_mm2'] / st['length_mm']) * 1e3:.0f}",
            ]
        )
    table(
        sl,
        7.9,
        1.45,
        [2.15, 0.75, 0.95, 0.75, 0.7],
        ["윤곽", "RMS", "면적", "평균", "최대"],
        rows,
        size=12,
        row_h=0.42,
    )
    text_box(
        sl,
        7.9,
        5.0,
        5.2,
        1.5,
        ["µm, 면적 mm² (중앙값); 베인·그루브 = 표시 산포 기준"],
        size=12,
        bullet=False,
    )
    bush_max = (
        max(
            np.median(dev[k]["stats"][f]["area_mm2"] / dev[k]["stats"][f]["length_mm"])
            for k in ("BS", "BD")
            for f in ("flat", "arc")
        )
        * 1e3
    )
    floor = [np.median(vf[v]["area_mm2"] / vf[v]["length_mm"]) * 1e3 for v in ("Vane_D", "Vane_S")]
    summary(
        sl,
        f"부시 윤곽 변동 (평균 {bush_max:.0f} µm 이하) 은 고정 베인의 표시 산포"
        f" ({min(floor):.0f}–{max(floor):.0f} µm) 와 같은 수준이다.",
    )
    path = case / DECK
    R.record(
        out,
        "contour_repeat",
        t0,
        {"rpm": 2700},
        frames=len(frames),
        scale_um=cal.s * 1e3,
        note=f"부시 평균 편차 ≤ {bush_max:.0f} um, 베인 기준 {min(floor):.0f}-{max(floor):.0f} um;"
        f" 발표자료 {path.name}",
    )
    return path, dev


# --- (3) bush shape ---------------------------------------------------------------------------


def deck3(prs, case, rois, frames, cal, bushes, t0):
    out = R.new_dir(case, R.name("bush_shape", len(frames), "manual"))
    plt = _plt()
    sn = {k: B.shape_numbers(b, rois, frames, cal) for k, b in bushes.items()}
    # flat: deviation from the best straight line, pooled aligned points, 0.5 mm bins
    fig, ax = plt.subplots(figsize=(6.4, 3.8))
    rows = []
    for key, b in bushes.items():
        p = np.vstack(b.flat)
        line = np.polyfit(p[:, 1], p[:, 0], 1)
        d = (p[:, 0] - np.polyval(line, p[:, 1])) * 1e3
        ax.plot(p[:, 1], d, ".", ms=2, alpha=0.25, color=COL[key])
        x, y = B._bin_mean(p[:, 1], d, np.arange(-7, 7.01, 0.5))
        ax.plot(
            x, y, "-o", ms=3, lw=2, color=COL[key], label=B.SIDES[key][2] + " (0.5 mm 구간 중앙값)"
        )
        rows += [[key, float(a), float(c)] for a, c in zip(x, y, strict=True)]
    vp = cal.level(cal.flank["Vane_D"])
    ln = np.polyfit(vp[:, 1], vp[:, 0], 1)
    dv = (vp[:, 0] - np.polyval(ln, vp[:, 1])) * 1e3
    yc = vp[:, 1] - np.median(vp[:, 1])
    x, y = B._bin_mean(yc, dv, np.arange(-7, 7.01, 0.5))
    ax.plot(x, -y, "--", lw=1.5, color="#7f8c8d", label="베인 토출 쪽 측면 (고정 직선 부품, 참고)")
    ax.set_xlabel("v (mm, 평면 방향, 0 = 곡면 중심 높이)")
    ax.set_ylabel("직선에서 부시 안쪽으로 (µm)")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=1, frameon=False, fontsize=9)
    _save(fig, out / "flat_profile.png")
    F._write_table(
        out / "flat_profile",
        "Bush flat: pooled deviation from the best line, 0.5 mm bin medians (um); "
        "positive = into the bush (ends) -> flat convex to the vane",
        ["bush", "v_mm", "dev_um"],
        rows,
    )
    # arc: residual from the best circle vs angle
    fig, ax = plt.subplots(figsize=(6.4, 3.6))
    rows = []
    for key, b in bushes.items():
        p = np.vstack(b.arc)
        phi = np.degrees(B._phi(p, b.centre))
        d = (np.hypot(*(p - b.centre).T) - b.radius) * 1e3
        ax.plot(phi, d, ".", ms=2, alpha=0.25, color=COL[key])
        x, y = B._bin_mean(phi, d, np.arange(-56, 56.1, 4))
        ax.plot(x, y, "-o", ms=3, lw=2, color=COL[key], label=B.SIDES[key][2])
        rows += [[key, float(a), float(c)] for a, c in zip(x, y, strict=True)]
    ax.axhline(0, color="k", lw=0.6)
    ax.set_xlabel("곡면 중심에서 본 각도 φ (°, + = 위)")
    ax.set_ylabel("맞춘 원에서 벗어난 양 (µm)")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.22), ncol=2, frameon=False)
    _save(fig, out / "arc_profile.png")
    F._write_table(
        out / "arc_profile",
        "Bush arc: pooled residual from the free circle fit, 4 deg bin medians (um)",
        ["bush", "phi_deg", "dev_um"],
        rows,
    )
    # per-frame sagitta in a common body window (moves with the bush?)
    w0, w1 = -3.0, 4.0
    sag = {}
    for key, b in bushes.items():
        v = []
        for p in b.flat:
            s = p[(p[:, 1] > w0) & (p[:, 1] < w1)]
            v.append(
                np.polyfit(s[:, 1], s[:, 0], 2)[0] * ((w1 - w0) / 2) ** 2 * 1e3
                if len(s) >= 6
                else np.nan
            )
        v = np.array(v)
        ok = ~np.isnan(v)
        sag[key] = (
            np.median(v[ok]),
            np.std(v[ok]),
            np.corrcoef(b.world_centre[ok, 1], v[ok])[0, 1],
            ok.sum(),
        )
    R_draw = B.DRAWING["arc_diameter"] / 2
    gs = B.groove_sides(rois, frames, cal)
    thick_draw = (R_draw - 0.1) - (B.CAD["flat_offset"] + 0.1)
    arc_rms = {}
    for key, b in bushes.items():
        p = np.vstack(b.arc)
        arc_rms[key] = float(np.std(np.hypot(*(p - b.centre).T) - b.radius) * 1e3)
    sl = _slide(
        prs, "부시 평면의 직진도", "모든 프레임 점을 부시 좌표에 모아 직선과 비교 (C0.1 제외)"
    )
    picture(sl, out / "flat_profile.png", 0.3, 1.4, w=6.9)
    caption(sl, 0.3, 6.05, 6.9, "부시 평면 점 − 최적 직선 (+ = 부시 안쪽)")
    lines = []
    for key in ("BS", "BD"):
        s = sn[key]
        lines.append(
            f"{B.SIDES[key][2]}: 전체 휨 (2차 맞춤 처짐) {s['sagitta_um']:.0f} µm, "
            f"직선 대비 RMS {s['flat_rms_um']:.0f} µm"
        )
        lines.append(
            f"- 부시 고정 구간 {w0:+.0f} ~ {w1:+.0f} mm: 프레임별 처짐 {sag[key][0]:.0f} ± "
            f"{sag[key][1]:.0f} µm, 부시 위치와 상관계수 {sag[key][2]:+.2f}"
        )
    lines += [
        "양쪽 모두 가운데가 베인 쪽으로 볼록, 끝 1.5 mm에서 부시 안쪽으로 50–100 µm 휨",
        "부시를 따라 움직이고 위치와 상관이 없음 → 영상 고정 왜곡이 아니라 보이는 경계 형상",
        f"보이는 평면 점 범위: 흡입 {sn['BS']['flat_span']:.2f}, 토출 {sn['BD']['flat_span']:.2f} mm"
        f" (도면 {B.DRAWING['flat_len']:.3f} mm)",
    ]
    text_box(sl, 7.4, 1.45, 5.7, 4.9, lines, size=14)
    summary(sl, "두 부시 평면 모두 직선이 아니라 베인 쪽으로 약 0.1 mm 볼록하게 보인다.")
    sl = _slide(
        prs, "부시 곡면 반지름과 치수", "자유 원 맞춤 (반지름도 미지수), 보이는 경계 기준"
    )
    picture(sl, out / "arc_profile.png", 0.3, 1.4, w=5.6)
    caption(sl, 0.3, 4.65, 5.6, "곡면 점 − 맞춘 원")
    rows = [
        [
            "곡면 반지름 (보이는 경계)",
            f"{sn['BS']['R']:.3f}",
            f"{sn['BD']['R']:.3f}",
            f"{R_draw - B.CHAMFER_MM:.3f}",
        ],
        [
            "곡면 반지름 + 0.1 (실제 윤곽)",
            f"{sn['BS']['R'] + 0.1:.3f}",
            f"{sn['BD']['R'] + 0.1:.3f}",
            f"{R_draw:.3f} (지름 {B.DRAWING['arc_diameter']:.3f})",
        ],
        [
            "맞춘 원에서 벗어난 양 RMS (µm)",
            f"{arc_rms['BS']:.0f}",
            f"{arc_rms['BD']:.0f}",
            "점 산포 약 20",
        ],
        [
            "곡면 중심 − 평면 거리",
            f"{sn['BS']['d_flat']:.3f}",
            f"{sn['BD']['d_flat']:.3f}",
            f"{B.CAD['flat_offset'] + 0.1:.3f} (평면 3.992 + C0.1)",
        ],
        [
            "두께 (평면 → 곡면 꼭짓점)",
            f"{sn['BS']['thickness']:.3f}",
            f"{sn['BD']['thickness']:.3f}",
            f"{thick_draw:.3f} (도면, C0.1)",
        ],
        [
            "그루브 반지름, 보이는 경계 (그 쪽 원호)",
            f"{gs['side']['BS']['R']:.3f}",
            f"{gs['side']['BD']['R']:.3f}",
            f"{GROOVE_R + 0.1:.3f} ({GROOVE_R:.3f} + C0.1)",
        ],
        [
            "그루브 반지름 − 0.1 (실제 윤곽)",
            f"{gs['side']['BS']['R'] - 0.1:.3f}",
            f"{gs['side']['BD']['R'] - 0.1:.3f}",
            f"{GROOVE_R:.3f}",
        ],
        [
            "반지름 차, 그루브 − 부시 (실제 윤곽)",
            f"{gs['side']['BS']['R'] - sn['BS']['R'] - 0.2:.3f}",
            f"{gs['side']['BD']['R'] - sn['BD']['R'] - 0.2:.3f}",
            f"{GROOVE_R - R_draw:.3f}",
        ],
    ]
    table(
        sl,
        6.1,
        1.45,
        [2.95, 1.1, 1.1, 1.85],
        ["mm", "흡입", "토출", "도면 / C0.1"],
        rows,
        size=11,
        row_h=0.38,
    )
    text_box(
        sl,
        0.3,
        5.0,
        12.8,
        1.55,
        [
            f"부시 곡면: 보이는 지름 흡입 {2 * sn['BS']['R']:.3f}, 토출 {2 * sn['BD']['R']:.3f} mm "
            f"(도면 15.944 − 2 × C0.1 = {2 * (R_draw - 0.1):.3f}) → 곡면 쪽 띠 "
            f"{R_draw - sn['BS']['R']:.3f} / {R_draw - sn['BD']['R']:.3f} mm; 평면 쪽 띠 "
            f"{sn['BS']['d_flat'] - B.CAD['flat_offset']:.3f} / "
            f"{sn['BD']['d_flat'] - B.CAD['flat_offset']:.3f} mm (평면 위치 3.992 가정)",
            "그루브는 구멍이라 모따기가 보이는 경계를 바깥으로 밀어냄 → 보이는 반지름 = R + 0.1 "
            f"(R − 0.1 = {GROOVE_R - 0.1:.3f}이 아님). 흡입 쪽 원호 {round(gs['side']['BS']['R'] - GROOVE_R - 0.1, 3) + 0.0:+.3f}, "
            f"토출 쪽 {round(gs['side']['BD']['R'] - GROOVE_R - 0.1, 3) + 0.0:+.3f} mm",
            f"두 원호 중심이 좌우로 {gs['side']['BS']['centre'][0] - gs['side']['BD']['centre'][0]:.3f} mm "
            f"떨어짐 → 한 원으로 맞추면 {gs['R_frame_median']:.3f} mm (그루브가 좌우로 약간 넓게 보임)",
        ],
        size=12,
    )
    summary(
        sl,
        "그루브는 R + C0.1에 가깝지만, 부시 곡면이 작게 보여 실제 반지름 차가 도면보다 크다.",
    )
    path = case / DECK
    R.record(
        out,
        "bush_shape",
        t0,
        {"rpm": 2700},
        frames=len(frames),
        scale_um=cal.s * 1e3,
        note=f"보이는 곡면 R 흡입 {sn['BS']['R']:.3f} / 토출 {sn['BD']['R']:.3f} mm; 평면 휨 "
        f"{sn['BS']['sagitta_um']:.0f} / {sn['BD']['sagitta_um']:.0f} um; 발표자료 {path.name}",
    )
    return path, sn


# --- (4) clearances from the contours ---------------------------------------------------------


def deck4(prs, case, rois, frames, cal, theta_deg, bushes, t0):
    out = R.new_dir(case, R.name("contour_gap", len(frames), "manual", "offset0.1"))
    plt = _plt()
    import matplotlib as mpl

    cg = B.contour_gaps(rois, frames, cal)
    gs = B.groove_sides(rois, frames, cal)
    Rb = {k: b.radius + 0.1 for k, b in bushes.items()}
    cmap = mpl.colormaps["viridis"]
    norm = mpl.colors.Normalize(0, 360)
    for key, rows in cg["profiles"].items():
        fig, ax = plt.subplots(figsize=(4.6, 3.0))
        tab = []
        for k, r in enumerate(rows):
            ok = r["ok"]
            o = np.argsort(r["s"][ok])
            ax.plot(r["s"][ok][o], r["h"][ok][o], "-", lw=0.6, color=cmap(norm(theta_deg[k] % 360)))
            tab += [
                [k + 1, float(theta_deg[k] % 360), float(a), float(c), float(d)]
                for a, c, d in zip(r["s"][ok], r["h"][ok], r["band"][ok], strict=True)
            ]
        ax.axhline(0, color="k", lw=0.7)
        ax.set_title(GAP_KO[key] + " 간극 분포", fontsize=11)
        ax.set_xlabel("그루브 중심에서 본 각도 (°)" if "curved" in key else "y (mm)")
        ax.set_ylabel("$h$ (µm)")
        fig.colorbar(mpl.cm.ScalarMappable(norm=norm, cmap=cmap), ax=ax, label=r"$\theta$ (°)")
        _save(fig, out / f"profile_{key}.png")
        F._write_table(
            out / f"profile_{key}",
            f"{key}: clearance profile from the manual contours moved 0.1 mm along their "
            "normals (um); band = visible dark band (no offset)",
            ["frame", "theta_deg", "position", "h_um", "band_um"],
            tab,
        )
    fig, ax = plt.subplots(figsize=(7.0, 3.5))
    th = theta_deg % 360
    o = np.argsort(th)
    cols = {
        "in_curved": COL["BS"],
        "in_flat": "#7fb3e0",
        "out_curved": COL["BD"],
        "out_flat": "#e6a29a",
    }
    for key, s in cg["summary"].items():
        ax.plot(th[o], s["h_min"][o], "-o", ms=2.5, lw=1, color=cols[key], label=GAP_KO[key])
    ax.axhline(0, color="k", lw=0.7)
    ax.set_xlim(0, 360)
    ax.set_xlabel("크랭크각 θ (°)")
    ax.set_ylabel(r"$h_\mathrm{min}$ (µm)")
    ax.legend(loc="center left", bbox_to_anchor=(1.01, 0.5), frameon=False)
    _save(fig, out / "h_min_vs_crank.png")
    F._write_table(
        out / "h_min_vs_crank",
        "Minimum clearance per frame straight from the C0.1-offset manual contours (um)",
        ["frame", "theta_deg"] + [f"{k}_um" for k in cg["summary"]],
        [
            [k + 1, float(th[k])] + [float(s["h_min"][k]) for s in cg["summary"].values()]
            for k in range(len(frames))
        ],
    )
    sl = _slide(
        prs,
        "윤곽에서 직접 잰 간극",
        "파란 윤곽을 각자의 법선 방향으로 0.1 mm 바깥으로 옮긴 뒤 거리 측정 (CAD, 9 DOF 없음)",
    )
    for i, key in enumerate(("in_curved", "out_curved", "in_flat", "out_flat")):
        x, y = 0.3 + (i % 2) * 4.15, 1.4 + (i // 2) * 2.62
        picture(sl, out / f"profile_{key}.png", x, y, w=3.95)
    text_box(
        sl,
        8.7,
        1.5,
        4.4,
        4.8,
        [
            "곡면: 부시 곡면 점 → 부시 바깥 0.1 mm, 그루브 점 → 그루브 구멍 쪽 0.1 mm",
            "평면: 부시 평면 점 → 베인 쪽 0.1 mm, 베인 측면 (44장 모은 2차 곡선) → 부시 쪽 0.1 mm",
            "간극 {v:h} = 옮긴 부시 점에서 옮긴 상대 윤곽 (점을 이은 꺾은선) 까지 거리",
            "법선은 이웃 점으로 구함, 상대 윤곽 범위 밖의 점은 제외",
            "색 = 크랭크각, 프레임마다 한 선",
        ],
        size=14,
    )
    summary(sl, "C0.1만 더하면 곡면 간극은 0 근처, 평면 간극은 수십 µm 양수가 된다.")
    sl = _slide(prs, "윤곽 기반 간극과 9 DOF 기반 간극", "프레임별 최소 간극 {v:h}{r:min}")
    picture(sl, out / "h_min_vs_crank.png", 0.3, 1.4, w=7.4)
    caption(sl, 0.3, 5.2, 7.4, "윤곽 직접 측정 최소 간극 (프레임별 최솟값, 표시 산포 포함)")
    rows = []
    for key, s in cg["summary"].items():
        rows.append(
            [
                GAP_KO[key],
                f"{np.nanmedian(s['band_min']):.0f}",
                f"{np.nanmedian(s['h_min']):.0f}",
                f"{np.nanmin(s['h_min']):.0f} ~ {np.nanmax(s['h_min']):.0f}",
                f"{MANUAL_CAD_UM[key]:.0f}",
            ]
        )
    table(
        sl,
        7.9,
        1.45,
        [1.35, 0.95, 0.95, 1.2, 0.95],
        ["µm", "어두운 띠", "윤곽 {v:h}{r:min}", "범위", "9 DOF"],
        rows,
        size=12,
        row_h=0.45,
    )
    text_box(
        sl,
        7.9,
        3.95,
        5.3,
        2.5,
        [
            "어두운 띠 = 옮기기 전 두 파란 윤곽 사이 최소 거리",
            "윤곽 {v:h}{r:min} = 띠 − 모따기 0.2 mm (양쪽 0.1) 에 해당",
            "9 DOF = 기존 방식 (CAD 윤곽 C0.1을 점에 맞춘 뒤 간극, 중앙값)",
            f"실제 윤곽 반지름 차 (그루브 원호 − 부시): 흡입 "
            f"{gs['side']['BS']['R'] - Rb['BS'] - 0.1:.3f}, 토출 "
            f"{gs['side']['BD']['R'] - Rb['BD'] - 0.1:.3f} mm (도면 {GROOVE_R - 7.972:.3f}) → 슬라이드 6",
            "곡면 간극 차이는 CAD 반지름이 실제와 달라서 생김 → 슬라이드 6",
            "최솟값은 점 산포 (약 20 µm) 만큼 작게 치우침",
        ],
        size=12,
        bullet=False,
    )
    summary(
        sl, "음수였던 곡면 간극은 대부분 CAD 형상 가정 때문이고, 윤곽 기준으로는 0 ± 수십 µm다."
    )
    path = case / DECK
    med = {k: float(np.nanmedian(s["h_min"])) for k, s in cg["summary"].items()}
    R.record(
        out,
        "contour_gap",
        t0,
        {"rpm": 2700},
        frames=len(frames),
        inset="C0.1 (윤곽 법선)",
        scale_um=cal.s * 1e3,
        gaps=med,
        note=f"CAD·9 DOF 없이 윤곽 직접; 발표자료 {path.name}",
    )
    return path, cg


def main(argv: list[str]) -> int:
    case = (
        Path(argv[0]).resolve()
        if argv
        else ROOT / "field_kit" / "results" / "Pressure condition 2" / "2700 RPM"
    )
    t0 = time.time()
    bmp, rois, frames = B.load(case)
    cal_man = B.calibrate(rois, frames)
    cal, local, kept = calibrate_dark(bmp, rois, frames)
    # scale and tilt from the dark edges; the vane flank itself stays the manual (blue) contour
    cal = dataclasses.replace(cal, a=cal_man.a, flank=cal_man.flank)
    fit = M.fit(rois, 2700, dict(M.DEFAULT_INSET_MM))
    theta_deg = np.degrees(fit.theta)
    bushes = {k: B.bush_shape(rois, frames, cal, k) for k in ("BS", "BD")}
    prs = _deck()
    deck1(prs, case, rois, frames, cal, cal_man, local, kept, t0)
    deck2(prs, case, rois, frames, cal, theta_deg, bushes, time.time())
    deck3(prs, case, rois, frames, cal, bushes, time.time())
    deck4(prs, case, rois, frames, cal, theta_deg, bushes, time.time())
    print(f"wrote {_save_deck(prs, case / DECK)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
