"""One slide: every frame's bush edges laid on the mean bush shape, as the manual-contour slide
"수동 윤곽의 한 사이클 반복성" of the 2700 rpm deck, for a record without manual contours.

    python scripts/make_bush_repeat_slide.py <bmp case folder> <result case folder>
        [settings.json] [run cache .pkl]

The kit's edges run (scripts/negative_gap_gif.edge_run: crank mode nominal, measured shapes
field_kit/shapes/r22_image_mean.json) places the mean shape on every frame (rotation +
translation). Along that placed outline the image edge is then found point by point
(bench/pipeline/edges.boundary: steepest dark -> bright step along the normal, +-8 px), i.e.
the frame's own contour with the rigid motion removed. Its offset from the mean shape along the
normal is the deviation (+ = into the bush: the bush looks smaller). Figures (one plot per file,
PNG + Tecplot .dat): the frames' edge points drawn in the image orientation at the mean bush
position, true scale, coloured by crank angle, with the mean shape in black; the mean |deviation|
per face against crank angle. Slide on the lab template; logged in runs.txt.
"""

from __future__ import annotations

import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / "scripts"), str(ROOT / "src")]

from make_blue_contour_decks import _deck, _plt, _save, _save_deck, _slide  # noqa: E402
from make_visualisation_deck import caption, picture, summary, table, text_box  # noqa: E402
from negative_gap_gif import edge_run  # noqa: E402

from bench import field as F  # noqa: E402
from bench import runs as R  # noqa: E402
from bench.pipeline import edges as E  # noqa: E402
from bench.truth import Pose  # noqa: E402

KEYS = {"BD": ("토출", "#c0392b"), "BS": ("흡입", "#1f6fb4")}
FACES = {"flat": "평면", "arc": "곡면"}
DOF = {"BS": (3, 4, 5), "BD": (6, 7, 8)}
MANUAL_2700_UM = 21  # 2700 rpm manual contours: bush mean deviation <= 21 um (runs.txt)


def main(argv: list[str]) -> int:
    bmp, res = Path(argv[0]), Path(argv[1])
    sp = Path(argv[2]) if len(argv) > 2 else ROOT / "field_kit" / "settings.json"
    cache = Path(argv[3]) if len(argv) > 3 else None
    t0 = time.time()
    s, files, images, er, sh, inset = edge_run(bmp, sp, cache)
    rpm = F.rpm_of(bmp)
    n = len(files)
    th = np.degrees(er.theta) % 360
    bodies = E.Bodies(inset, shapes=sh)
    lev = E.level(images, er.tilts)
    pose = {b: [Pose(d[i[2]], d[i[0]], d[i[1]]) for d in er.dof] for b, i in DOF.items()}
    # outline points of the mean shape (visible boundary = true contour moved by the inset)
    face = {}
    for b in KEYS:
        p, nr = bodies.bush[b]
        true = p - inset[E.BUSH_KEY[b]] * nr
        face[b] = np.abs(np.hypot(*true.T) - sh.bush[b]["R"]) < 0.01  # True: arc
    dev = {b: np.full((n, len(bodies.bush[b][0])), np.nan) for b in KEYS}
    for k in range(n):
        e = E.EdgeImage(lev[k], er.cams[k])
        for b in KEYS:
            pts, nr = bodies.bush_world(b, pose[b][k])
            dev[b][k] = E.boundary(e, pts, nr)  # mm along the inward normal
    out = R.new_dir(res, R.name("bush_repeat", n, "edges", R.inset_tag(inset)))
    plt = _plt()
    import matplotlib as mpl

    cmap, norm = mpl.colormaps["viridis"], mpl.colors.Normalize(0, 360)
    for b in KEYS:
        p, nr = bodies.bush[b]
        ang = np.unwrap([q.angle for q in pose[b]])
        pm = Pose(float(ang.mean()), *np.mean([[q.tx, q.ty] for q in pose[b]], axis=0))
        fig, ax = plt.subplots(figsize=(3.6, 5.6))
        rows = []
        for k in range(n):
            q = pm.to_world(p + dev[b][k][:, None] * nr)  # NaN where no edge: line breaks
            ax.plot(*q.T, "-", lw=0.35, alpha=0.6, color=cmap(norm(th[k])))
            ok = np.isfinite(dev[b][k])
            rows += [
                [k + 1, float(th[k]), int(face[b][i]), *map(float, q[i])]
                for i in np.flatnonzero(ok)
            ]
        m = pm.to_world(np.vstack([p, p[:1]]))
        ax.plot(*m.T, "k-", lw=0.8)
        ax.set_aspect("equal")
        ax.set_xlabel("x (mm, 영상 가로)")
        ax.set_ylabel("y (mm, 영상 세로)")
        fig.colorbar(
            mpl.cm.ScalarMappable(norm=norm, cmap=cmap), ax=ax, label="크랭크각 θ (°)", shrink=0.8
        )
        _save(fig, out / f"overlay_{b}.png")
        F._write_table(
            out / f"overlay_{b}",
            f"{b} image edge points per frame on the placed mean shape, drawn in the image "
            "orientation (levelled, y up) at the mean bush pose (mm); face 0 = flat, 1 = arc",
            ["frame", "theta_deg", "face", "x_mm", "y_mm"],
            rows,
        )
    # mean |deviation| per frame and face
    stat = {}
    for b in KEYS:
        for f, sel in (("flat", ~face[b]), ("arc", face[b])):
            d = dev[b][:, sel] * 1e3
            stat[b, f] = {
                "abs": np.nanmean(np.abs(d), 1),
                "mean": np.nanmean(d, 1),
                "found": np.mean(np.isfinite(d), 1),
            }
    fig, ax = plt.subplots(figsize=(7.0, 3.6))
    styles = {("BD", "flat"): "o", ("BD", "arc"): "^", ("BS", "flat"): "o", ("BS", "arc"): "^"}
    shade = {
        ("BD", "flat"): "#c0392b",
        ("BD", "arc"): "#e6a29a",
        ("BS", "flat"): "#1f6fb4",
        ("BS", "arc"): "#7fb3e0",
    }
    for key, st in stat.items():
        ax.plot(
            th,
            st["abs"],
            styles[key],
            ms=2.2,
            color=shade[key],
            label=f"{KEYS[key[0]][0]} 부시 {FACES[key[1]]}",
        )
    ax.set_xlim(0, 360)
    ax.set_xticks(range(0, 361, 60))
    ax.set_xlabel("크랭크각 θ (°)")
    ax.set_ylabel("평균 |편차| (µm)")
    ax.legend(loc="center left", bbox_to_anchor=(1.01, 0.5), frameon=False, fontsize=9)
    _save(fig, out / "deviation_vs_crank.png")
    F._write_table(
        out / "deviation_vs_crank",
        "Per frame: mean |deviation| and mean signed deviation (+ into the bush) of the image "
        "edge from the placed mean shape (um), and the fraction of outline points with an edge",
        ["frame", "theta_deg"]
        + [f"{b}_{f}_{c}" for (b, f) in stat for c in ("abs_um", "mean_um", "found")],
        [
            [k + 1, float(th[k])]
            + [float(st[c][k]) for st in stat.values() for c in ("abs", "mean", "found")]
            for k in range(n)
        ],
    )

    rows = []
    for (b, f), st in stat.items():
        rows.append(
            [
                f"{KEYS[b][0]} 부시 {FACES[f]}",
                f"{np.nanmedian(st['abs']):.0f}",
                f"{np.nanpercentile(st['abs'], 95):.0f}",
                f"{np.nanmedian(st['mean']):+.0f}",
                f"{np.nanmedian(st['found']) * 100:.0f}",
            ]
        )
    worst = max(np.nanmedian(st["abs"]) for st in stat.values())
    # crank-angle bins of the largest face deviation
    bins = np.arange(0, 361, 60)
    by_bin = {
        key: [np.nanmedian(st["abs"][(th >= lo) & (th < lo + 60)]) for lo in bins[:-1]]
        for key, st in stat.items()
    }

    prs = _deck()
    sl = _slide(
        prs,
        f"{rpm} rpm 부시 윤곽의 한 사이클 반복성",
        f"{n} 프레임 자동 경계를 평균 형상에 겹침 (실제 배율, 영상 방향, C0.1 제외)",
    )
    picture(sl, out / "overlay_BD.png", 0.3, 1.4, h=4.75)
    caption(sl, 0.3, 6.15, 3.06, "토출 부시")
    picture(sl, out / "overlay_BS.png", 3.75, 1.4, h=4.75)
    caption(sl, 3.75, 6.15, 3.06, "흡입 부시")
    picture(sl, out / "deviation_vs_crank.png", 7.3, 1.4, w=5.8)
    caption(sl, 7.3, 4.35, 5.8, "프레임별 평균 |편차| (평균 형상 법선 방향)")
    table(
        sl,
        7.3,
        4.75,
        [1.75, 0.95, 0.95, 1.05, 1.1],
        ["윤곽", "|편차|", "95 %", "치우침", "검출 %"],
        rows,
        size=11,
        row_h=0.3,
    )
    text_box(
        sl,
        7.3,
        6.25,
        5.8,
        0.35,
        ["µm, 중앙값; 치우침 + = 부시 안쪽 (작게 보임); 검출 = 경계를 찾은 윤곽 점 비율"],
        size=10,
        bullet=False,
    )
    med = {key: float(np.nanmedian(st["abs"])) for key, st in stat.items()}
    top = max(med, key=med.get)
    rest = [v for key, v in med.items() if key != top]
    summary(
        sl,
        f"{KEYS[top[0]][0]} 부시 {FACES[top[1]]}만 편차가 크고 (중앙값 {med[top]:.0f} µm), "
        f"나머지는 {min(rest):.0f}–{max(rest):.0f} µm로 2700 rpm 수동 윤곽 "
        f"(≤ {MANUAL_2700_UM} µm) 수준이다.",
    )
    deck = _save_deck(prs, res / f"{rpm}rpm_부시윤곽_반복성.pptx")
    R.record(
        out,
        "bush_repeat",
        t0,
        {"rpm": rpm},
        s,
        frames=n,
        scale_um=er.cam.scale_mm * 1e3,
        note=f"자동 경계 vs 평균 형상: |편차| 중앙값 ≤ {worst:.0f} um; 발표자료 {deck.name}",
    )
    for r in rows:
        print(r)
    print({f"{k[0]}_{k[1]}": [round(v) for v in vals] for k, vals in by_bin.items()})
    print(f"wrote {out} and {deck}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
