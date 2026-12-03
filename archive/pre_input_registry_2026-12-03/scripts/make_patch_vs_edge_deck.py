"""Two slides: why the patch tracker is not used on the rig footage -- patch vs edges, against the
manual contours, 44 frames of the 2700 rpm product-pressure record.

    python scripts/make_patch_vs_edge_deck.py ["field_kit/results/Pressure condition 2/2700 RPM"]

Inputs (same 44 images): manual_44f_C0.1 (manual contours + CAD fit, the reference),
measure_44f_edges_C0.1 (tracker "edges") and measure_44f_patch (tracker "patch", camera motion
removed through the tracked vane, frame 0 at the model state). Per 9 DOF and per film: the
manual's own spread, and for each tracker the mean offset, the RMS about it and the correlation.
Writes the work folder patch_vs_edge_44f_C0.1 (figures + .dat, runs.txt) and the deck in the case
folder.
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

from bench import field as F  # noqa: E402
from bench import runs as R  # noqa: E402

DECK = "제품압력_2700rpm_추적방식_patch_vs_edges.pptx"
SRC = {"manual": "manual_44f_C0.1", "edges": "measure_44f_edges_C0.1", "patch": "old/measure_44f_patch"}
DOF = [
    ("e_cx_um", "롤러 편심 x", "µm", 1.0),
    ("e_cy_um", "롤러 편심 y", "µm", 1.0),
    ("dphi_r_urad", "롤러 회전 편차", "mrad", 1e-3),
    ("x_s_um", "흡입 부시 x", "µm", 1.0),
    ("phi_s_urad", "흡입 부시 각", "mrad", 1e-3),
    ("x_d_um", "토출 부시 x", "µm", 1.0),
    ("phi_d_urad", "토출 부시 각", "mrad", 1e-3),
]
FILMS = [("in_curved", "흡입 곡면"), ("in_flat", "흡입 평면"), ("out_curved", "토출 곡면"),
         ("out_flat", "토출 평면")]
COL = {"manual": "#2c3e50", "edges": "#1f6fb4", "patch": "#c0392b"}
LAB = {"manual": "수동 윤곽", "edges": "edges", "patch": "patch"}


def _rd(p):
    return np.genfromtxt(p, delimiter=",", names=True, encoding="utf-8-sig")


def main(argv: list[str]) -> int:
    case = (
        Path(argv[0]).resolve()
        if argv
        else ROOT / "field_kit" / "results" / "Pressure condition 2" / "2700 RPM"
    )
    t0 = time.time()
    dof = {k: _rd(case / v / "dof_9.csv") for k, v in SRC.items()}
    gap = {k: _rd(case / v / "clearance_4.csv") for k, v in SRC.items()}
    summ = (case / SRC["patch"] / "summary.txt").read_text(encoding="utf-8")
    kept = [ln for ln in summ.splitlines() if ln.startswith("patches kept")][0].split(None, 2)[2]
    step = [ln for ln in summ.splitlines() if ln.startswith("crank step")][0].split()[2]

    def g(k, film):
        return gap[k][[n for n in gap[k].dtype.names if n.startswith(film)][0]]

    out = R.new_dir(case, R.name("patch_vs_edge", len(dof["manual"]), "C0.1"))
    plt = _plt()
    fr = np.arange(1, len(dof["manual"]) + 1)

    # roller rotation deviation per frame
    fig, ax = plt.subplots(figsize=(6.2, 3.4))
    for k in SRC:
        ax.plot(fr, dof[k]["dphi_r_urad"] * 1e-3, "o-", ms=2.5, lw=1.0, color=COL[k], label=LAB[k])
    ax.set_xlabel("프레임 번호")
    ax.set_ylabel("롤러 회전 편차 (mrad)")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.22), ncol=3, frameon=False)
    _save(fig, out / "roller_rotation.png")
    F._write_table(
        out / "roller_rotation",
        "Roller rotation deviation per frame (mrad): manual contours, tracker edges, tracker patch",
        ["frame", "manual_mrad", "edges_mrad", "patch_mrad"],
        np.c_[fr, *(dof[k]["dphi_r_urad"] * 1e-3 for k in SRC)].tolist(),
    )
    # suction curved film per frame
    fig, ax = plt.subplots(figsize=(6.2, 3.4))
    for k in SRC:
        ax.plot(fr, g(k, "in_curved"), "o-", ms=2.5, lw=1.0, color=COL[k], label=LAB[k])
    ax.axhline(0, color="k", lw=0.6)
    ax.set_xlabel("프레임 번호")
    ax.set_ylabel("흡입 곡면 최소 간극 (µm)")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.22), ncol=3, frameon=False)
    _save(fig, out / "in_curved_gap.png")
    F._write_table(
        out / "in_curved_gap",
        "Suction curved film minimum clearance per frame (um): manual, edges, patch",
        ["frame", "manual_um", "edges_um", "patch_um"],
        np.c_[fr, *(g(k, "in_curved") for k in SRC)].tolist(),
    )

    def stats(a, m):
        d = a - m
        return float(d.mean()), float(d.std()), float(np.corrcoef(a, m)[0, 1])

    rows_tab, rows_dat = [], []
    for col, lab, unit, f in DOF:
        m = dof["manual"][col] * f
        se, sp = stats(dof["edges"][col] * f, m), stats(dof["patch"][col] * f, m)
        rows_tab.append([f"{lab} ({unit})", f"{m.std():.1f}" if unit == "µm" else f"{m.std():.2f}",
                         f"{se[1]:.1f}" if unit == "µm" else f"{se[1]:.2f}",
                         f"{sp[1]:.0f}" if unit == "µm" else f"{sp[1]:.1f}"])
        rows_dat.append([col, float(m.std()), *se, *sp])
    for film, lab in FILMS:
        m = g("manual", film)
        se, sp = stats(g("edges", film), m), stats(g("patch", film), m)
        rows_tab.append([f"{lab} 간극 (µm)", f"{m.std():.1f}", f"{se[1]:.1f}", f"{sp[1]:.0f}"])
        rows_dat.append([film, float(m.std()), *se, *sp])
    th = {k: dof[k]["theta_deg"] for k in SRC}
    dth = {k: (th[k] - th["manual"] + 180) % 360 - 180 for k in ("edges", "patch")}
    F._write_table(
        out / "errors",
        "Against the manual contours, 44 frames: quantity, manual SD, then for edges and patch the "
        "mean offset, RMS about it and correlation (um, or urad for angles)",
        ["quantity", "manual_sd", "edges_offset", "edges_rms", "edges_corr", "patch_offset",
         "patch_rms", "patch_corr"],
        [[i, *r[1:]] for i, r in enumerate(rows_dat)],
    )

    prs = _deck()
    sl = _slide(
        prs,
        "patch 추적과 edges 추적의 오차",
        "같은 44장, 수동 윤곽 결과 기준 (평균 차이를 뺀 RMS)",
    )
    table(sl, 0.4, 1.45, [2.9, 1.25, 1.1, 1.1], ["항목", "수동 변동", "edges", "patch"], rows_tab,
          size=11, row_h=0.36)
    picture(sl, out / "roller_rotation.png", 7.2, 1.45, w=5.9)
    caption(sl, 7.2, 4.85, 5.9, "롤러 회전 편차: patch만 수십 mrad 흘러감")
    text_box(
        sl,
        7.2,
        5.25,
        5.9,
        1.2,
        [
            f"크랭크각 차이 RMS: edges {dth['edges'].std():.1f}°, patch {dth['patch'].std():.1f}°",
            "수동 변동 = 수동 윤곽 결과의 표준편차 (표시 산포 포함)",
        ],
        size=12,
        bullet=False,
    )
    summary(sl, "patch는 롤러 오차가 실제 변동의 10배 이상, 흡입 부시도 수 배라 쓸 수 없다 (토출 부시 각만 비슷).")

    sl = _slide(prs, "patch 방식을 쓰지 않는 이유", "현재 촬영 조건 (2000 fps, 2700 rpm) 에서의 한계")
    picture(sl, out / "in_curved_gap.png", 0.4, 1.45, w=6.4)
    caption(sl, 0.4, 4.95, 6.4, "흡입 곡면 최소 간극, 프레임별")
    text_box(
        sl,
        7.1,
        1.5,
        6.0,
        4.9,
        [
            f"롤러가 프레임마다 {float(step):.1f}° 회전 → 4° 넘으면 기준 조각을 새로 잡으므로 매 프레임"
            " 기준이 바뀌어 오차가 누적",
            f"부품당 남은 조각 (6개 중): {kept.replace('roller', '롤러').replace('suction bush', '흡입 부시').replace('discharge bush', '토출 부시').replace('(mean)', '(평균)')}"
            " → 금속 면 반사광과 약한 무늬",
            "카메라 흔들림은 고정 베인의 조각 추적으로 이미 제거 (모든 부품을 베인 좌표로 변환)",
            "첫 프레임 위치는 모델 상태로 둠 → 간극 절대 수준도 모델에 묶임",
            "patch를 쓰려면: 프레임당 회전 2° 이하 (약 8000 fps), 확산 조명, 표면 마커",
        ],
        size=14,
    )
    summary(sl, "현재 영상에서는 edges (경계) 방식을 유지하고, 형상은 실측 형상으로 바꾼다.")
    path = _save_deck(prs, case / DECK)
    R.record(
        out,
        "patch_vs_edge",
        t0,
        {"rpm": 2700},
        frames=len(fr),
        note=f"patch 대 edges, 수동 윤곽 기준; patch 사용 불가 판단; 발표자료 {path.name}",
    )
    print(f"wrote {path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
