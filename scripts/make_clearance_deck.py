# ruff: noqa: E501  (slide text strings)
"""Results deck for the R22 rig cases on the converged film grid (lab template).

Reads ``results/clearance_study/data/summary_cases.csv`` (from analyse_clearance_study.py), the
grid study in ``results/clearance_study/grid_convergence/``, the 81 / 121 archive for comparison,
the figures in ``results/clearance_study/figures/`` and, if present, the periodicity checks in
``results/clearance_study/periodicity/``. Draws the two grid figures (PNG + .dat), writes the deck
spec ``docs/ppts/R22_clearance_study_spec.json`` and builds ``docs/ppts/R22_clearance_study.pptx``
with the afml-lab-ppt builder on ``docs/templates/Lab_Presentation_format_New_20240509.pptx``.

Run: ``python scripts/make_clearance_deck.py [--builder <afml-lab-ppt scripts dir>]
[--pandoc <folder with pandoc.exe>]``.
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from mochi.common import preflight  # noqa: E402
from mochi.film9.io import point_zone, write_dat  # noqa: E402

FIG = ROOT / "results" / "clearance_study" / "figures"
DATA = ROOT / "results" / "clearance_study" / "data"
PERIOD = ROOT / "results" / "clearance_study" / "periodicity"
DECKS = ROOT / "docs" / "ppts"
GRID = ROOT / "results" / "clearance_study" / "grid_convergence" / "pc2_3600rpm_dig100"
DIAG = ROOT / "results" / "fluctuation_diag" / "fig"
ARCHIVE = ROOT / "results" / "clearance_study_ns081_nb121" / "data" / "summary_cases.csv"
INERTIA = ROOT / "results" / "inertia_map_q"
CONTACT_M = 4.0 * 0.53e-6  # contact = separation below 4 sigma (as in the analysis)
TEMPLATE = ROOT / "docs" / "templates" / "Lab_Presentation_format_New_20240509.pptx"
DEFAULT_BUILDER = (
    Path.home()
    / ".claude/skills/synced/4b8de1f7-f585-485c-9356-0a3a87dd17cb_d6ccceb4-5da4-4ba6-8188-38666f8fd3bc"
    / "afml-lab-ppt/scripts"
)


def load_summary(path: Path = DATA / "summary_cases.csv") -> dict[str, dict[str, float]]:
    with open(path, encoding="utf-8") as h:
        lines = [ln for ln in h if not ln.startswith("#")]
    out = {}
    for row in csv.DictReader(lines):
        out[row["case"]] = {k: float(v) for k, v in row.items() if k != "case"}
    return out


def grid_figures(s: dict, old: dict) -> dict[str, float]:
    """Loss against the film grid, and the sweep before and after the rerun. One plot per file."""

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams["font.family"] = ["Times New Roman", "Malgun Gothic"]
    plt.rcParams["mathtext.fontset"] = "stix"
    plt.rcParams["font.size"] = 11
    rows = json.loads((GRID / "summary.json").read_text(encoding="utf-8").replace("NaN", "null"))
    labels = [f"{r['n_s']}/{r['n_beta']}" for r in rows]
    loss = np.array([r["loss_w"] for r in rows])
    ratio = (loss[-1] - loss[-2]) / (loss[-2] - loss[-3])
    limit = loss[-1] + (loss[-1] - loss[-2]) * ratio / (1.0 - ratio)

    f, ax = plt.subplots(figsize=(3.8, 2.6), constrained_layout=True)
    ax.plot(range(len(loss)), loss, "o-", color="#1f77b4", label="계산값")
    ax.axhline(limit, color="#d62728", ls="--", lw=1.2, label=f"외삽값 {limit:.0f} W")
    ax.set_xticks(range(len(loss)), labels, fontsize=9)
    ax.set_xlabel(r"격자: 평면 $N_s$ / 곡면 $N_\beta$ 절점", fontfamily="Malgun Gothic")
    ax.set_ylabel("부시 손실 동력 (W)")
    ax.grid(alpha=0.3)
    ax.legend(loc="upper right", frameon=False, fontsize=10)
    f.savefig(GRID / "loss_vs_grid.png", dpi=220)
    plt.close(f)
    write_dat(
        GRID / "loss_vs_grid.dat",
        ["n_s", "n_beta", "loss_w", "extrapolated_w"],
        [
            point_zone(
                "pc2_3600rpm_dig100",
                [
                    [r["n_s"] for r in rows],
                    [r["n_beta"] for r in rows],
                    loss,
                    np.full(loss.size, limit),
                ],
            )
        ],
        title="Bush friction power against the film grid, Pressure condition 2, 3600 rpm, 100 um",
    )

    digs = list(range(0, 101, 10))
    new_sa = [s[f"seer_a_3600rpm_dig{d:03d}"]["bush_friction_w"] for d in digs]
    new_pc = [s[f"pc2_3600rpm_dig{d:03d}"]["bush_friction_w"] for d in digs]
    old_sa = [old[f"seer_a_3600rpm_dig{d:03d}"]["bush_friction_w"] for d in digs]
    old_pc = [old[f"pc2_3600rpm_dig{d:03d}"]["bush_friction_w"] for d in digs]
    f, ax = plt.subplots(figsize=(3.8, 2.6), constrained_layout=True)
    ax.plot(digs, new_pc, "o-", color="#d62728", ms=4, label="제품압력 162/242")
    ax.plot(digs, old_pc, "o--", color="#d62728", ms=3, mfc="white", lw=1, label="제품압력 81/121")
    ax.plot(digs, new_sa, "s-", color="#1f77b4", ms=4, label="SEER A 162/242")
    ax.plot(digs, old_sa, "s--", color="#1f77b4", ms=3, mfc="white", lw=1, label="SEER A 81/121")
    ax.set_yscale("log")
    ax.set_yticks([20, 50, 100, 200, 500], ["20", "50", "100", "200", "500"])
    ax.minorticks_off()
    ax.set_xlabel(r"판 깊이 $\delta$ (µm)", fontfamily="Malgun Gothic")
    ax.set_ylabel("부시 손실 동력 (W)")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8, frameon=False, loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=2)
    f.savefig(GRID.parent / "rerun_loss_vs_dig.png", dpi=220)
    plt.close(f)
    write_dat(
        GRID.parent / "rerun_loss_vs_dig.dat",
        ["dig_um", "seer_a_162_w", "seer_a_81_w", "pc2_162_w", "pc2_81_w"],
        [point_zone("3600rpm", [digs, new_sa, old_sa, new_pc, old_pc])],
        title="Bush friction power, 3600 rpm sweep, film grids 162/242 and 81/121",
    )
    # The grid study's own figures are drawn large; these two are redrawn at the size on the slide.
    f, ax = plt.subplots(figsize=(3.8, 2.6), constrained_layout=True)
    used = rows[1:]
    x = range(len(used))
    ax.plot(x, [r["E_successive_mg_s"] for r in used], "o-", color="#1f77b4", label="전 프레임")
    ax.plot(
        x,
        [r["E_successive_valid_mg_s"] for r in used],
        "s--",
        color="#ff7f0e",
        label=r"$Re_q$ < 1000 프레임",
    )
    ax.set_yscale("log")
    ax.set_xticks(list(x), labels[1:], fontsize=9)
    ax.set_xlabel(r"격자: 평면 $N_s$ / 곡면 $N_\beta$ 절점", fontfamily="Malgun Gothic")
    ax.set_ylabel("인접 격자 간 유량 변화 (mg/s)", fontsize=10)
    ax.grid(alpha=0.3)
    ax.legend(
        prop={"family": "Malgun Gothic", "size": 9},
        frameon=False,
        loc="lower center",
        bbox_to_anchor=(0.5, 1.0),
        ncol=2,
    )
    f.savefig(GRID / "deck_successive_change.png", dpi=220)
    plt.close(f)

    with open(GRID / "out_curved_window.dat", encoding="utf-8") as h:
        lines = h.read().splitlines()
    names = next(ln for ln in lines if ln.startswith("VARIABLES")).split("=", 1)[1].split()
    names = [w.strip('"') for w in names]
    arr = np.array([[float(v) for v in ln.split()] for ln in lines if ln[:1] in "-0123456789."])
    f, ax = plt.subplots(figsize=(3.8, 2.6), constrained_layout=True)
    seps = [i for i, n in enumerate(names) if n.startswith("sep_um_")]
    for i, color in zip(seps, plt.cm.viridis(np.linspace(0.0, 0.9, len(seps))), strict=True):
        label = names[i].removeprefix("sep_um_ns").replace("_nb", "/")
        ax.plot(arr[:, names.index("theta_deg")], arr[:, i], color=color, lw=1.0, label=label)
    ax.set_xlim(0, 150)
    ax.set_xlabel(r"크랭크각 $\theta$ (°)", fontfamily="Malgun Gothic")
    ax.set_ylabel("토출 곡면 최소 간극 (µm)", fontsize=10)
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8, frameon=False, loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=3)
    f.savefig(GRID / "deck_separation_window.png", dpi=220)
    plt.close(f)

    change = [abs(a - b) / b for a, b in zip(new_sa + new_pc, old_sa + old_pc, strict=True)]
    return {
        "limit": float(limit),
        "worst_change_pct": 100.0 * max(change),
        "median_change_pct": 100.0 * float(np.median(change)),
        "loss": loss,
    }


def fig(rel: str, caption: str, **extra) -> dict:
    return {"path": str(FIG / rel), "caption": caption, **extra}


def dfig(name: str, caption: str) -> dict:
    """A figure of the fluctuation diagnosis (results/fluctuation_diag/fig)."""

    return {"path": str(DIAG / f"{name}.png"), "caption": caption}


def ifig(name: str, caption: str) -> dict:
    return {"path": str(INERTIA / "fig" / f"{name}.png"), "caption": caption}


def inertia_data() -> dict:
    """The numbers of the inertia map slides, from the post-processing tables."""

    with open(INERTIA / "compare.csv", encoding="utf-8-sig") as h:
        rows = {(r["condition"], int(r["delta_um"]), r["film"]): r for r in csv.DictReader(h)}
    summ = json.loads((INERTIA / "summary.json").read_text(encoding="utf-8"))
    return {
        "rows": rows,
        "totals": summ["totals"],
        "rob": summ["robustness"],
        "valid": json.loads((INERTIA / "validation.json").read_text(encoding="utf-8")),
    }


def inertia_slides(data: dict) -> list[dict]:
    """Results of docs/INERTIA_MAP_FLOW_SPEC.md."""

    rows, totals, rob = data["rows"], data["totals"], data["rob"]

    def v(cond: str, dig: int, film: str, key: str) -> float:
        return float(rows[(cond, dig, film)][key])

    def up(cond: str, dig: int, key: str) -> float:
        t = totals["seer_a" if cond == "SEER_A" else "pc2"]
        return 100.0 * (t[str(dig)][key] - t["0"][key]) / (t[str(dig)]["total"] - t["0"]["total"])

    def span(key: str, name: str = "increase_share_NTO") -> str:
        lo, hi = rob[key][name]
        return f"{lo * 100:.0f}–{hi * 100:.0f} %"

    s100, p100 = ("SEER_A", 100, "D_arc"), ("product", 100, "D_arc")
    s50, p50 = ("SEER_A", 50, "D_arc"), ("product", 50, "D_arc")
    t = totals
    return [
        {
            "title": "유량 기준 관성 지도: 지표와 판정 문턱",
            "sections": [
                {
                    "subtitle": "입력과 지표",
                    "bullets": [
                        "진단 실행의 마지막 10 회전 저장 상태를 막 함수로 재평가 (새 적분 없음)",
                        r"판 깊이는 $\delta$ (앞의 $\Delta_p$), 압력차는 $\Delta p$ 로 표기",
                        r"$Re^*_U = |U|h^2/(\nu L_{ref})$ 전단 유동, $Re_{\dot h} = |\dot h|h/\nu$ 압착, $Re_s = \omega_c h^2/\nu$ 크랭크 주기의 관성력 대 점성력",
                    ],
                    "equations": [
                        r"\Lambda = \frac{|\dot m_{end}|}{C_d\, h_{th}\, B \sqrt{2\rho|\Delta p|}}"
                    ],
                },
                {
                    "subtitle": "판정 (명세 기본 문턱)",
                    "bullets": [
                        r"$I = \max(Re^*_q, Re^*_U, Re_{\dot h}, Re_s)$, 막 기울기 $\varepsilon_h = |\partial h/\partial s|$",
                        r"R: $I$ < 0.1 (고전 Reynolds). I: $I$ < 10 (관성 보정)",
                        r"N: $I \ge 10$, 또는 $h/L_{ref}$, $\varepsilon_h \ge 0.1$ (막 가정 깨짐)",
                        r"T: $Re_q \ge 1000$ (난류). O: $\Lambda > 1$, $C_d = 1$",
                    ],
                },
            ],
            "summary": "관성이 없는 해의 후처리이므로 영역 분류와 크기 수준으로만 사용. 검증과 값의 출처는 A7",
            "see_appendix": ["A7"],
        },
        {
            "title": "토출 곡면 관성: 압력 정점에서 가장 큼",
            "sections": [
                {
                    "subtitle": r"SEER A, $\delta$ = 100 µm",
                    "bullets": [
                        rf"최대 $Re^*_q$ = {v(*s100, 'max_re_star_q'):.0f}, $Re_q$ = {v(*s100, 'max_re_q') / 1e4:.2f}$\times10^4$ ($\theta$ ≈ 354°)",
                        rf"떨림 구간 밖 최대: $Re^*_q$ = {v(*s100, 'max_re_star_q_calm_band'):.0f}, $Re_q$ = {v(*s100, 'max_re_q_calm_band'):.0f}",
                    ],
                    "figures": [
                        ifig("map_re_star_q_SEER_A_d100", r"$Re^*_q$, 토출 곡면, 마지막 회전")
                    ],
                },
                {
                    "subtitle": r"제품압력, $\delta$ = 100 µm",
                    "bullets": [
                        rf"최대 $Re^*_q$ = {v(*p100, 'max_re_star_q'):.0f}, $Re_q$ = {v(*p100, 'max_re_q') / 1e4:.2f}$\times10^4$ (상사점 근처)",
                        rf"떨림 구간 밖 최대: $Re^*_q$ = {v(*p100, 'max_re_star_q_calm_band'):.1f}, $Re_q$ = {v(*p100, 'max_re_q_calm_band'):.0f}",
                    ],
                    "figures": [
                        ifig("map_re_star_q_product_d100", r"$Re^*_q$, 토출 곡면, 마지막 회전")
                    ],
                },
            ],
            "summary": "큰 값은 떨림 구간에 있어 크기 수준만 뜻함. SEER A 는 떨림 구간 밖에서도 $Re^*_q$ > 1 인 넓은 구간이 남음",
        },
        {
            "title": "영역 지도: T 는 토출 곡면, 50 µm 부터",
            "sections": [
                {
                    "subtitle": r"제품압력, $\delta$ = 50 µm",
                    "bullets": [
                        f"프레임 비율 N {v(*p50, 'share_frames_N') * 100:.1f} %, T {v(*p50, 'share_frames_T') * 100:.1f} %",
                        rf"T 구간 $\theta$ ≈ {rows[p50]['theta_windows_T']}°: 압력 정점의 짧은 구간",
                    ],
                    "figures": [ifig("region_D_arc_product_d050", "토출 곡면 영역, 마지막 회전")],
                },
                {
                    "subtitle": r"제품압력, $\delta$ = 100 µm",
                    "bullets": [
                        f"프레임 비율 N {v(*p100, 'share_frames_N') * 100:.0f} %, T {v(*p100, 'share_frames_T') * 100:.1f} %",
                        rf"N 점의 {v(*p100, 'N_driver_re_s') * 100:.0f} % 는 $Re_s \ge 10$, 곧 $h \ge$ 515 µm 인 열린 쪽",
                    ],
                    "figures": [ifig("region_D_arc_product_d100", "토출 곡면 영역, 마지막 회전")],
                },
            ],
            "summary": "평면 막은 모든 경우 R. 흡입 곡면은 R·I 위주이고 N 은 SEER A 100 µm 의 0.3 % 프레임뿐",
        },
        {
            "title": "손실 증가분은 N·T·O 프레임에서 나옴",
            "sections": [
                {
                    "subtitle": "SEER A",
                    "bullets": [
                        rf"증가분 중 N·T·O 몫: 50 µm {up('SEER_A', 50, 'NTO'):.0f} %, 100 µm {up('SEER_A', 100, 'NTO'):.0f} %",
                        f"설정 간 범위 {span('seer_a_50')}, {span('seer_a_100')}",
                        rf"100 µm: 프레임의 {v(*s100, 'share_frames_T') * 100:.1f} % 인 T 프레임이 {t['seer_a']['100']['T']:.0f} W",
                    ],
                    "figures": [ifig("loss_share_SEER_A", "영역별 사이클 손실, 10 회전 평균")],
                },
                {
                    "subtitle": "제품압력",
                    "bullets": [
                        rf"증가분 중 N·T·O 몫: 50 µm {up('product', 50, 'NTO'):.0f} %, 100 µm {up('product', 100, 'NTO'):.0f} %",
                        f"설정 간 범위 {span('pc2_50')}, {span('pc2_100')}",
                        rf"100 µm: 프레임의 {v(*p100, 'share_frames_T') * 100:.1f} % 인 T 프레임이 {t['pc2']['100']['T']:.0f} W",
                    ],
                    "figures": [ifig("loss_share_product", "영역별 사이클 손실, 10 회전 평균")],
                },
            ],
            "summary": "100 % 초과는 다른 프레임 손실이 $\\delta$ = 0 보다 준 것. 슬라이드 10 은 4 회전 스윕이라 이 10 회전 평균과 다름 (A7)",
        },
        {
            "title": "오리피스 상한: 토출 곡면 챔버 쪽 끝에서 초과",
            "sections": [
                {
                    "subtitle": "제품압력",
                    "bullets": [
                        rf"$|\Delta p|$ ≥ 0.1 MPa 인 O 프레임의 $\Lambda$: 50 µm 중앙값 {v(*p50, 'chamber_real_lambda_median'):.1f}, 최대 {v(*p50, 'chamber_real_lambda_max'):.1f}; 100 µm 중앙값 {v(*p100, 'chamber_real_lambda_median'):.1f}, 최대 {v(*p100, 'chamber_real_lambda_max'):.1f}",
                        "점선: 압력 정점",
                    ],
                    "figures": [ifig("lambda_D_arc_product", r"챔버 쪽 끝 $\Lambda$, 마지막 회전")],
                },
                {
                    "subtitle": "SEER A",
                    "bullets": [
                        rf"같은 기준 $\Lambda$: 50 µm 중앙값 {v(*s50, 'chamber_real_lambda_median'):.1f}, 최대 {v(*s50, 'chamber_real_lambda_max'):.1f}; 100 µm 중앙값 {v(*s100, 'chamber_real_lambda_median'):.1f}, 최대 {v(*s100, 'chamber_real_lambda_max'):.1f}",
                        rf"토출 행정의 $|\Delta p| \approx 0$ 에서는 상한이 0 으로 가서 $\Lambda$ 가 커짐 (최대 {v(*s100, 'chamber_lambda_max'):.0f})",
                    ],
                    "figures": [ifig("lambda_D_arc_SEER_A", r"챔버 쪽 끝 $\Lambda$, 마지막 회전")],
                },
            ],
            "summary": "이 프레임의 93 % 이상이 압력 유동: $\\delta \\ge$ 50 µm 는 토출 곡면 챔버 쪽 끝에 오리피스 손실 조건 필요. 크랭크 쪽 O 는 압착 위주라 맞지 않고, $\\delta \\le$ 10 µm 는 근거 없음",
        },
        {
            "title": "분류의 신뢰도: 제품압력은 안정, SEER A 는 변동",
            "sections": [
                {
                    "subtitle": "손실 중 N·T·O 프레임 몫",
                    "bullets": [
                        f"SEER A {span('seer_a_50', 'share_NTO')}, {span('seer_a_100', 'share_NTO')}; 제품압력 {span('pc2_50', 'share_NTO')}, {span('pc2_100', 'share_NTO')} (50, 100 µm)",
                        "폭의 대부분은 접촉 강성 변경 (K05, K2)",
                    ],
                    "figures": [ifig("robustness_share", "점: 기준 실행, 막대: 설정 간 범위")],
                },
                {
                    "subtitle": "토출 곡면 영역이 달라진 프레임",
                    "bullets": [
                        "제품압력 1.4 % 이하, SEER A 최대 20 %",
                        "SEER A 100 µm 는 초기값에도 민감해 프레임 비교 자체에 한계",
                    ],
                    "figures": [
                        ifig("robustness_frames", "기준 실행 대비, 허용오차·격자·접촉·초기값 변경")
                    ],
                },
            ],
            "summary": "제품압력은 분류를 그대로 쓸 수 있고, SEER A 는 경향만 사용. 접촉 강성에 따라 손실이 크게 달라짐 (SEER A 100 µm 69–248 W)",
        },
    ]


def spec(s: dict[str, dict[str, float]], grid: dict) -> dict:
    def g(case: str, key: str) -> float:
        return s[case][key]

    sa = "seer_a_{}rpm_dig{:03d}".format
    pc = "pc2_{}rpm_dig{:03d}".format
    fr_sa = [g(sa(r, 0), "bush_friction_w") for r in (1800, 4800)]
    fr_pc = [g(pc(r, 0), "bush_friction_w") for r in (2700, 3600)]
    asp_sa = g(sa(3600, 0), "in_asperity_mean_n"), g(sa(3600, 0), "out_asperity_mean_n")
    asp_pc = g(pc(3600, 0), "in_asperity_mean_n"), g(pc(3600, 0), "out_asperity_mean_n")
    b_sa = [g(sa(3600, d), "bush_friction_w") for d in (0, 50, 100)]
    b_pc = [g(pc(3600, d), "bush_friction_w") for d in (0, 50, 100)]
    pois_sa100 = g(sa(3600, 100), "curved_poiseuille_w")
    pois_pc100 = g(pc(3600, 100), "curved_poiseuille_w")
    oc_sa = [g(sa(3600, d), "out_curved_contact_pct") for d in (0, 60, 100)]
    dphi_sa = [g(sa(3600, d), "rotor_dphi_p2p_deg") for d in (0, 80, 90, 100)]
    ecx_sa100 = g(sa(3600, 100), "in_ecx_p2p_um")
    loss = grid["loss"]

    period_bullets = []
    for path in sorted(PERIOD.glob("*_8rev.npz")):
        case = path.name.removesuffix("_8rev.npz")
        dig = int(case.split("_dig")[1])
        label = "SEER A" if case.startswith("seer_a") else "제품압력"
        z4 = np.load(ROOT / "results" / "clearance_study" / "cases" / case / "orbit.npz")
        z8 = np.load(path)

        def stats(z):
            rot = float(np.degrees(np.mean(z["rotor_attitude_deviation_rad"])))
            contact = 100.0 * float(np.mean(z["out_curved_separation_m"] < CONTACT_M))
            return rot, contact, float(z["bush_friction_power_w"])

        (r4, c4, f4), (r8, c8, f8) = stats(z4), stats(z8)
        period_bullets.append(
            rf"{label}, $\Delta_p$ = {dig} µm: 로터 평균 자세각 {r4:.3f} / {r8:.3f}°, "
            f"토출 곡면 접촉 {c4:.0f} / {c8:.0f} %, 손실 {f4:.0f} / {f8:.0f} W"
        )

    slides = [
        {
            "title": "해석 목적과 부시 판 깊이 정의",
            "sections": [
                {
                    "subtitle": "배경",
                    "bullets": [
                        "챔퍼 가공과 부시 형상이 버(burr) 제거 가공에서 불규칙하게 변함 (문의 결과)",
                        "2700 rpm 영상 평균 윤곽: 부시 반지름이 도면보다 47 / 81 µm 작음",
                        r"부시 윤곽 전체를 안쪽으로 $\Delta_p$ 만큼 판 형상으로 기본 간극의 영향을 봄",
                    ],
                    "figures": [
                        fig(
                            "setup/dig_schematic.png",
                            r"부시 조각 $B_S$, $B_D$ 와 판 형상 (간극·판 깊이 10 배 과장)",
                        )
                    ],
                },
                {
                    "subtitle": "판 깊이와 공칭 간극",
                    "bullets": [
                        r"곡면 반지름 $R_p - \Delta_p$, 평면 $d_f + \Delta_p$, 모서리 R 중심 고정",
                        r"$\Delta_p$ = 0–100 µm, 10 µm 간격; 조각 질량은 면적비만큼 감소 (100 µm: 0.926 배)",
                    ],
                    "figures": [fig("setup/gaps_vs_dig.png", r"$\Delta_p$ 에 따른 공칭 간극")],
                },
            ],
            "summary": r"판 깊이 $\Delta_p$ 만큼 곡면·평면 간극이 각각 늘고 옆 방향 유격은 $2\Delta_p$ 늘어남",
            "see_appendix": ["A1"],
        },
        {
            "title": "R22 시험기 압력 조건과 해석 케이스",
            "body": [
                {"sub": "SEER A (Seasonal Energy Efficiency Ratio 시험 조건 A)"},
                "흡입 / 토출 5.73 / 16.06 kgf/cm²G → 0.663 / 1.676 MPa (절대압), 압력비 2.53",
                "크랭크 쪽 압력 16 kgf/cm²G = 1.670 MPa, 폴리트로픽 지수 $n$ = 1.10",
                "회전수 1800, 3000, 3600, 4800 rpm",
                {"sub": "제품압력 (Pressure condition 2, 압력 안정 영상만)"},
                "흡입 / 토출 5.73 / 22.92 kgf/cm²G → 0.663 / 2.349 MPa, 압력비 3.54",
                "크랭크 쪽 압력 4.0 MPa (절대압), $n$ = 1.09; 크랭크 쪽–흡입 압력차 3.34 MPa (SEER A 1.01 MPa)",
                "회전수 2700, 3000, 3600 rpm",
            ],
            "summary": "도면 형상 7 케이스 + 3600 rpm 판 깊이 스윕 2 × 10 케이스, 모두 수렴 시험으로 정한 막 격자 162 / 242 로 계산",
            "see_appendix": ["A1"],
        },
        {
            "title": "막 격자 수렴 시험: 사이클 손실은 수렴",
            "sections": [
                {
                    "subtitle": "부시 손실 동력",
                    "bullets": [
                        "제품압력 3600 rpm, $\\Delta_p$ = 100 µm (떨림이 가장 큰 케이스), 격자 5 개",
                        f"손실 {loss[0]:.0f} → {loss[1]:.0f} → {loss[2]:.0f} → {loss[3]:.0f} → {loss[4]:.0f} W, 차이가 2 배마다 약 1/3",
                    ],
                    "figures": [
                        {
                            "path": str(GRID / "loss_vs_grid.png"),
                            "caption": "격자에 따른 부시 손실 동력",
                        }
                    ],
                },
                {
                    "subtitle": "같은 크랭크각의 막 끝 유량",
                    "bullets": [
                        "전 프레임 RMS 변화는 137 000 → 16 700 mg/s 로 감소",
                        "간극 Reynolds 수 $Re_q = |q|/\\nu$ (관성력/점성력) < 1000 프레임만 보면 8 000–11 000 mg/s 에서 정체",
                    ],
                    "figures": [
                        {
                            "path": str(GRID / "deck_successive_change.png"),
                            "caption": "인접 격자 간 유량 변화 (RMS)",
                        }
                    ],
                },
            ],
            "summary": f"사이클 적분량은 외삽값 {grid['limit']:.0f} W 로 수렴하지만, 같은 크랭크각 유량은 전 구간에서 수렴하지 않음",
        },
        {
            "title": "떨림 구간은 크랭크각별로 수렴하지 않음",
            "sections": [
                {
                    "subtitle": "$\\theta$ ≈ 30–120°: 되튐 시점이 격자마다 다름",
                    "bullets": [
                        "되튐 시점이 몇 도씩 어긋나고, 그 순간 간극이 달라져 압력 유동 값이 달라짐",
                        "81 / 121 이상에서 진폭과 감쇠 양상은 비슷해짐",
                    ],
                    "figures": [
                        {
                            "path": str(GRID / "deck_separation_window.png"),
                            "caption": "토출 곡면 최소 간극, 격자 5 개",
                        }
                    ],
                },
                {
                    "subtitle": "$\\theta$ = 140–330°: 안착 구간",
                    "bullets": [
                        "평면 막: 81 절점부터 최세 격자 대비 1–2 %",
                        "흡입 곡면: 외삽 오차 약 5.6 % (121) → 2.4 % (242) → 1 % (484)",
                        "토출 곡면: 약 5 % 에서 정체 (돌기 접촉 구간이라 격자로 줄지 않음)",
                    ],
                },
            ],
            "summary": "떨림 곡선의 경향과 진폭은 쓸 수 있으나, 되튐 시점과 그 순간의 유량 값은 격자 의존이므로 대표값이 아님",
        },
        {
            "title": "격자 결정: 평면 162 / 곡면 242 절점",
            "sections": [
                {
                    "subtitle": "결정과 재계산",
                    "bullets": [
                        "손실 외삽 오차: 121 약 8 %, 242 약 3 %, 484 약 1 % (곡면 절점)",
                        f"162 / 242 로 27 케이스 재계산: 손실 변화 중앙값 {grid['median_change_pct']:.0f} %",
                        f"SEER A 60–90 µm 는 최대 {grid['worst_change_pct']:.0f} % 변화, 0.88° 로터 흔들림은 사라짐",
                    ],
                    "figures": [
                        {
                            "path": str(GRID.parent / "rerun_loss_vs_dig.png"),
                            "caption": "재계산 전후 부시 손실 동력, 3600 rpm",
                        }
                    ],
                },
                {
                    "subtitle": "적용 범위",
                    "bullets": [
                        "SEER A 50 µm 손실: 격자 2, 4 배에 51 → 35 → 37 W (A6)",
                        "축소 Reynolds 수 $Re^* = Re_q\\,h/L$ (막 안 관성력/점성력) > 1: 100 µm 토출 곡면 $\\theta$ ≈ 0–120° 전 프레임",
                        "이 구간은 윤활 근사 밖 (유량·손실 과대)",
                    ],
                },
            ],
            "summary": "정량: 평균 자세각, 도면 형상과 제품압력의 사이클 손실. 정성: SEER A 50 µm 이상의 손실, 100 µm 떨림 구간의 크랭크각별 값",
        },
        {
            "title": "도면 형상 부시: 압력 조건과 회전수",
            "sections": [
                {
                    "subtitle": "부시 손실 동력",
                    "bullets": [
                        f"SEER A {fr_sa[0]:.1f}–{fr_sa[1]:.1f} W, 제품압력 {fr_pc[0]:.0f}–{fr_pc[1]:.0f} W",
                        "회전수가 오르면 두 조건 모두 증가",
                    ],
                    "figures": [
                        fig("speeds/bush_friction_vs_rpm.png", "부시 손실 동력 (도면 형상)")
                    ],
                },
                {
                    "subtitle": "돌기 접촉",
                    "bullets": [
                        f"3600 rpm 평균 접촉력 (흡입 / 토출): SEER A {asp_sa[0]:.0f} / {asp_sa[1]:.0f} N, "
                        f"제품압력 {asp_pc[0]:.0f} / {asp_pc[1]:.0f} N",
                        r"평면 유막은 도면 형상 모든 케이스에서 1–1.3 µm (접촉 판정 $4\sigma$ = 2.1 µm 아래)",
                    ],
                    "figures": [fig("speeds/asperity_vs_rpm.png", "평균 돌기 접촉력 (도면 형상)")],
                },
            ],
            "summary": "제품압력은 크랭크 쪽 압력이 커서 조각을 미는 힘이 크고, 손실이 같은 회전수의 SEER A 보다 약 6–7 배",
        },
        {
            "title": "판 깊이에 따른 운동: 로터가 돌아 유격을 토출 쪽으로 몰아줌",
            "sections": [
                {
                    "subtitle": "조각과 로터의 위치",
                    "bullets": [
                        "평면은 베인에 붙은 채 (유막 1–3.5 µm), 흡입 곡면 간극 8 µm 이내 (SEER A 100 µm 만 84 µm)",
                        r"로터 자세각이 $\Delta_p$ 10 µm 당 약 0.045° 더 돌아 롤러 홀이 $2\Delta_p$ 옆으로 이동, 유격은 토출 곡면 쪽에 열림",
                    ],
                    "figures": [
                        fig("traces_seer_a/rotor_dphi.png", "로터 자세각 편차, SEER A 3600 rpm")
                    ],
                },
                {
                    "subtitle": "큰 판 깊이에서 로터 흔들림",
                    "bullets": [
                        f"로터 자세각 진폭: {dphi_sa[0]:.3f}° (0) → {dphi_sa[1]:.2f}° (80) → "
                        f"{dphi_sa[3]:.2f}° (100 µm), SEER A",
                        rf"SEER A 100 µm: 8 회전째 자세각 진폭 0.19° 로 비슷 (조각 중심 {ecx_sa100:.0f} µm)",
                    ],
                    "figures": [
                        fig(
                            "sweep_3600rpm/rotor_dphi_p2p_vs_dig.png",
                            "로터 자세각 편차 진폭, 3600 rpm",
                        )
                    ],
                },
            ],
            "summary": "판 깊이는 로터의 평균 자세각 증가로 나타나며 (회전마다 재현), 영상의 로터 기울기와 비교할 지표가 됨",
        },
        {
            "title": "토출 부시 곡면의 떨림 (rattling)",
            "sections": [
                {
                    "subtitle": "SEER A",
                    "bullets": [
                        r"하중 방향이 바뀌는 $\theta$ ≈ 0–85°, 190–360° (50 µm) 에서 곡면 간극이 열렸다 닫힘",
                        f"토출 곡면 접촉 구간 {oc_sa[0]:.0f} % (0) → {oc_sa[1]:.0f} % (60) → {oc_sa[2]:.0f} % (100 µm)",
                    ],
                    "figures": [
                        fig("traces_seer_a/out_curved_sep.png", "토출 곡면 최소 간극, SEER A")
                    ],
                },
                {
                    "subtitle": "제품압력",
                    "bullets": [
                        r"높은 크랭크 쪽 압력이 조각을 눌러 떨림은 $\theta$ ≈ 0–85° (100 µm) 로 좁음",
                        "그 밖의 구간은 판 깊이와 관계없이 접촉 유지",
                    ],
                    "figures": [
                        fig("traces_pc2/out_curved_sep.png", "토출 곡면 최소 간극, 제품압력")
                    ],
                },
            ],
            "summary": "판 깊이가 커지면 토출 부시가 롤러 홀 안에서 떠서 부딪히며, 100 µm 에서는 그 시점이 회전과 격자에 따라 달라짐",
            "see_appendix": ["A2", "A3"],
        },
        {
            "title": "판 깊이에 따른 손실 동력",
            "sections": [
                {
                    "subtitle": "SEER A",
                    "bullets": [
                        f"부시 손실 {b_sa[0]:.1f} → {b_sa[1]:.1f} → {b_sa[2]:.0f} W (0 / 50 / 100 µm)",
                        f"100 µm 에서 곡면 압력 유동 (Poiseuille) 손실이 {pois_sa100:.0f} W",
                    ],
                    "figures": [
                        fig(
                            "sweep_3600rpm/friction_breakdown_seer_a.png",
                            "손실 동력 구성, SEER A 3600 rpm",
                        )
                    ],
                },
                {
                    "subtitle": "제품압력",
                    "bullets": [
                        f"부시 손실 {b_pc[0]:.0f} → {b_pc[1]:.0f} → {b_pc[2]:.0f} W (0 / 50 / 100 µm)",
                        f"100 µm 에서 Poiseuille 손실 {pois_pc100:.0f} W, 평면 손실은 줄어듦",
                        "100 µm 는 떨림이 비주기라 회전마다 손실이 10–16 % 달라짐 (A3)",
                    ],
                    "figures": [
                        fig(
                            "sweep_3600rpm/friction_breakdown_pc2.png",
                            "손실 동력 구성, 제품압력 3600 rpm",
                        )
                    ],
                },
            ],
            "summary": "손실 증가는 접촉 마찰이 아니라 넓어진 곡면 간극으로 크랭크 쪽 오일이 새는 유동 손실 (간극 세제곱 비례, 100 µm 값은 상한)",
            "see_appendix": ["A3"],
        },
        {
            "title": "유량 요동 진단: 대상과 판정 방법",
            "sections": [
                {
                    "subtitle": "대상과 실행",
                    "bullets": [
                        "대상 $Q$: 토출 곡면 막의 챔버 쪽 끝 오일 질량 유량 (mg/s). 코드에 유체 관성항이 없어 요동은 관성 효과가 아님",
                        r"3600 rpm, $\Delta_p$ = 0, 10, 50, 100 µm, 14 회전 중 마지막 10 회전, 회전당 720 샘플",
                        "해석 코드는 고치지 않고 입력과 실행 옵션만 바꿔 41 회 실행",
                    ],
                },
                {
                    "subtitle": "지표와 가설",
                    "bullets": [
                        r"Cycle-to-Cycle Variation (CCV) = RMS($Q-Q_{pa}$) / RMS($Q_{pa}-\bar{Q}$): 사이클마다 반복되지 않는 성분의 비. RMS 는 Root Mean Square, $Q_{pa}$ 는 위상 평균",
                        r"High-Frequency 지수 (HF): $f_{cut}$ = 40 $f_c$ 위 성분의 RMS 비. $f_c$ = 60 Hz 는 크랭크 주파수",
                        "가설: H1 수치, H2 부시 동역학, H3 접촉, H4 캐비테이션",
                    ],
                },
            ],
            "summary": r"판정 문턱은 명세 기본값을 그대로 적용. 바꾼 것은 $f_{cut}$ (20 → 40 $f_c$) 하나이며 모든 케이스에 같은 값을 씀",
            "see_appendix": ["A4", "A5"],
        },
        {
            "title": "유량 튐의 정체: 열린 간극으로 새는 압력 유동",
            "sections": [
                {
                    "subtitle": "토출 부시가 곡면에서 튐",
                    "bullets": [
                        r"하중 반전 ($\theta$ ≈ 350°) 뒤 조각이 곡면을 치고 되튀며 간극이 192–355 µm 까지 열림",
                        r"토출 곡면 접촉 횟수 / 사이클 ($\Delta_p$ = 0, 10, 50, 100 µm): SEER A 1, 2, 22, 30, 제품압력 1, 3, 5, 26",
                    ],
                    "figures": [
                        dfig("mech_gap_pc2_dig100", "토출 곡면 최소 간극, 제품압력 100 µm")
                    ],
                },
                {
                    "subtitle": "유량 분산의 대부분이 압력 유동",
                    "bullets": [
                        "압력 유동 비율: 0–10 µm 1–9 %, 50 µm 76–89 %, 100 µm 98–99 %",
                        "0–10 µm 의 주성분은 squeeze 유동 (51–80 %)",
                        r"최대 유량은 막 양끝 압력차 3.2–5.0 MPa 인 $\theta$ ≈ 347–351° 에서 발생",
                    ],
                    "figures": [
                        dfig("mech_flow_pc2_dig100", "챔버 끝 유량의 성분, 제품압력 100 µm")
                    ],
                },
            ],
            "summary": r"유량 튐은 간극 세제곱 × 압력차로 커지는 압력 유동. 최대 $4.8\times10^6$ mg/s 는 윤활 근사 밖 값이라 상한으로만 읽어야 함",
        },
        {
            "title": "사이클 간 변동의 정체는 조건마다 다름",
            "sections": [
                {
                    "subtitle": "제품압력: 느린 드리프트",
                    "bullets": [
                        "CCV 0.19–0.20 은 사이클에 대한 직선 추세를 빼면 0.05–0.08",
                        "14 회전에서 주기 정상 미도달: 마지막 회전 변화 9.5, 37.8 µm (기준 0.05 µm)",
                    ],
                    "figures": [
                        dfig("repeat_rms_pc2_dig100", "사이클별 유량 RMS, 제품압력 100 µm")
                    ],
                },
                {
                    "subtitle": "SEER A 100 µm: 튐 유무 전환",
                    "bullets": [
                        r"압력 정점 ($\theta$ ≈ 348°, 점선) 에 조각이 떠 있으면 $4.8\times10^6$ mg/s, 붙어 있으면 사이클 최대가 약 1/5–1/9",
                        "전환이 일부 사이클에만 생겨 CCV 가 설정에 따라 0.03–0.87",
                    ],
                    "figures": [
                        dfig(
                            "spike_gap_seer_a_dig100",
                            "토출 곡면 최소 간극, 허용오차 1/100 + 격자 2 배",
                        )
                    ],
                },
            ],
            "summary": "명세의 요동 있음 기준 (10 µm 의 3 배): 제품압력 50, 100 µm 충족. SEER A 는 기준 격자에서 미달, 수렴 설정에서 충족",
            "see_appendix": ["A4"],
        },
        {
            "title": "H1 수치: 제품압력 기각, SEER A 지지",
            "sections": [
                {
                    "subtitle": "제품압력: 기각",
                    "bullets": [
                        "허용오차 1/10, 1/100 (T2, T4), 격자 2 배 (G2) 에서 CCV, HF, 요동 주파수 $f_{fl}$ 변화 모두 1 % 미만",
                        "초기 변위 1 nm (P1) 의 $y_d$ 차이 2 µm 이하",
                    ],
                    "figures": [
                        dfig(
                            "settings_pc2_dig100",
                            "설정별 요동 지표, 제품압력 100 µm (K05, K2: 접촉 탄성계수 0.5, 2 배)",
                        )
                    ],
                },
                {
                    "subtitle": "SEER A: 지지, 요동은 남음",
                    "bullets": [
                        "50 µm: 격자 2, 4 배에 CCV 178, 20 % 변화, 손실 51 → 35 → 37 W",
                        "100 µm: T2 → T4 에 CCV 294 %, HF 변화 10 % 미만",
                        "100 µm: 초기 변위 1 nm 만으로 $y_d$ 567 µm 차이 (T2 520 µm)",
                    ],
                    "figures": [dfig("settings_seer_a_dig100", "설정별 요동 지표, SEER A 100 µm")],
                },
            ],
            "summary": "미수렴 허용 단계 없음, 막은 직접 해법이라 반복 오차 해당 없음. SEER A 100 µm 는 수치 오차와 초기값 민감성을 10 사이클로 분리할 수 없음",
            "see_appendix": ["A6"],
        },
        {
            "title": "H2 부시 동역학: 감쇠는 크게 줄지만 규칙은 갈림",
            "sections": [
                {
                    "subtitle": "막 감쇠 감소",
                    "bullets": [
                        r"토출 조각 $y$ 방향 막 감쇠 $c$: 0 → 100 µm 에서 약 30–50 배 감소",
                        r"감쇠비 $\zeta$ = $c$ / (2$\sqrt{km}$) (1 이상이면 진동 없이 수렴; $k$ 막 강성, $m$ 조각 질량): 제품압력 10 → 0.38, SEER A 는 $k$ 가 0 에 가까워 단조롭지 않음",
                    ],
                    "figures": [dfig("trend_damping", "요동 구간 막 감쇠의 중앙값")],
                },
                {
                    "subtitle": "되튐 증가와 규칙 판정",
                    "bullets": [
                        "되튐 비 (충돌 후 / 전 속도): 제품압력 0.02 → 0.86, SEER A 0.69 → 0.87",
                        "coherence (선형 상관) ≥ 0.8 은 0, 10 µm 에도 성립해 구분력 없음",
                        r"제품압력 50 µm 지지: $f_{fl}$ ≈ 고유진동수 $f_n$, 단 $f_{fl}$ 이 $f_{cut}$ 바로 위",
                    ],
                    "figures": [dfig("trend_rebound", "토출 곡면 되튐 비")],
                },
            ],
            "summary": r"$f_{fl}$ 이 $f_n$ 과 대체로 맞지 않음: 되튐의 복원력은 막이 아니라 접촉과 압력 하중에서 오며, 공진보다 감쇠 저하로 해석",
        },
        {
            "title": "H3 접촉: SEER A 50 µm 지지, 나머지 불확정",
            "sections": [
                {
                    "subtitle": "시간 일치",
                    "bullets": [
                        "토출 곡면 접촉 / 사이클: 1–3 (0–10 µm), 5–22 (50 µm), 26–30 (100 µm)",
                        "요동 피크가 접촉 전후에 있는 비율 (문턱 0.7): SEER A 0.72, 0.67, 제품압력 0.41, 0.46 (50, 100 µm), 우연 수준 0.11–0.42",
                    ],
                    "figures": [dfig("trend_events", "토출 곡면 접촉 횟수")],
                },
                {
                    "subtitle": "접촉 강성 민감도",
                    "bullets": [
                        "탄성계수 0.5, 2 배에도 최대 간극은 3 % 이내로 같음",
                        "SEER A 100 µm: 0.5 배에서 최대 유량 약 1/8. 제품압력: 5 % 이내",
                        r"침투 깊이 최대 18 µm (거칠기 $\sigma$ = 0.53 µm): 돌기 모델 범위 밖, 접촉 감쇠 파라미터 없음",
                    ],
                    "figures": [dfig("h3_k_peak", "접촉 탄성계수에 따른 최대 유량")],
                },
            ],
            "summary": "접촉은 되튐의 복원력과 SEER A 의 튐 유무를 좌우하지만, 유량 크기는 간극과 압력차가 정함",
        },
        {
            "title": "H4 캐비테이션: 모두 불확정, 주원인 근거 없음",
            "sections": [
                {
                    "subtitle": "막 질량 보존 오차",
                    "bullets": [
                        r"$E$ = 유입 − 유출 − d$V$/d$t$. 토출 곡면 RMS($E$) / RMS($Q$) = 0.02–0.15 % (지지 문턱 1 %)",
                        "기준 격자 50–100 µm 값은 캐비테이션 없는 프레임의 값과 비슷한 이산화 오차 수준",
                        "평면 막은 자기 유량 대비 12–433 % 이나 $Q$ 대비 0.12 % 이하",
                    ],
                    "figures": [dfig("trend_mass_error", "토출 곡면 질량 보존 오차 (점선: 문턱)")],
                },
                {
                    "subtitle": "캐비테이션 경계",
                    "bullets": [
                        r"토출 곡면 캐비테이션 프레임 비율은 $\Delta_p$ 와 함께 감소 (0.43 → 0.002)",
                        "피크와 경계 점프 겹침: 전체 막 0.74–0.93, 토출 곡면만 0.07–0.57",
                        "코드는 half-Sommerfeld 방식, 비교할 다른 방식 없음",
                    ],
                    "figures": [dfig("trend_cav_share", "토출 곡면 캐비테이션 프레임 비율")],
                },
            ],
            "summary": "오차 < 1 %, 겹침 > 30 % 라 규칙상 불확정이나, 오차 크기와 경향은 캐비테이션이 주원인이 아님을 가리킴",
        },
        {
            "title": "유량 요동 종합 판정",
            "sections": [
                {
                    "subtitle": "명세 규칙 판정",
                    "bullets": [
                        "SEER A 는 수렴 설정 (50 µm: 격자 4 배, 100 µm: 허용오차 1/100 + 격자 2 배) 에서 판정, 요동은 둘 다 남음",
                        "제품압력 100 µm 는 지지된 가설 없음: 규칙상 미상",
                    ],
                    "figures": [dfig("verdict_matrix", "가설별 판정 (명세 문턱 그대로)")],
                },
                {
                    "subtitle": "직접 근거로 본 인과 (해석)",
                    "bullets": [
                        r"막 감쇠 저하 (H2) → 곡면 되튐 반복 (H3) → 압력 정점에 간극 개방 → $Q \propto h^3\Delta p$",
                        "H1 은 SEER A 의 정량값에 해당하며, 튐 자체는 모든 설정에 남음",
                        "감쇠만 바꾼 실행은 범위 밖이라 H2 인과는 정황 근거",
                    ],
                    "figures": [
                        dfig("q_vs_h3dp", "압력 유동과 간극 세제곱 × 압력차 (간극 10 µm 이상)")
                    ],
                },
            ],
            "summary": "SEER A: 관성항 추가 전에 격자·접촉 문제를 먼저 다뤄야 함. 제품압력: 막 감쇠·강성이 핵심이므로 관성항 (특히 부가 질량) 이 동역학을 바꿀 수 있어 다음 단계 비교 대상",
        },
        *inertia_slides(inertia_data()),
        {
            "type": "conclusion",
            "title": "결론",
            "conclusions": [
                "격자 162 / 242: 제품압력 100 µm 손실은 외삽값 대비 약 3 %, SEER A 50 µm 는 격자 2 배에 약 30 % 감소",
                "유격은 로터 자세각 증가 (10 µm 당 0.045°) 와 토출 곡면 간극으로 나타나고, 제품압력 손실은 SEER A 의 약 6–7 배",
                "50 µm 이상: 떨림과 Poiseuille 손실 증가, 유량 튐은 열린 곡면 간극으로 새는 압력 유동 (제품압력 H1 기각, SEER A H1 지지)",
                "관성 지도: T 는 토출 곡면 50 µm 부터, 100 µm 손실 증가분은 N·T·O 프레임, 챔버 쪽 끝 $\\Lambda$ 최대 약 8",
            ],
            "future": [
                "가시화 영상의 로터 자세각과 토출 곡면 간극을 판 깊이 케이스와 비교해 실제 간극 추정",
                "실측 부시 치수 (곡면 반지름, 두께) 를 받아 해당 판 깊이로 재계산",
                "$\\delta \\ge$ 50 µm: 토출 곡면 챔버 쪽 끝에 오리피스 손실 조건 추가 ($C_d$ 결정 포함), 오일·냉매 혼합 가정 점검, 제품압력부터 관성 보정 비교",
                "떨림 구간 20 회전 이상 통계, SEER A 50 µm 이상은 격자 2 배 이상 재계산과 접촉 모델 점검",
            ],
        },
    ]

    appendix = [
        {
            "title": "해석 설정과 코드 변경",
            "body": [
                {"sub": "설정"},
                "4 회전, 180 샘플, 막 격자 $N_s$ / $N_\\beta$ = 162 / 242 (production 81 / 121 의 2 배), 접촉 켬; 오일 POE VG32 75 °C",
                "케이스별 포트 압력, 크랭크 쪽, $n$ 을 궤도 적분에 직접 전달 (코드 상수는 그대로)",
                "기체력과 체적 trace 도 판 형상 부시를 사용",
                {"sub": "주의"},
                "제품압력은 응축 포화온도 58.5 °C 로 실제 오일 온도가 75 °C 보다 높을 수 있음 (미반영)",
                "떨림·개방 구간 ($\\theta$ ≈ 0–140°, 330–360°) 은 윤활 근사 밖으로, 유량과 손실은 과대",
            ],
        },
        {
            "title": "판 깊이에 따른 곡면 접촉과 최소 간극",
            "sections": [
                {
                    "subtitle": "곡면 접촉 구간",
                    "bullets": [r"간극 $4\sigma$ (2.1 µm) 아래인 크랭크각 비율 (한 회전 값)"],
                    "figures": [
                        fig("sweep_3600rpm/curved_contact_vs_dig.png", "곡면 접촉 구간, 3600 rpm")
                    ],
                },
                {
                    "subtitle": "곡면 최소 간극",
                    "bullets": ["음수 = 충돌 중 돌기 모델의 침투, 크기는 정량적으로 쓰지 않음"],
                    "figures": [
                        fig("sweep_3600rpm/curved_sep_min_vs_dig.png", "곡면 최소 간극, 3600 rpm")
                    ],
                },
            ],
        },
        {
            "title": "주기성 확인 (8 회전 재계산)",
            "bullets": period_bullets or ["(재계산 결과 없음)"],
            "summary": "4 회전 / 8 회전의 마지막 회전 비교: 로터 평균 자세각은 같고 (차 0.005° 이하), 100 µm 에서는 토출 곡면 접촉 비율과 손실 (10–16 %) 이 회전마다 달라짐",
        },
        {
            "title": "유량 요동 진단: 차단 주파수와 판정 문턱",
            "body": [
                {"sub": "$f_{cut}$ 과 지표의 한계"},
                r"기본값 20 $f_c$ 는 모든 깊이에 있는 상사점 펄스의 첫 스펙트럼 덩어리 (약 40 $f_c$ 까지) 를 잘라 $f_{fl}$ 이 21 $f_c$ 에 붙어서 40 $f_c$ 로 옮김",
                r"40 $f_c$ 에서도 스펙트럼은 뚜렷한 피크 없는 빗 모양이라 $f_{fl}$ (41–74 $f_c$) 은 시간 척도로 약함. HF 는 깊이 구분력이 없고, 되튐 지표는 시간 영역에서 따로 냄",
                {"sub": "문턱 (명세 기본값)"},
                "H1: 30 % / 10 %. H2: coherence 0.8 / 0.5, $f_n$ ±20 %, 오감 겹침 70 % / 30 %. H3: 겹침 70 % / 30 %, 강성 변경 30 % / 10 %. H4: 오차 1 % / 0.1 %, 겹침 70 % / 30 %",
                r"H3 강성 변경 지지는 $f_{fl}$ 변화에서 나옴 (SEER A 50 µm: 41 → 78 $f_c$). H4 는 토출 곡면 기준이며, 평면 막 오차로 읽으면 일부 경우 지지가 됨",
            ],
            "summary": "판정은 문턱을 바꾸지 않은 규칙 결과이고, 빗 모양 스펙트럼과 우연 겹침은 report.md 에 함께 적음",
        },
        {
            "title": "유량 요동 진단: 코드 확인 결과",
            "body": [
                {"sub": "해석 코드"},
                "유량: 오일 막 경계 유량, 토출 조각 곡면 막의 챔버 쪽 끝, mg/s",
                "적분: Backward Differentiation Formula (BDF), 가변 간격, 상대 허용오차 $10^{-5}$. 분석 구간 중앙 간격 0.18–1.5 µs",
                "막: 격자 162 / 242, 직접 삼중대각 해법 (반복 없음), half-Sommerfeld 캐비테이션",
                {"sub": "모델 값"},
                r"접촉: Greenwood–Tripp, 환산 탄성계수 115 GPa, 감쇠 파라미터 없음, 판정 간극 4$\sigma$ = 2.12 µm",
                r"조각: 질량 6.341 g (면적비로 감소), 관성 모멘트 $2.71\times10^{-7}$ kg·m²; 3600 rpm, POE VG32 75 °C (0.0095 Pa·s)",
            ],
            "summary": "기존 4 회전 결과는 샘플 수와 회전 수가 달라 재사용하지 않고 전부 14 회전으로 다시 계산",
        },
        {
            "title": "초기값 1 nm 시험과 SEER A 50 µm 설정 비교",
            "sections": [
                {
                    "subtitle": "초기 변위 1 nm",
                    "bullets": [
                        r"토출 조각 초기 $y$ 만 1 nm 옮김: SEER A 100 µm 는 분석 구간 내내 25–567 µm 차이",
                        "그 밖의 경우는 7.4 µm 이하로 머물러 응답이 재현됨",
                    ],
                    "figures": [dfig("p1_divergence", "기준 실행과의 $y_d$ 차이 (사이클 최댓값)")],
                },
                {
                    "subtitle": "SEER A 50 µm",
                    "bullets": [
                        "허용오차와 초기값에는 둔감 (CCV 8 % 이하), 격자에 민감 (178 %)",
                        r"격자 2 배 이상에서 CCV 0.38–0.48, HF 0.43, 최대 유량 $2.6\times10^5$ mg/s 대",
                    ],
                    "figures": [dfig("settings_seer_a_dig050", "설정별 요동 지표, SEER A 50 µm")],
                },
            ],
            "summary": "SEER A 100 µm 만 초기값에 민감하고, SEER A 50 µm 는 기준 격자가 부족한 경우",
        },
        {
            "title": "관성 지도: 검증과 재현",
            "body": [
                {"sub": "통과"},
                r"단위 시험 5 개 (상대오차 $10^{-4}$), $\dot m = \rho q B$ 저장값 대비 $3\times10^{-16}$, 최대 유량 $4.78\times10^6$ mg/s, 압력 유동 비율 ±2 %p 이내",
                {"sub": "허용 범위 밖, 원인 확인"},
                "사이클 손실: 슬라이드 10 은 4 회전 스윕의 마지막 회전. 스윕 파일과 일치하고, 기준 실행 저장값과도 일치. 10 회전 평균과는 최대 19 % 차이 (제품압력 100 µm 610 → 492 W, 주기 정상 미도달)",
                r"$Re^* > 1$ 구간: 스윕 입력으로는 SEER A 0–150° 전 프레임, 10 회전 기준 실행은 0–60° 만 96 % 이상",
                r"최대 유량 크랭크각: 참값 353.5–356.5°. 슬라이드 12 의 347–351° 는 아래 A8 의 표기 차이",
            ],
            "summary": "후처리 정의 오류가 아니라 비교 대상 차이. 명세의 중단 조건에 해당하는지는 확인 필요",
        },
        {
            "title": "관성 지도: 크랭크각 표기와 입력",
            "body": [
                {"sub": "크랭크각"},
                r"슬라이드 11–18 은 $\theta$ 를 첫 저장 샘플부터 재서 참값보다 5.96° 작음. 압력 정점의 참값은 $\theta$ ≈ 354°. 슬라이드 19 이후는 참값",
                {"sub": "값의 출처와 쓰지 못한 입력"},
                r"$B$ = 20.983 mm, $L_{ref}$ = 그 프레임 막 길이 (곡면은 호 길이), 축방향 균일 1차원 (측면 누설 없음)",
                r"$\mu$ = 0.0095 Pa·s, 75 °C. 프레임별 손실은 해석 코드의 막별 소산과 경계 마찰식",
                r"10 µm 간격 스윕: 위치만 있고 속도가 없어 $p$, $\dot h$ 불가. 그림은 $\delta$ = 0, 10, 50, 100 µm 만",
            ],
        },
    ]

    return {
        "title_slide": {
            "title": "R22 시험 조건과 부시 간극 케이스 스터디",
            "cover_image": str(FIG / "setup" / "cover.png"),
            "title_ko": "판 깊이 0–100 µm 에 따른 스윙 부시 거동",
            "authors": [{"name": "송명준", "speaker": True}],
            "affiliations": ["한국과학기술원 기계공학과"],
            "event": "KAIST 산학연구",
            "date": "Nov 5, 2026",
        },
        "slides": slides,
        "appendix": appendix,
    }


def main(argv: list[str]) -> int:
    preflight.guard_results(
        [ROOT / "results" / "clearance_study" / "cases"], label="make_clearance_deck", argv=argv
    )
    ap = argparse.ArgumentParser()
    ap.add_argument("--builder", type=Path, default=DEFAULT_BUILDER)
    ap.add_argument("--pandoc", help="folder holding pandoc.exe, prepended to PATH")
    args = ap.parse_args(argv)
    DECKS.mkdir(parents=True, exist_ok=True)
    spec_path = DECKS / "R22_clearance_study_spec.json"
    summary = load_summary()
    grid = grid_figures(summary, load_summary(ARCHIVE))
    spec_path.write_text(
        json.dumps(spec(summary, grid), ensure_ascii=False, indent=1), encoding="utf-8"
    )
    out = DECKS / "R22_clearance_study.pptx"
    cmd = [
        sys.executable,
        str(args.builder / "build_deck.py"),
        str(spec_path),
        str(out),
        "--template",
        str(TEMPLATE),
    ]
    env = dict(os.environ, PYTHONIOENCODING="utf-8")
    if args.pandoc:
        env["PATH"] = args.pandoc + os.pathsep + env.get("PATH", "")
    return subprocess.call(cmd, env=env)


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
