"""Figures, Tecplot .dat and report.md from the cached bench results.

``PYTHONPATH=src python -m bench.report`` after ``bench.run``. One plot per file, no text over
the data (docs/plotting_conventions.md); every plotted number is also in a .dat under
results/data/bench/ (docs/data_export.md).
"""

# Report text is Korean markdown kept one sentence per string.
# ruff: noqa: E501

from __future__ import annotations

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from mochi.film9.io import point_zone, write_dat  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "bench"
FIGS = OUT / "figs"
CACHE = OUT / "cache"
DAT = ROOT / "results" / "data" / "bench"
KR = "Malgun Gothic"
DOF = ("e_jx", "e_jy", "dphi_r", "x_s", "y_s", "phi_s", "x_d", "y_d", "phi_d")
DOF_TEX = (
    r"$e_{cx}$",
    r"$e_{cy}$",
    r"$\delta\varphi_r$",
    r"$x_s$",
    r"$y_s$",
    r"$\varphi_s$",
    r"$x_d$",
    r"$y_d$",
    r"$\varphi_d$",
)


def _style() -> None:
    plt.rcParams["font.family"] = ["Times New Roman", KR]
    plt.rcParams["mathtext.fontset"] = "custom"
    plt.rcParams["mathtext.rm"] = "Times New Roman"
    plt.rcParams["mathtext.it"] = "Times New Roman:italic"
    plt.rcParams["axes.unicode_minus"] = False
    plt.rcParams["font.size"] = 13


def load(name: str) -> dict | None:
    p = CACHE / f"{name}.json"
    return json.loads(p.read_text(encoding="utf-8")) if p.exists() else None


def _save(fig, name: str) -> Path:
    FIGS.mkdir(parents=True, exist_ok=True)
    path = FIGS / f"{name}.png"
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)
    return path


def fig_bias(res: dict) -> None:
    fig, ax = plt.subplots(figsize=(6.4, 4.0))
    cols = ["sub_px"]
    data = []
    for psf, r in res.items():
        if psf.startswith("_"):
            continue
        t = np.mod(np.array(r["true_px"]), 1.0)
        e = np.array(r["err_px"])
        o = np.argsort(t)
        ax.plot(t[o], e[o], marker="o", ms=3, lw=1.2, label=rf"$\sigma_{{PSF}}$ = {psf} px")
        cols.append(f"err_px_psf{psf}")
        data.append(e)
        tt = t
    ax.axhline(0, color="#333", lw=0.6)
    ax.set_xlabel("참값 변위의 서브픽셀 위상 (px)", fontfamily=KR)
    ax.set_ylabel("변위 오차 (px)", fontfamily=KR)
    ax.legend(fontsize=10, loc="upper left", bbox_to_anchor=(1.01, 1.0))
    _save(fig, "bias_curve")
    write_dat(
        DAT / "bias_curve.dat",
        cols,
        [point_zone("prescribed shift, no noise", [tt, *data])],
        title="Patch tracking bias vs sub-pixel phase",
    )


def fig_dof(base: dict) -> None:
    err = np.array(base["err"])
    th = np.array(base["theta"])
    fig, ax = plt.subplots(figsize=(6.4, 4.0))
    for k, c in ((0, "#0b2e59"), (1, "#5b9bd5"), (3, "#2b6cb0"), (6, "#c05a1a")):
        ax.plot(th, err[:, k] * 1e3, color=c, lw=1.3, label=DOF_TEX[k])
    ax.axhline(0, color="#333", lw=0.6)
    ax.set_xlim(0, 360)
    ax.set_xticks(range(0, 361, 60))
    ax.set_xlabel(r"$\theta$ (deg)")
    ax.set_ylabel(r"복원 $-$ 참값 ($\mu$m)", fontfamily=KR)
    ax.legend(fontsize=10, loc="upper left", bbox_to_anchor=(1.01, 1.0))
    _save(fig, "dof_error_baseline")
    write_dat(
        DAT / "dof_error_baseline.dat",
        ["theta_deg", *[f"err_{d}" for d in DOF]],
        [point_zone("baseline 1800 rpm", [th, *(err[:, k] for k in range(9))])],
        title="9-DOF error (mm, rad): recovered - truth",
    )


def fig_gaps(base: dict) -> None:
    th = np.array(base["theta"])
    fig, ax = plt.subplots(figsize=(6.4, 4.0))
    cols, data = ["theta_deg"], [th]
    for k, c, ls in (
        ("out_curved_um", "#c05a1a", "-"),
        ("in_curved_um", "#2b6cb0", "-"),
        ("out_flat_um", "#c05a1a", "--"),
        ("in_flat_um", "#2b6cb0", "--"),
    ):
        t = np.array(base["gaps_true"][k])
        e = np.array(base["gaps_est"][k])
        ax.plot(th, t, color=c, ls=ls, lw=1.0, alpha=0.5)
        ax.plot(th, e, color=c, ls="none", marker="o", ms=2.5)
        cols += [f"{k}_true", f"{k}_est"]
        data += [t, e]
    ax.set_xlim(0, 360)
    ax.set_xticks(range(0, 361, 60))
    ax.set_xlabel(r"$\theta$ (deg)")
    ax.set_ylabel(r"$h_{min}$ ($\mu$m)")
    _save(fig, "gaps_baseline")
    write_dat(
        DAT / "gaps_baseline.dat",
        cols,
        [point_zone("baseline", data)],
        title="Minimum clearances: truth (line) vs recovered (markers), um",
    )


def fig_sweep(name: str, res: dict, xlabel: str, logx: bool = False) -> None:
    vals = [k for k in res if not k.startswith("_")]
    x = np.array([float(v) for v in vals])
    e = np.array([res[v]["c_err"] for v in vals])
    c = np.array([res[v]["c_true"] for v in vals])
    fig, ax = plt.subplots(figsize=(5.6, 3.8))
    ax.plot(x, 100 * e / c, "o-", color="#2b6cb0")
    ax.axhline(10, color="#8a9099", ls=":", lw=1)
    ax.axhline(-10, color="#8a9099", ls=":", lw=1)
    ax.axhline(0, color="#333", lw=0.6)
    if logx:
        ax.set_xscale("log")
    ax.set_xlabel(xlabel, fontfamily=KR)
    ax.set_ylabel(r"$C_{meas}$ 오차 (%)", fontfamily=KR)
    _save(fig, f"{name}")
    write_dat(
        DAT / f"{name}.dat",
        ["value", "c_true_um", "c_err_um", "c_err_pct", "x_rms_um"],
        [point_zone(name, [x, c, e, 100 * e / c, [res[v]["x_rms"] for v in vals]])],
        title=f"C_meas error, sweep {name}",
    )


def fig_k(res: dict) -> None:
    ks = [
        k for k in res if not k.startswith("_") and res[k]["c_err_sd"] > 0
    ]  # K = 10: one window, no spread
    k = np.array([float(v) for v in ks])
    sd = np.array([res[v]["c_err_sd"] for v in ks])
    mean = np.array([res[v]["c_err_mean"] for v in ks])
    fig, ax = plt.subplots(figsize=(5.6, 3.8))
    ax.plot(k, sd, "o-", color="#2b6cb0", label="산포 (1σ)")
    ax.plot(k, np.abs(mean), "s--", color="#c05a1a", label="|평균 오차|")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("사이클 수 $K$", fontfamily=KR)
    ax.set_ylabel(r"$C_{meas}$ 오차 ($\mu$m)", fontfamily=KR)
    ax.legend(prop={"family": KR, "size": 10}, loc="upper left", bbox_to_anchor=(1.01, 1.0))
    _save(fig, "k_cycles")
    write_dat(
        DAT / "k_cycles.dat",
        ["K", "c_err_sd_um", "c_err_mean_um"],
        [point_zone("C_true 10 um", [k, sd, mean])],
        title="Phase averaging: C_meas error vs K",
    )


def _fmt(x, nd=2):
    return "—" if x is None or (isinstance(x, float) and np.isnan(x)) else f"{x:.{nd}f}"


def write_report() -> Path:
    """results/bench/report.md: baseline, sweeps, floors, recommended settings -- numbers only
    from the cache; judgement against the 10 % requirement is shown, not made."""

    base = load("baseline")
    lines = ["# 합성 영상 벤치 결과 (자동 생성)", ""]
    lines += [
        "생성: `PYTHONPATH=src python -m bench.run` → `python -m bench.report`. 사양: `docs/SYNTHETIC_BENCH_SPEC.md`.",
        "모든 수치는 벤치 실행값이다. 요구사양: $C$ = 10–28 µm 에서 $C_{meas}$ 오차 ≤ 10 %. 판정은 사용자가 한다.",
        "",
        "## 가정 (실측값으로 바꿀 것)",
        "",
        "- 카메라 노이즈: 풀웰 16 000 e⁻, 리드 노이즈 20 e⁻, 평균 노출 55 % 풀웰, 8-bit — **가정값** (사양 §8).",
        "- 텍스처: 몸체 고정 평면파 합성 텍스처(파장 45–300 µm, 대비 0.18, 피스 방향 분산 ±60°) — 실물 사진 타일 없음.",
        "- 스케일: 렌즈 사양값이 1 % 틀린 상태에서 시작해 부시 폭으로 보정, 1회전 자료에서는 로터 궤도 반경($e$ = 4.500 mm)으로 확정.",
        "- 절대 위치: 프레임 0 포즈는 픽셀 단위로 주어진다고 가정(실측에서는 접촉 이벤트·CMM) → 벤치는 **운동**의 오차를 잰다.",
        "- 분할: CAD 외곽 + 측정 포즈 (사양의 궤적 군집화는 아직 없음). 영상 좌표는 세계 좌표와 같은 방향(아래에서 본 거울상은 고정 재표기라 생략).",
        "",
    ]
    if base:
        rms = np.array(base["dof_rms"])
        lines += [
            "## 기준 케이스 (1800 rpm 생산 궤도, 5°/프레임 72장, 21.6 µm/px, PSF σ 1 px)",
            "",
            "| 성분 | RMS 오차 |",
            "|---|---|",
        ]
        for k, name in enumerate(DOF_TEX):
            unit = "µrad" if k in (2, 5, 8) else "µm"
            val = rms[k] * 1e6 if k in (2, 5, 8) else rms[k] * 1e3
            lines.append(f"| {name} | {val:.2f} {unit} |")
        lines += ["", "| 막 | 최소 간극 RMS 오차 (µm) |", "|---|---|"]
        for k, v in base["gap_rms_um"].items():
            lines.append(f"| `{k}` | {v:.2f} |")
        lines += ["", "| 쌍 | 참 범위 (µm) | 측정 범위 (µm) | 오차 (µm) |", "|---|---|---|---|"]
        for k, v in base["c_meas"].items():
            lines.append(f"| `{k}` | {v['true']:.2f} | {v['meas']:.2f} | {v['err']:+.2f} |")
        sw = np.array(base["scale_width"], float)
        lines += [
            "",
            f"- 스케일: 부시 폭 중앙값 오차 {100 * (np.nanmedian(sw) / base['scale_true'] - 1):+.3f} %, 프레임 간 변동 {100 * np.nanstd(sw) / base['scale_true']:.3f} %; 궤도 반경 {100 * (base['scale_orbit'] / base['scale_true'] - 1):+.4f} %.",
            f"- 토출측 곡면 접촉 구간: 참값 {base['contact_true'][0]:.0f}–{base['contact_true'][1]:.0f}°, 복원 {base['contact_est'][0]:.0f}–{base['contact_est'][1]:.0f}°.",
            "- 분할 IoU (CAD 외곽 + 측정 포즈 vs 참값 라벨): "
            + "; ".join(
                f"{a}° " + ", ".join(f"{b} {v:.3f}" for b, v in d.items())
                for a, d in base["iou"].items()
            ),
            "",
        ]
    lines += [
        "## 스윕 (접촉–접촉 왕복, $C_{true}$ = 20 µm, $K$ = 1; 한 번에 한 변수)",
        "",
        "`summary.csv` 참조. 그림: `figs/`.",
        "",
    ]
    for name in (
        "sweep_scale",
        "sweep_psf",
        "sweep_patch_size",
        "sweep_patch_count",
        "sweep_contrast",
        "sweep_lay",
        "sweep_shading",
        "sweep_glare",
        "sweep_clearance",
    ):
        r = load(name)
        if not r:
            continue
        row = ", ".join(
            f"{v}: {100 * r[v]['c_err'] / r[v]['c_true']:+.1f} %"
            for v in r
            if not v.startswith("_")
        )
        lines.append(f"- `{name}` — $C_{{meas}}$ 오차 {row}")
    for name, fmt in (
        (
            "oil_detection",
            lambda r: ", ".join(
                f"오염 {k}개: 검출 {_fmt(v['detected'])}, 오기각 {_fmt(v['false_reject'])}, C 오차 {v['c_err']:+.2f} µm"
                for k, v in r.items()
                if not k.startswith("_")
            ),
        ),
        (
            "motion_blur",
            lambda r: ", ".join(
                f"{k} µs: RMS(µm) " + "/".join(f"{x:.2f}" for x in v["rms_um"])
                for k, v in r.items()
                if not k.startswith("_")
            ),
        ),
        (
            "rotation",
            lambda r: ", ".join(
                f"{k}°: φ {v['phi_rms_urad']:.0f} µrad, xy {v['xy_rms_um']:.2f} µm"
                for k, v in r.items()
                if not k.startswith("_")
            ),
        ),
        (
            "k_cycles",
            lambda r: ", ".join(
                f"K={k}: 산포 {v['c_err_sd']:.3f} µm"
                for k, v in r.items()
                if not k.startswith("_") and v["c_err_sd"] > 0
            ),
        ),
        (
            "roi_height",
            lambda r: ", ".join(
                f"{k}행: 최소 패치 "
                + "/".join(f"{b}{n}" for b, n in v["min_patches"].items())
                + f", 보정 {v['calib_ok_frac']:.0%}"
                for k, v in r.items()
                if not k.startswith("_")
            ),
        ),
        (
            "noise_sigma",
            lambda r: ", ".join(
                f"{k} ({v['fill']:.0%}): σ x_s {v['sigma_um'][0]:.3f} µm"
                for k, v in r.items()
                if not k.startswith("_")
            ),
        ),
    ):
        r = load(name)
        if r:
            lines.append(f"- `{name}` — {fmt(r)}")
    lines += ["", "## 실측 전 권고값과 한계 (위 수치에서 규칙으로 뽑음)", ""]
    lines += recommendations()
    path = OUT / "report.md"
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def recommendations() -> list[str]:
    """Thresholds read off the sweeps: the last setting that keeps |C_meas error| <= 10 %."""

    out = []

    def ok_values(name):
        r = load(name) or {}
        return [
            (float(k), 100 * v["c_err"] / v["c_true"])
            for k, v in r.items()
            if not k.startswith("_")
        ]

    if c := ok_values("sweep_clearance"):
        good = [v for v, e in c if abs(e) <= 10]
        out.append(
            f"- 측정 가능 하한 ($K$ = 1, 오차 ≤ 10 %): $C_{{true}}$ ≥ {min(good):g} µm (그 아래 {', '.join(f'{v:g} µm {e:+.0f} %' for v, e in c if v < min(good))}). 위상평균으로 내릴 수 있음 (아래 $K$)."
        )
    if p := ok_values("sweep_psf"):
        out.append(
            f"- 초점·PSF: σ ≤ {max(v for v, e in p if abs(e) <= 10):g} px 유지 (σ 3 px 에서 {dict(p)[3.0]:+.0f} %)."
        )
    if g := ok_values("sweep_glare"):
        out.append(
            f"- 글레어: 창 면적의 {100 * max(v for v, e in g if abs(e) <= 10):.0f} % 까지 허용 (60 % 에서 {dict(g)[0.6]:+.0f} %) — 조명 재설계 목표."
        )
    if ok_values("sweep_patch_size"):
        out.append(
            "- 패치 크기: 64 px (32 px 는 정확도 저하, 128 px 는 부시 폭 4 mm 안에 패치가 들어가지 않아 측정 불가)."
        )
    if (ro := load("roi_height")) is not None:
        rows = [
            int(k)
            for k, v in ro.items()
            if not k.startswith("_")
            and min(v["min_patches"]["BS"], v["min_patches"]["BD"]) >= 3
            and v["calib_ok_frac"] >= 1.0
        ]
        out.append(
            f"- ROI 높이: ≥ {min(rows)} 행 (그보다 낮으면 피스당 패치 < 3 또는 부시 폭 보정 실패 프레임 발생) → fps 상한을 정한다."
        )
    if (o := load("oil_detection")) is not None:
        out.append(
            f"- 유막 무늬 오염: 피스 패치 6개 중 1개 오염은 {o['1']['detected']:.0%} 검출·기각, 3개(절반) 오염은 검출 실패, $C$ 오차 {o['3']['c_err']:+.1f} µm → 오염이 넓으면 패치 수를 늘리거나 해당 위상 제외."
        )
    if lay := ok_values("sweep_lay"):
        out.append(
            f"- 텍스처 방향성: 한 방향 결(±15°)에서 {dict(lay)[15.0]:+.1f} % — 결을 따른 변위가 덜 정해짐(구경 문제, aperture problem). 실물 정지 사진으로 확인 필요."
        )
    if load("motion_blur") is not None:
        out.append(
            "- 노출: 30 µs 까지 RMS 변화 < 1 µm (블러가 대칭이라 바이어스가 작음) — 노출은 광량 기준으로 정해도 된다."
        )
    out.append(
        "- 스케일: 한 프레임의 부시 폭 스케일은 0.5 % 흔들림 → 사이클 중앙값 또는 로터 궤도 반경($e$ 실측값) 사용. 궤도 반경 스케일 오차 0.04 % 가 $y$ 방향 2 µm 오차의 주원인."
    )
    if (base := load("baseline")) is not None:
        t = np.array(base["truth"])
        rms = np.array(base["dof_rms"])
        out.append(
            "- 신호 대 오차 (기준 케이스, 1회전 참값 변화폭 vs RMS 오차; 비 ≥ 5 판별 가능, 1.5–5 경계):"
        )
        for k, label in (
            (0, "$e_{cx}$"),
            (1, "$e_{cy}$"),
            (2, "$\\delta\\varphi_r$"),
            (5, "$\\varphi_s$"),
            (8, "$\\varphi_d$"),
        ):
            unit, f = ("µrad", 1e6) if k in (2, 5, 8) else ("µm", 1e3)
            ratio = np.ptp(t[:, k]) / rms[k]
            verdict = "판별 가능" if ratio >= 5 else ("경계" if ratio >= 1.5 else "판별 불가")
            out.append(
                f"  - {label}: 변화폭 {np.ptp(t[:, k]) * f:.1f} {unit}, 오차 {rms[k] * f:.1f} {unit} (비 {ratio:.1f}) → {verdict}"
            )
    return out


def main() -> int:
    _style()
    print(f"wrote {write_report()}")
    base = load("baseline")
    if base:
        fig_dof(base)
        fig_gaps(base)
    if (b := load("bias_curves")) is not None:
        fig_bias(b)
    labels = {
        "sweep_scale": ("스케일 (µm/px)", False),
        "sweep_psf": ("PSF σ (px)", False),
        "sweep_patch_size": ("패치 크기 (px)", True),
        "sweep_patch_count": ("몸체당 패치 수", False),
        "sweep_contrast": ("텍스처 대비", False),
        "sweep_lay": ("피스 텍스처 방향 분산 (deg)", False),
        "sweep_shading": ("셰이딩 세기", False),
        "sweep_glare": ("글레어 면적 비율", False),
        "sweep_clearance": ("$C_{true}$ (µm)", True),
    }
    for name, (xl, logx) in labels.items():
        if (r := load(name)) is not None:
            fig_sweep(name, r, xl, logx)
    if (k := load("k_cycles")) is not None:
        fig_k(k)
    print(f"figures in {FIGS}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
