"""Two-slide lab deck: the roller-groove oil pocket needs no liquid-compression model.

    PYTHONPATH=src python scripts/oil_pocket_pumping.py      # numbers + figures first
    python scripts/make_oil_pocket_deck.py [--builder <afml-lab-ppt scripts dir>]

Reads ``results/oil_pocket/summary.json`` and the figures beside it, writes
``docs/ppts/oil_pocket_compression_check_spec.json`` and ``.pptx`` through the lab deck builder.
The display equations need ``pandoc`` on PATH (``--pandoc`` adds its folder).
"""

# ruff: noqa: E501

from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results" / "oil_pocket"
OUT = ROOT / "docs" / "ppts"
TEMPLATE = ROOT / "docs" / "templates" / "Lab_Presentation_format_New_20240509.pptx"
DEFAULT_BUILDER = (
    Path.home()
    / ".claude/skills/synced/4b8de1f7-f585-485c-9356-0a3a87dd17cb_d6ccceb4-5da4-4ba6-8188-38666f8fd3bc"
    / "afml-lab-ppt/scripts"
)


def spec() -> dict:
    s = json.loads((RES / "summary.json").read_text(encoding="utf-8"))
    helm = s["helmholtz_hz"]
    f_lo, f_hi = min(helm.values()) / 1e3, max(helm.values()) / 1e3
    area, lo = s["outlet_area_mm2"], s["L_o_mm"]
    dp_pm = max(abs(s["dp_min_kpa"]), s["dp_max_kpa"])
    re_lo, re_hi = min(s["Re_gap_at_speed_max"].values()), max(s["Re_gap_at_speed_max"].values())

    def fig(name, caption):
        return {"path": str(RES / name), "caption": caption}

    notes1 = f"""오일 공간 정의 (사용자 2026-11-08): 롤러 홈 원 안, 두 부시 조각 사이 베인 폭 슬롯 (|x| ≤ 4.0 mm) 에서 베인 전체 두께 구간 아래. 크랭크 쪽이며 크랭크축 급유로 4 MPa 오일이 차 있다고 본다. 롤러 크랭크 쪽 채널과 슬롯 밖 홈 바닥 틈 (0.016 cm³, 각도와 무관) 은 세지 않는다.
부피 계산: 슬롯을 1 µm 간격 열로 나눠 각 열에서 홈 원, 베인 팁, 전체 두께 시작선 사이를 정확히 적분 (scripts/oil_pocket_volume.py). 높이는 베인 팁 위 (파인 구간) 21 − 2×2.4 = 16.2 mm (레지가 고체), 팁 아래 홈 바닥 (하사점 부근) 21 mm. 크랭크각 1° 간격, 규정 운동 (prescribed_state).
결과: 파인 길이 11 mm (전체 두께 깊이 14.0 mm) 에서 V_o = {s["V_min_cm3"]:.3f} cm³ (θ = {s["theta_V_min_deg"]:.0f}°) ~ {s["V_max_cm3"]:.3f} cm³ (θ = {s["theta_V_max_deg"]:.0f}°), 변화 {s["dV_cm3"]:.3f} cm³. 부피를 바꾸는 것은 부시 슬롯을 드나드는 베인 단면 (플런저) 뿐이다.
유량: V_o(θ) 를 12 차 Fourier 급수로 맞춘 뒤 (최대 오차 {s["fourier_fit_error_cm3"]:.4f} cm³) 해석적으로 미분. ω = 2π × 3600 / 60 = {s["omega_rad_s"]:.1f} rad/s. 최대 |dV_o/dθ| = {s["dVdtheta_max_cm3_per_rad"]:.3f} cm³/rad → Q_o,max = {s["dVdtheta_max_cm3_per_rad"]:.3f} × {s["omega_rad_s"]:.1f} = {s["Q_max_cm3_s"]:.0f} cm³/s ({s["Q_max_cm3_s"] * 0.06:.1f} L/min), 한 회전 평균 |Q_o| = {s["Q_mean_abs_cm3_s"]:.0f} cm³/s. 손 검산: 레지 (위·아래 2.4 mm) 는 행정 내내 슬롯에 있으므로 부피를 바꾸는 유효 플런저 단면은 베인 폭 × 레지 사이 높이 = 8 × 16.2 = 129.6 mm². 부시가 베인을 따라 움직이는 최대 속도 ≈ e ω = 4.5 mm × 377 /s = 1.70 m/s → 129.6 mm² × 1.70 m/s = 220 cm³/s, 계산값 224 cm³/s 와 맞음. 회전당 부피 변화도 129.6 mm² × 2e (9 mm) = 1.17 cm³ 로 1.19 cm³ 와 맞음."""

    notes2 = f"""압력식 (비압축 1 차원 관로 모델: 출구 유로의 비정상 Bernoulli 식, 손실 계수만 매 순간 정상값 적용): Δp_o = (ρ_o L_o / A_o) dQ_o/dt + ζ ρ_o Q_o|Q_o| / (2 A_o²) + Q_o / G_lam.
출구 유로 (사용자 2026-11-08): 롤러 양면 크랭크 쪽 채널 (폭 8√2 = 11.31 mm, 위 2.9, 아래 3.4 mm) 에서 그 안을 지나는 베인 레지 (실측 베인 폭 {s["vane_width_mm"]:.3f} mm × 2.4 mm) 만 뺀 단면. 레지 밑은 레지–코어 틈 (위 0.5, 아래 1.0 mm), 레지 옆 크랭크 쪽 채널은 오일로 차 있어 전체 깊이가 유로. 손 계산 11.31 × 6.3 − 8.0 × 4.8 = {area["hand_channel_minus_ledges"]:.1f} mm².
형상: 채널을 폭 방향 열로 나눠 (채널 축 = 롤러 중심 → 홈 중심, 롤러 기울기 반영) 각 열을 홈 원 바닥 → 롤러 보어 (크랭크핀 구멍) 가장자리까지 따라가며, 레지 아래 (베인 팁 위, R1.5 모서리 포함) 는 틈 높이, 그 밖은 크랭크 쪽 전체 깊이 (직렬); 열들은 병렬. 하사점 부근에서 홈 바닥이 베인 팁 아래로 내려가면 레지가 코어를 벗어나고, 레지 밑 크랭크 쪽 채널은 팁과 홈 원 사이 창으로 채워져 출구가 점차 넓어진다 (min(틈 + 창 높이, 크랭크 쪽 채널 깊이)).
값: ρ_o = {s["rho_kg_m3"]:.1f} kg/m³, μ_o = {s["mu_pa_s"] * 1e3:.2f} mPa·s (POE VG32, 75 °C), 최소 단면적 A_o = {area["min"]:.1f} mm² (θ = {area["theta_min_deg"]:.0f}°, 레지 모서리가 기운 채널을 비스듬히 가로지름) ~ {area["max"]:.1f} mm² (하사점), 등가 길이 L_o = (L_o/A_o) A_o = {lo["min"]:.2f}–{lo["max"]:.2f} mm (유량 최대 θ = {s["theta_Q_max_deg"]:.0f}° 에서 {lo["at_Q_max"]:.2f} mm), ζ = 1.5 (급축소 입구 0.5 + 급확대 출구 1.0).
관성: 최대 {s["inertia_max_kpa"]:.1f} kPa. 출입구 손실: 최대 유속 U = {s["Q_max_cm3_s"]:.0f} cm³/s / {area["at_Q_max"]:.1f} mm² = {s["outlet_speed_max_m_s"]:.2f} m/s → ζ ρ U² / 2 = 1.5 × {s["rho_kg_m3"]:.0f} × {s["outlet_speed_max_m_s"]:.2f}² / 2 = {s["loss_max_kpa"]:.1f} kPa. 층류 마찰 (위·아래 평행 평판, 열 병렬): {s["laminar_max_kpa"]:.1f} kPa.
합계 (위상 포함, 크랭크각별 합): {s["dp_min_kpa"]:+.1f} ~ {s["dp_max_kpa"]:+.1f} kPa.
압축성: 오일 공간 부피 V_o 와 체적탄성계수 K_o 가 컴플라이언스, 출구 유로가 관성 → 헬름홀츠 주파수 f_H = √(K_o A_o / (ρ_o L_o V_o)) / 2π, 회전 중 최소 {f_lo:.1f}–{f_hi:.1f} kHz (K_o = 0.2 GPa 냉매 기포 – 1.5 GPa POE). 플런저 강제 성분은 12 차라도 {s["forcing_harmonic_12_hz"]:.0f} Hz 로 f_H 보다 6 배 이상 낮아 공진이 없고, 오일을 비압축으로 둔 1 차원 관로 계산이 맞다 (직접 적분 차이 {s["max_compressible_diff_kpa"]:.1f} kPa 이하)."""

    slides = [
        {
            "title": "베인 플런저가 만드는 홈 바닥 오일 펌핑 유량",
            "sections": [
                {
                    "subtitle": "오일 공간과 부피 변화",
                    "bullets": [
                        r"홈 바닥 + 베인 아래 부시 슬롯 (4 MPa 오일), 25 µm 격자 × 높이 21 mm (파인 16.2 mm)",
                        rf"$V_o$ {s['V_min_cm3']:.2f} → {s['V_max_cm3']:.2f} cm³, 회전당 {s['dV_cm3']:.2f} cm³",
                    ],
                    "figures": [fig("pocket_volume.png", r"오일 공간 부피 $V_o(\theta)$")],
                },
                {
                    "subtitle": "최대 펌핑 유량 (3600 rpm)",
                    "equations": [
                        r"Q_o=-\omega\frac{dV_o}{d\theta},\qquad \omega=\frac{2\pi N}{60}=377\ \mathrm{rad/s}"
                    ],
                    "bullets": [
                        rf"12 차 Fourier 맞춤 후 미분: 최대 기울기 {s['dVdtheta_max_cm3_per_rad']:.3f} cm³/rad",
                        rf"최대 {s['Q_max_cm3_s']:.0f} cm³/s ({s['Q_max_cm3_s'] * 0.06:.1f} L/min), 평균 {s['Q_mean_abs_cm3_s']:.0f} cm³/s",
                    ],
                    "figures": [fig("pumping_flow.png", r"펌핑 유량 $Q_o$ (+ = 홈 밖으로)")],
                },
            ],
            "summary": "베인 전체 두께 구간이 부시 슬롯을 드나드는 플런저가 되어, 회전당 1.19 cm³ (최대 224 cm³/s) 의 오일이 홈 바닥을 드나듦",
            "notes": notes1,
        },
        {
            "title": "오일 공간 압력: 관성과 출입구 손실 모두 작음",
            "sections": [
                {
                    "subtitle": "출구 유로의 비정상 Bernoulli 식",
                    "equations": [
                        r"\Delta p_o=\frac{\rho_o L_o}{A_o}\frac{dQ_o}{dt}+\zeta\frac{\rho_o Q_o|Q_o|}{2A_o^2}+\frac{12\mu_o L_o Q_o}{\sum W h^3}"
                    ],
                    "bullets": [
                        "오일 공간 → 롤러 크랭크 쪽 채널 (베인 레지 제외) → 크랭크 공간: 가속 (관성) + 입출구 손실 + 벽 마찰",
                        rf"관성 {s['inertia_max_kpa']:.0f} kPa, 출입구 손실 {s['loss_max_kpa']:.0f} kPa, 층류 {s['laminar_max_kpa']:.1f} kPa (각 최대; $A_o$ = {area['min']:.0f}–{area['max']:.0f} mm², $L_o$ = {lo['min']:.1f}–{lo['max']:.1f} mm, 형상)",
                    ],
                },
                {
                    "subtitle": "결과",
                    "bullets": [
                        rf"$\Delta p_o$ = ±{dp_pm:.0f} kPa = 크랭크 쪽 압력 4 MPa 의 {dp_pm / 40:.1f} %",
                        rf"하사점 부근은 레지가 코어를 벗어나 출구 {area['max']:.0f} mm² (유량 작음)",
                        rf"압축 항 ($K_o$ 0.2–1.5 GPa) 을 넣고 적분해도 차이 {s['max_compressible_diff_kpa']:.1f} kPa 이하 (A2)",
                    ],
                    "figures": [
                        fig(
                            "pocket_pressure.png",
                            rf"$\Delta p_o(\theta)$, 3600 rpm, $A_o$ = {area['min']:.0f}–{area['max']:.0f} mm² (형상)",
                        )
                    ],
                },
            ],
            "summary": "액 압축은 고려할 필요 없음: 오일 공간은 크랭크 쪽 압력 오일로 두고, 챔버 체적과 부시 평면 정압 하중만 보정",
            "see_appendix": ["A1", "A2"],
            "notes": notes2,
        },
    ]
    appendix = [
        {
            "title": "압력식 유도 (1): 오일 기둥의 운동량",
            "subtitle": "유선을 따른 비정상 Bernoulli 식",
            "equations": [
                r"p_1-p_2=\rho\int_1^2\frac{\partial u}{\partial t}\,ds+\frac{\rho}{2}\left(u_2^2-u_1^2\right)+\Delta p_\mathrm{loss}",
                r"\rho\int_1^2\frac{\partial u}{\partial t}\,ds=\frac{\rho L_o}{A_o}\frac{dQ_o}{dt},\qquad \Delta p_\mathrm{lam}=\frac{12\mu L\,Q}{W h^3}",
            ],
            "bullets": [
                r"1 = 오일 공간, 2 = 크랭크 공간: 둘 다 넓어 $u_1, u_2$ ≈ 0, 크랭크 공간은 크랭크 쪽 압력으로 고정",
                r"유로 안 $u = Q_o/A_o$ 를 길이 $L_o$ 로 적분한 것이 관성 항; 층류 항은 두 평판 Poiseuille 유동 (위·아래, 채널 폭 방향 열 병렬)",
                r"$\zeta$ = 입구 수축 0.5 + 출구 급확대 1.0 (분류 운동에너지가 크랭크 공간에서 모두 소산, Borda–Carnot)",
                rf"Reynolds 수 $Re = U D_h/\nu$ (관성력/점성력) ≈ {re_lo:.0f} (0.5 mm 틈) – {re_hi:.0f} (3.4 mm 크랭크 쪽): $\zeta$ 는 크기 추정, 5 로 키워도 {s['zeta5_loss_max_kpa']:.0f} kPa",
            ],
        },
        {
            "title": "압축성 확인: 오일 공간 압축 항을 넣고 직접 적분",
            "subtitle": "오일 공간 (압축성) + 출구 유로 (관성·손실) 결합 모델",
            "equations": [
                r"\frac{V_o}{K_o}\frac{dp_o}{dt}=-\frac{dV_o}{dt}-Q_o,\qquad \frac{\rho_o L_o}{A_o}\frac{dQ_o}{dt}=\Delta p_o-\zeta\frac{\rho_o Q_o|Q_o|}{2A_o^2}-\frac{12\mu_o L_o Q_o}{\sum W h^3}"
            ],
            "bullets": [
                r"압축성은 오일 공간 연속 방정식의 $K_o$ 로 들어감; Bernoulli (A1) 는 출입구 유로의 유량–압력차 관계일 뿐",
                rf"$K_o$ = 0.2 (냉매 기포) – 1.5 GPa 로 6 회전 적분: 비압축 결과와 차이 {s['max_compressible_diff_kpa']:.1f} kPa 이하",
                rf"이유: 공진 $f_H = \sqrt{{K_o A_o/(\rho_o L_o V_o)}}/2\pi$ ≥ {f_lo:.1f}–{f_hi:.0f} kHz ≫ 강제 성분 (12 차 720 Hz)",
                rf"유로를 비압축으로 둔 근거: 밀도 변화 $\Delta p_o/K_o$ ≤ {dp_pm / 0.2e6 * 1e4:.0f}×10⁻⁴, 길이 {lo['max']:.1f} mm ≪ 파장 0.64–1.75 m (음속 {s['sound_speed_m_s']['K0.2GPa']:.0f}–{s['sound_speed_m_s']['K1.5GPa']:.0f} m/s)",
            ],
        },
    ]

    return {
        "title_slide": {
            "title": "롤러 홈 오일 공간의 압축 효과 검토",
            "title_ko": "베인 플런저 펌핑 유량과 오일 공간 압력",
            "authors": [{"name": "송명준", "speaker": True}],
            "affiliations": ["한국과학기술원 기계공학과"],
            "event": "KAIST 산학연구",
            "date": "Nov 3, 2026",
        },
        "slides": slides,
        "appendix": appendix,
    }


def main(argv: list[str]) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--builder", default=str(DEFAULT_BUILDER))
    ap.add_argument("--pandoc", help="folder holding pandoc.exe, prepended to PATH")
    args = ap.parse_args(argv)
    OUT.mkdir(parents=True, exist_ok=True)
    spec_path = OUT / "oil_pocket_compression_check_spec.json"
    spec_path.write_text(json.dumps(spec(), ensure_ascii=False, indent=1), encoding="utf-8")
    env = dict(os.environ)
    if args.pandoc:
        env["PATH"] = args.pandoc + os.pathsep + env.get("PATH", "")
    out = OUT / "oil_pocket_compression_check.pptx"
    cmd = [
        sys.executable,
        str(Path(args.builder) / "build_deck.py"),
        str(spec_path),
        str(out),
        "--template",
        str(TEMPLATE),
    ]
    return subprocess.run(cmd, env=env).returncode


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
