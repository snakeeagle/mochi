"""Write results/bush6_contact/report.md (spec 7.3) from the result files. Korean, verdict first.

    PYTHONPATH=src python scripts/bush6_report.py
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

import bush6_compare as C  # noqa: E402

from mochi.common import preflight  # noqa: E402

OUT = C.OUT
FACE = {"in_curved": "흡입 곡면", "in_flat": "흡입 평면", "out_curved": "토출 곡면", "out_flat": "토출 평면"}
LAB = {"9dof": "현재 9 자유도", "M0-A": "M0-A", "M1-A": "M1-A", "M1-B": "M1-B", "M2-B": "M2-B"}


def pct(x):
    return "–" if x is None or not np.isfinite(x) else f"{100 * x:.0f} %"


def dth(x):
    return "대응 전환 없음" if not np.isfinite(x) else f"{x:.1f}°"


def main() -> int:
    preflight.guard_results([OUT], label="bush6_report")
    S = json.loads((OUT / "summary.json").read_text(encoding="utf-8"))
    V = S.get("validation") or {}
    E = json.loads((OUT / "pc2" / "exp_rank.json").read_text(encoding="utf-8"))
    L = []
    w = L.append
    w("# 막 없는 6 자유도 부시 접촉 모델: 결과 보고서")
    w("")
    w("`docs/BUSH_6DOF_CONTACT_MODEL_SPEC.md` (v1.4) 실행 결과. 코드 `src/mochi/gt7/bush_contact6.py`, "
      "스크립트 `scripts/bush6_*.py`, 3600 rpm, 도면 형상($\\delta = 0$). 2026-11-23.")
    w("")
    w("**사용자 확인 사항.** (1) 실험 자료 이름 `PC2_60Hz_stable_ws_flate_plate`는 "
      "`results/chamfer_profile/PC2_60Hz_stable_ws_flat_plate`로 찾았다. `flat_plate`는 그 폴더의 생성 스크립트 "
      "(`scripts/ws_flatplate_case.py`)가 말하는 평면 기준(flat-datum) 현미경 모따기 폭 $w(s)$ 재구성으로 읽었다. 맞는지 확인 바란다. "
      "(2) 검증 V5는 기준을 넘었다(5.1절). 사용자 결정(2026-11-22)에 따라 표시하고 진행했다.")
    w("")
    # 1 verdict
    w("## 1. 판정 (6.2절 문턱, 결과를 보고 바꾸지 않음)")
    w("")
    w("| 조건 | 모델 | " + " | ".join(FACE.values()) + " | 종합 |")
    w("|---|---|" + "---|" * 5)
    for key in C.B.CONDITION_KEYS:
        for m in ("M0-A", "M1-A", "M1-B", "M2-B"):
            v = S[key]["verdicts"].get(m)
            if not v:
                continue
            f = S[key]["faces"][m]
            cells = [f"{v[x]} ({pct(f[x]['agreement'])}, {dth(f[x]['transition_diff_deg'])})" for x in FACE]
            w(f"| {C.COND_KO[key]} | {m} | " + " | ".join(cells) + f" | **{v['overall']}** |")
    w("")
    w("괄호: 현재 9 자유도 모델과의 배치 분류 일치율, 전환 크랭크각 차. 전환 크랭크각 차는 9 자유도의 각 전환에서 "
      "같은 종류(이전 → 이후 분류)의 가장 가까운 모델 전환까지의 거리 중 최대다. 같은 종류가 없으면 '대응 전환 없음'(∞)으로 적었다. "
      "9 자유도의 seal-over 부근 짧은 `off`(막 압력이 선형 가스 분포보다 낮아지는 프레임)는 막 없는 모델에 대응이 없어 이 값을 거의 모든 면에서 ∞로 만든다.")
    w("")
    w("**기울기 재현** (상관계수 $\\ge 0.9$, RMS 차 $\\le$ 9 자유도 범위의 20 %):")
    w("")
    w("| 조건 | 모델 | $\\varphi_s$ 상관 / RMS (mrad) | $\\varphi_d$ 상관 / RMS (mrad) | 9 자유도 범위 $\\varphi_s$ / $\\varphi_d$ (mrad) |")
    w("|---|---|---|---|---|")
    for key in C.B.CONDITION_KEYS:
        for m, t in S[key]["tilt"].items():
            w(f"| {C.COND_KO[key]} | {m} | {t['phi_s']['corr']:.2f} / {t['phi_s']['rms_mrad']:.3f} | "
              f"{t['phi_d']['corr']:.2f} / {t['phi_d']['rms_mrad']:.3f} | {t['phi_s']['range_9dof_mrad']:.4f} / {t['phi_d']['range_9dof_mrad']:.4f} |")
    w("")
    w("**하중 재현** (면별 회전 평균 법선 합력 차 $\\le$ 15 %). 9 자유도의 '법선 합력'은 막 압력 + 돌기 압력에서 이 모델이 대신 넣는 "
      "선형 가스 분포를 뺀 값의 적분이다. 같은 양끼리 비교하기 위해서다.")
    w("")
    w("| 조건 | 모델 | " + " | ".join(FACE.values()) + " |")
    w("|---|---|" + "---|" * 4)
    for key in C.B.CONDITION_KEYS:
        for m in ("M0-A", "M1-A", "M1-B", "M2-B"):
            f = S[key]["faces"].get(m)
            if not f:
                continue
            w(f"| {C.COND_KO[key]} | {m} | " + " | ".join(
                f"{f[x]['mean_N_model']:.0f} / {f[x]['mean_N_9dof']:.0f} N ({100 * f[x]['load_diff_rel']:.0f} %)" for x in FACE) + " |")
    w("")
    # 2 three effects
    w("## 2. 세 가지 차이의 분리")
    w("")
    w("| 조건 | 차이 | " + " | ".join(f"{v} 배치 일치" for v in FACE.values()) + " | $\\varphi_s$, $\\varphi_d$ RMS 차 (mrad) | $M_B$ RMS 차 (N·m) |")
    w("|---|---|" + "---|" * 6)
    names = {"roller_moment_path(M0-M1)": "롤러 모멘트 경로 (M0-A – M1-A)",
             "roller_simplification(M1-M2)": "롤러 단순화 (M1-B – M2-B)",
             "film_removal(M2-9dof)": "막 제거 (M2-B – 9 자유도)"}
    for key in C.B.CONDITION_KEYS:
        for k, v in S[key]["effects"].items():
            w(f"| {C.COND_KO[key]} | {names[k]} | " + " | ".join(pct(v[x]['class_agreement']) for x in FACE)
              + f" | {v['phi_in_mrad_rms_diff']:.3f}, {v['phi_out_mrad_rms_diff']:.3f} | {v['MB_rms_diff']:.2f} |")
    w("")
    w("- **막 제거 효과**는 토출 조각에 몰린다. 롤러 운동을 9 자유도와 맞춘 M2-B에서도 토출 평면은 9 자유도가 `face`(평면 중앙에 하중)인 "
      "구간 대부분에서 `mouth`(챔버 쪽 모서리)로 실린다. 9 자유도의 조각 기울기 범위는 0.01 mrad 수준이다. 막 압력 분포가 조각을 베인에 반듯하게 "
      "붙여 둔다는 뜻이다. 막이 없으면 접촉은 가스 모멘트와 마찰 모멘트를 평면 끝으로 받으며 조각이 0.1–1 mrad 기운다.")
    w("- **롤러 모멘트 경로**를 빼면(M0) 흡입 조각의 배치가 거의 맞지 않는다. 롤러 자세를 풀어야 한다는 1.2절의 예상과 맞다.")
    w("")
    # 3 sensitivity
    w("## 3. 민감도 (M1-B 기준, 한 번에 하나)")
    w("")
    w("| 케이스 | SEER A 판정 | 제품압력 판정 | 판정 뒤집힘 | 최소 일치율 (SEER A / 제품압력) |")
    w("|---|---|---|---|---|")
    for cid in ["M1-B"] + list(C.B.SENSITIVITY):
        r = [S[k].get("sensitivity", {}).get(cid) for k in C.B.CONDITION_KEYS]
        flips = [C.COND_KO[k] for k, x in zip(C.B.CONDITION_KEYS, r, strict=True) if x and x["flips_verdict"]]
        w(f"| `{cid}` | " + " | ".join(x["overall"] if x else "미실행" for x in r) + f" | {', '.join(flips) or '–'} | "
          + " / ".join(pct(x["min_agreement"]) if x else "–" for x in r) + " |")
    w("")
    missing = [cid for cid in C.B.SENSITIVITY for k in C.B.CONDITION_KEYS if not S[k].get("sensitivity", {}).get(cid)]
    if missing:
        w("'미실행' 케이스는 계산 중 시스템 메모리 부족으로 배치가 멈춰서 끝나지 않았다.")
    else:
        flipped = [cid for cid in C.B.SENSITIVITY for k in C.B.CONDITION_KEYS if S[k]["sensitivity"][cid]["flips_verdict"]]
        mins = {(cid, k): S[k]["sensitivity"][cid]["min_agreement"] for cid in C.B.SENSITIVITY for k in C.B.CONDITION_KEYS}
        (hi_cid, hi_k), hi = max(mins.items(), key=lambda t: t[1])
        w(f"- 22개 케이스 모두 계산했다. 판정이 뒤집힌 케이스는 {'없다' if not flipped else ', '.join(flipped)}. "
          f"최소 일치율이 가장 크게 움직인 것은 접촉 감쇠 $\\chi$다(최대 {pct(hi)}: `{hi_cid}`, {C.COND_KO[hi_k]}). "
          "그래도 70 % 문턱 아래라, '쓸 수 없음' 판정은 매개변수 선택 때문이 아니다. 마찰 계수, 접촉 법칙(Winkler), 절점 수는 최소 일치율을 거의 바꾸지 않는다.")
    w("- 제품압력의 $\\chi$ = 30, $\\mu_b$, $\\mu_j$ = 0, 3+2 점 케이스는 메모리 수정 전 코드로 돌았다. 물리식은 같고 `events.csv`의 접근 속도만 "
      "짧은 차분(이후: 절점 $\\dot h$)으로 구했다.")
    w("")
    # 4 experiment
    w("## 4. 실험 간극과의 비교 (제품압력, 6.4절)")
    w("")
    w(f"자료: `{Path(E['source']).relative_to(ROOT).as_posix() if Path(E['source']).is_relative_to(ROOT) else E['source']}`. "
      "331 프레임, 위상 nominal, 5° 구간 ±2.5° 중앙값.")
    w("")
    w("| 면 | " + " | ".join(LAB[m] for m in C.MODELS) + " | 1위 |")
    w("|---|" + "---|" * (len(C.MODELS) + 1))
    for f in C.FACES:
        fr = E["faces"][f]
        first = fr["rank"]["first"]
        tag = LAB[first] + (f" (구별 불가; $r_\\mathrm{{min}}$ 높은 쪽 {LAB[fr['rank']['higher_r_min_of_top2']]})" if fr["rank"]["tie"] else "")
        w(f"| {FACE[f]} | " + " | ".join(f"{fr['metrics'][m]['E_var_um']:.1f} / {fr['metrics'][m]['r_min']:.2f}" for m in C.MODELS) + f" | {tag} |")
    w("")
    w("칸: $E_\\mathrm{var}$ (µm) / $r_\\mathrm{min}$. 종합 순위(면별 순위 평균): " + " > ".join(LAB[m] for m in E["overall_order"]) + ".")
    w("")
    w(f"- 위상 민감도: {E['phase_verdict']}. 모델마다 $E_\\mathrm{{var}}$가 최소가 되는 이동량은 대부분 +11°~+15°(범위 끝)다. "
      "nominal 위상이 실제보다 늦게 잡혔을 가능성을 시사한다(2700 rpm에서 평균 −12°였던 것과 같은 크기).")
    w("- 1위와 2위의 $E_\\mathrm{var}$ 차는 네 면 모두 1 px(17.9 µm)보다 작다. **실험으로는 모델을 구별할 수 없다.** 모델 사이 $E_\\mathrm{var}$ 차는 "
      "수 µm인데 $E_\\mathrm{var}$ 자체는 11–57 µm다. 측정 잡음과 실제 형상(실험) 대 도면 형상(모델) 차이가 지배한다.")
    w("- 보조 지표 $r_\\mathrm{min}$에서는 9 자유도만 평면 두 면에서 실험과 양의 상관을 보인다.")
    others = E.get("other_sources", {})
    if others:
        w("- field kit 결과(바깥 17.889 / 안쪽 17.871 µm/px) 종합 순위: " + "; ".join(
            f"{k}: " + " > ".join(LAB[m] for m in v["overall_order"]) for k, v in others.items()) + ".")
    w("- 수준 민감도(면마다 상수 하나를 빼 $E_\\mathrm{abs}$ 최소): " + ", ".join(
        f"{FACE[f]} 상수 {E['faces'][f]['metrics']['9dof']['level_c_um']:.0f} µm(9 자유도 기준), 1위 같음 {'예' if E['faces'][f]['leveled_same_first'] else '아니오'}" for f in C.FACES) + ".")
    w("")
    # 5 limits & validation
    w("## 5. 한계와 검증")
    w("")
    w("### 5.1 검증 (5절)")
    w("")
    w("| 검증 | 결과 | 판정 |")
    w("|---|---|---|")
    rows = [
        ("V1 닫힌 윤곽", lambda r: f"$|F|$ {r['max_force_n']:.1e} N, $|M|$ {r['max_moment_nm']:.1e} N·m"),
        ("V2 거울 대칭 ($\\mu_b = 0$)", lambda r: f"위치 {r['max_position_um']:.1e} µm, 각도 {r['max_angle_mrad']:.1e} mrad"),
        ("V3 접촉 합 대조", lambda r: f"상대 오차 {r['max_relative_error']:.1e}"),
        ("V4 단일 절점 충돌", lambda r: f"$\\chi$ = 300 s/m에서 $c_e$ = {r['c_e_at_300']:.3f} (0.7–0.9 안, $\\chi$ 유지)"),
        ("V5 저속 극한", lambda r: f"최대 {r['max_position_diff_um']:.1f} µm / {r['max_angle_diff_mrad']:.2f} mrad, 중앙값 {r['median_position_diff_um']:.3f} µm; 초과 각도 {', '.join(f'{x:.0f}°' for x in r['frames_over_threshold_deg'])}"),
        ("V5 대조 ($\\mu_b = 0$)", lambda r: f"최대 {r['max_position_diff_um']:.1f} µm / {r['max_angle_diff_mrad']:.2f} mrad; 초과 각도 {', '.join(f'{x:.0f}°' for x in r['frames_over_threshold_deg'])}"),
        ("V6 롤러 평형 (제품압력 / SEER A)", None),
        ("V7 기준 간극", lambda r: f"간극 차 {r['max_gap_diff_m']:.1e} m, 9 자유도 초기값과 차 {r['max_state0_diff_m']:.1e} m; $c_c$ = {r['c_c_um']:.1f} µm, $c_f$ = {r['c_f_um']:.1f} µm"),
        ("V8 실험 좌표", lambda r: "중앙값 차 " + ", ".join(f"{r[f]['median_abs_diff_um']:.1e}" for f in C.FACES) + " µm; s·β 부호 +, 크랭크각 원점 0°"),
    ]
    keys = ["V1", "V2", "V3", "V4", "V5", "V5_friction_free_control", None, "V7", "V8"]
    for (label, fn), k in zip(rows, keys, strict=True):
        if k is None:
            a, b = V.get("V6_pc2", {}), V.get("V6_seer_a", {})
            res = f"{a.get('max_rotor_residual_nm', float('nan')):.1e} / {b.get('max_rotor_residual_nm', float('nan')):.1e} N·m (`ok` 프레임)"
            ok = a.get("pass") and b.get("pass")
        else:
            r = V.get(k, {})
            res = fn(r) if r else "–"
            ok = r.get("pass")
        w(f"| {label} | {res} | {'통과' if ok else '**실패**'} |")
    w("")
    w("**V5 실패의 원인.** 마찰을 끈 대조에서는 seal-over 구간(350–15°)만 남는다. 이 구간은 가스 하중이 격자 연결(bridge)로 바뀌고 조각 하중이 수 N까지 "
      "떨어진다. 그래서 준정적 위치가 거의 정해지지 않고 동역학 해는 그것을 따라가지 못한다. 마찰이 있으면 활주 방향이 바뀌는 구간(90–105°, 180°, 275°)이 더해진다. "
      "준정적 풀이는 마찰 방향을 정해진 속도에서 가져오므로 Coulomb 마찰의 고착·반전을 풀지 못한다. 그 밖의 각도는 중앙값 0.01 µm로 일치한다. "
      "**이 구간의 (A)–(B) 차이는 해석하지 않는다.**")
    w("")
    w("### 5.2 그 밖의 확인")
    w("")
    for key in C.B.CONDITION_KEYS:
        m = S[key]["meta"]
        a = m.get("M1-A", {})
        w(f"- {C.COND_KO[key]}: (A) `floating` 비율 M0-A {pct(m.get('M0-A', {}).get('floating_fraction'))}, "
          f"M1-A {pct(a.get('floating_fraction'))}; 마찰 방향 1·2회차 차 M1-A 최대 {a.get('pass_difference', {}).get('position_um_max', float('nan')):.1f} µm / "
          f"{a.get('pass_difference', {}).get('angle_mrad_max', float('nan')):.2f} mrad (V5와 같은 구간); "
          f"G–T 상한(5 GPa) 도달 프레임 M1-B {m.get('M1-B', {}).get('capped_frames')}, M2-B {m.get('M2-B', {}).get('capped_frames')}; "
          f"(B) 주기성: M1-B {m.get('M1-B', {}).get('revolutions')} 바퀴 {'주기' if m.get('M1-B', {}).get('periodic') else '비주기'}, "
          f"M2-B {m.get('M2-B', {}).get('revolutions')} 바퀴 {'주기' if m.get('M2-B', {}).get('periodic') else '비주기'}.")
    w("- 계산 시간(초): " + "; ".join(f"{C.COND_KO[k]} " + ", ".join(f"{c} {v:.0f}" for c, v in S[k]["runtime_s"].items() if v) for k in C.B.CONDITION_KEYS) + ".")
    w("- **저널 마찰 부호**: 핀은 반시계 $+$ 기준 $-\\omega$, 보어는 $\\dot\\varphi$로 돌아 $\\dot\\varphi + \\omega > 0$이다. 따라서 $M_j$는 항상 시계 방향이고, "
      "9 자유도 `m_fric`의 고정 부호와 같다.")
    w("- **9 자유도 시일 마찰 부호 (발견, 2026-11-23 수정)**: 이 보고서의 9 자유도 결과는 접선 마찰을 $+\\mu N_c\\,\\mathrm{sgn}(v)\\hat t$로 둔 수정 전 코드로 계산했다. "
      "$v$가 $\\hat t = \\hat z\\times\\hat u$ 방향의 롤러 표면 속도이므로 미끄럼을 돕는 방향이다. 이 모델은 명세대로 반대 부호를 쓴다. "
      "사용자 요청으로 9 자유도 코드를 고친 뒤 다시 계산해 보니, 3600 rpm에서는 9 자유도의 시일 하중 자체가 작아(SEER A 평균 14.7 N, 제품압력 평균 0.18 N) "
      "$\\delta\\varphi_r$ 변화 ≤ 0.009 mrad, 네 면의 접촉 분류 일치 ≥ 99.3 %였다(`results/seal_sign_fix/`, `PHYSICS.md` 4.14절). "
      "이 보고서의 9 자유도 결과는 그 수정 뒤의 코드로 다시 계산한 것이다.")
    w("- **시일 법선력 (2026-11-26 사용자 결정)**: 이 모델의 시일 법선력 $N_c$(슬라이드의 $F_\\mathrm{seal}$)는 0이다. "
      "$O_b = O_c$이면 $N_c$는 정역학적으로 부정정이고, 원심력 $m_r\\omega^2 e$ = 172.5 N은 크랭크 핀이 받는다(저널 반력 $F_j$). "
      "롤링 피스톤 문헌의 표준 가정이다(Yanagisawa et al., Purdue ICEC, 1982; Kim et al., Int. J. Refrig., 2025). "
      "그 전에는 $N_c = m_r\\omega^2 e$(176 N)로 닫았다. 상한 민감도는 `M1-A_Nc_upper`(172.5 N)이다.")
    w("- **롤러 홈 원호 가스압 (2026-11-26 수정)**: 롤러 가스 하중의 홈 원호를 젖은 랜드(선형 크랭크 쪽 → 챔버), 홈 바닥(크랭크 쪽 압력), "
      "챔버 쪽(그 조각의 챔버압)으로 나눠 준다. 9 자유도는 랜드를 막 반력으로만 받는다. 전후 비교는 `results/groove_gas_fix/report.md`.")
    w("- 명세 2.4절의 평면 간극 식은 $-w\\gamma_k$이고 코드는 $+w\\gamma_k$다($s$가 젖은 평면 중심 기준이라). 코드를 따랐다.")
    w("- 시일 마찰 부호 함수는 1 mm/s로 정칙화했다(평면 마찰과 같은 값).")
    w("")
    w("### 5.3 알려진 한계 (8절)")
    w("")
    for t in [
        "막 하중 지지가 없다. `floating` 프레임과 (B)의 이탈 구간은 실제로는 막이 받는 구간일 수 있다.",
        "감쇠는 접촉 감쇠 $\\chi$ 하나다. 압착 감쇠를 넣지 않아 감쇠가 3–4 자릿수 작다. 전환 때의 떨림 진폭과 횟수는 과장될 수 있고 $\\chi$에 따라 달라진다. 정량값으로 쓰지 않는다.",
        "M0, M1은 저널 유격(11 µm)을 무시한다. M2는 9 자유도의 $\\mathbf e_c(\\theta)$를 재생해 이 효과를 넣는다.",
        "시일 법선력 $N_c$는 0으로 두었다(부정정, 원심력은 크랭크 핀). 상한 $m_r\\omega^2 e$의 영향은 `M1-A_Nc_upper`로 본다.",
        "접촉이 기체 압력 분포를 바꾸지 않는다고 가정했다. 곡면이 닫힌 구간에서도 랜드 압력은 선형 분포다.",
        "도면 형상($\\delta = 0$)만 다룬다. 실험은 실제 부시 윤곽이다.",
        "**M0–M2의 접촉 중 간극은 G–T 거칠기 접촉이 정하는 값이며 막 두께가 아니다.** 간극 비교는 부호와 경향만 본다.",
    ]:
        w(f"- {t}")
    w("")
    w("## 6. 파일")
    w("")
    w("- `<조건>/<케이스>/orbit.csv|.dat`(0.5°), `nodes_<θ>.csv`, `events.csv`, `meta.json`, `state.npz`")
    w("- `<조건>/9dof/reference.npz`: 9 자유도 δ = 0 궤도를 film probe로 다시 돌린 장(캐시와 차 0)")
    w("- `<조건>/gap_field.npz`, `<조건>/gif/`, `<조건>/stills/`, `pc2/exp_compare.csv`, `pc2/exp_rank.json`")
    w("- `compare_9dof.csv`, `summary.json`, `validation.json`; 그림 `figures/<주제>/`(PNG + `.dat`)")
    (OUT / "report.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("wrote", OUT / "report.md")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
