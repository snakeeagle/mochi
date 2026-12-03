# R22 시험기 조건 — 시뮬레이션 폴더 안내와 필요한 정보

작성 2026-10-20, 조건 갱신 2026-10-21. 이 폴더(`mochi_R22`, 2026-11-04 에 `mochi-r22` 와 `mochi-r22-clearance` 를 합침)는 `mochi-main` 의 작업 트리
(브랜치 `stage5-dynamics-and-contact`, 커밋 `679f7a9` + 커밋되지 않은 변경 포함)를 그대로 복사한 뒤,
시험기 조건만 R22 로 바꾼 것이다. `results/`, `docs/decks/`, `.git`, `.venv` 는 복사하지 않았다
(기존 결과는 R410A 조건이라 섞이면 안 됨).

## 1. 바뀐 조건

시험 조건의 압력은 kgf/cm²A 로 주어진다. 단위 뒤의 A 는 절대압(absolute), G 는 게이지압(gauge) 표기이다.
환산은 $1\ \mathrm{kgf/cm^2} = 98\,066.5\ \mathrm{Pa}$. 코드의 압력은 모두 절대압이다.

| 항목 | 기존 (R410A) | R22 시험기 | 출처 |
|---|---|---|---|
| 냉매 | R410A | **R22** | 사용자 2026-10-20 |
| 흡입 포트 압력 $p_\mathrm{suc}$ | 0.82 MPa | **6.3 kgf/cm²A = 0.618 MPa** | 사용자 2026-10-21 |
| 토출 포트 압력 $p_\mathrm{dis}$ | 3.24 MPa | **15.2 kgf/cm²A = 1.491 MPa** | 사용자 2026-10-21 |
| 크랭크 쪽(크랭크실) 압력 $p_\mathrm{rec}$ | 4.0 MPa (외부 계통) | **16 kgf/cm²A = 1.569 MPa** (코드 값) → 정정: **16 kgf/cm²G = 17.033 kgf/cm²A = 1.6704 MPa**, 아직 미적용 (§9.1) | 사용자 2026-10-20, 절대압 확인 2026-10-21, **게이지압으로 정정 2026-10-23** |
| 증발 포화온도 $T_\mathrm{sat}(p_\mathrm{suc})$ | 0.85 °C | 6.81 °C | CoolProp HEOS |
| 응축 포화온도 $T_\mathrm{sat}(p_\mathrm{dis})$ | 52.5 °C | 38.8 °C | CoolProp HEOS |
| 압력비 $\Pi = p_\mathrm{dis}/p_\mathrm{suc}$ | 3.95 | 2.41 | 계산 |
| 압력차 $p_\mathrm{dis} - p_\mathrm{suc}$ | 2.42 MPa | 0.873 MPa (기존의 0.36 배) | 계산 |
| $p_\mathrm{rec} - p_\mathrm{dis}$ | +0.76 MPa | +0.078 MPa (크랭크 쪽이 토출보다 5 % 높음) | 계산 |
| 폴리트로픽 지수 $n$ ($pV^n = \mathrm{const}$) | 1.07 | **1.10** | CoolProp HEOS, 아래 §2 |

이전 R22 조건 (2026-10-20, 폐기): 흡입 0.68 MPa, 토출 1.67 MPa. 이때는 크랭크 쪽이 토출보다 낮았다.

### 1.1 시험 조건표의 출처 (`docs/references/test_condition.png`, 2026-10-21)

현재 압력은 효율 조건 SEER A (Seasonal Energy Efficiency Ratio, 계절 에너지 효율 시험 조건 A) 이다.
표에 적힌 증발 9.1 °C, 응축 43.7 °C 는 **제품 냉매 R290 의 포화온도**이고, 6.3 / 15.2 kgf/cm²A 는 그 R290 포화압력이다
(CoolProp: R290 9.1 °C → 6.33, 43.7 °C → 15.19 kgf/cm²A). 시험기는 R22 로 **같은 압력(압력비 2.4)** 을 맞춘다고
되어 있으므로 모델은 압력을 그대로 쓴다. R22 로는 이 압력의 포화온도가 6.8 / 38.8 °C 이다.
같은 온도를 R22 로 맞추면 6.76 / 17.10 kgf/cm²A (압력비 2.53) 가 되어 표와 맞지 않는다.

두 온도 모두 포화온도라 흡입·토출 가스 온도가 아니다. 흡입 가스 온도는 포화온도 + 과열도, 토출 가스 온도는 압축 후 온도로 따로 정해진다.

추후 사용 예정: 20 % 부하 복합 마진 조건 (표의 압력도 R290 포화압력과 일치).

| 저압 / 고압 [kgf/cm²A] | 압력비 | R290 포화온도 (표) | R22 포화온도 (같은 압력) | 크랭크 쪽 압력 16 kgf/cm²A 와 고압 |
|---|---|---|---|---|
| 1.4 / 16.5 | 11.8 | −35 / 48 °C | −34.1 / 42.2 °C | 고압이 0.5 높음 |
| 3.0 / 29.0 | 9.7 | −15 / 75 °C | −15.2 / 67.5 °C | 고압이 13 높음 |
| 7.5 / 29.0 | 3.9 | 15 / 75 °C | 12.6 / 67.5 °C | 고압이 13 높음 |

이 조건들은 크랭크 쪽 압력이 고압보다 낮다. 이 조건의 크랭크 쪽 압력은 따로 받아야 한다.

섬프 온도 주의: 오일 명세의 섬프 70–80 °C 는 포화토출 43.7 °C + 25–35 K 에서 나온 값이다. R22 포화토출 38.8 °C 를 기준으로 하면
64–74 °C (중앙 69 °C, $\mu$ = 11.35 mPa·s, 현재 75 °C 값보다 19 % 높음) 이다. 섬프 온도는 실측 전까지 75 °C 를 유지한다 (§8).

## 2. 폴리트로픽 지수 $n$ 의 근거

기존 값과 같은 방법으로 구했다. 흡입 상태(포화증기 또는 과열 10 K)에서 등엔트로피로 $p_\mathrm{dis}$ 까지
압축했을 때 밀도 $\rho$ 로부터

$$n = \frac{\ln(p_\mathrm{dis}/p_\mathrm{suc})}{\ln(\rho_2/\rho_1)}$$

| 냉매 / 조건 | 과열도 | $n$ | $\rho_1$ (kg/m³) | $\rho_2$ (kg/m³) | 등엔트로피 토출온도 |
|---|---|---|---|---|---|
| R410A 0.82 → 3.24 MPa (검산) | 0 K / 10 K | 1.064 / 1.075 | 31.4 / 29.4 | 114.3 / 105.5 | 74.1 / 84.1 °C |
| R22 0.618 → 1.491 MPa | 0 K / 10 K | 1.100 / 1.105 | 26.2 / 24.8 | 58.3 / 55.1 | 52.9 / 62.9 °C |

같은 계산으로 R410A 의 기존 값 1.064–1.075 → 1.07 이 그대로 나오므로, R22 는 1.10 으로 두었다.
흡입 과열도가 정해지면 다시 확인할 것.

## 3. 코드에서 바꾼 곳

| 파일 | 변경 |
|---|---|
| `src/mochi/common/chamber.py` | `KGF_PER_CM2_PA = 98066.5`, `SUCTION_PORT_PRESSURE_PA = 6.3 * KGF_PER_CM2_PA`, `DISCHARGE_PORT_PRESSURE_PA = 15.2 * KGF_PER_CM2_PA`, `DEFAULT_POLYTROPIC_EXPONENT = 1.10` |
| `src/mochi/common/chamber.py` | `RECESS_PRESSURE_PA = 16.0 * KGF_PER_CM2_PA`, 확인 함수 `require_recess_pressure` 추가 |
| `src/mochi/film9/dynamics.py`, `src/mochi/common/films.py` | 크랭크 쪽 압력을 쓰는 해석 함수 입구에서 `require_recess_pressure` 호출 — NaN 이나 0 이하 값이면 `ValueError` 로 멈춤 |
| `tests/test_chambers.py` | 조건 상수 검사를 R22 값으로 |
| `docs/notation.md` | $p_\mathrm{suc}$, $p_\mathrm{dis}$, $p_\mathrm{rec}$, $n$ 값 |

다른 크랭크 쪽 압력으로 비교해 보려면 상수는 그대로 두고 해석 함수에 값을 직접 넘긴다.

```bash
cd C:/Users/user/Desktop/mochi_R22
PYTHONPATH=src ../mochi-main/.venv/Scripts/python -c "
from mochi.common.geometry import RotaryGeometry
from mochi.film9.dynamics import integrate_rotor_bush_orbit
orbit = integrate_rotor_bush_orbit(RotaryGeometry.default(), recess_pressure_pa=1.491e6)  # 비교용: p_rec = p_dis
"
```

(`PYTHONPATH=src` 를 반드시 붙인다. 없으면 `.venv` 에 editable 로 설치된 `mochi-main/src` 의 R410A 코드가 import 된다.)

복사본에서 아직 R410A 값에 묶여 있는 것:

- `PHYSICS.md`, `docs/HANDOFF.md` 등 본문의 R410A 서술과 수치 (조건이 확정되면 같이 고친다).
- `field_kit/lib/` — 영상 후처리 키트가 비교하는 모델 궤도는 R410A 1800 rpm 결과
  (`results/cache/speed_sweep/orbit_1800rpm.npz`) 이다. R22 궤도를 다시 계산한 뒤 `scripts/build_field_kit.py` 로 다시 만들어야 한다.
- 압력 수치를 직접 적어 둔 테스트·스크립트 (§6 의 테스트 결과 참고).

## 4. 새로 필요한 정보

### A. 반드시 필요

| 항목 | 왜 필요한가 | 비고 |
|---|---|---|
| 윤활유 | 점성 $\mu$ 와 압력-점도 계수 $\alpha$ | **반영함 (§8)**: ISO VG 32 polyol ester oil 중앙값. 남은 것: 실제 오일 RB32G 물성, R22 적용 승인 여부, $\alpha$ (지금 15 GPa⁻¹ 유지) |
| **운전 오일 온도** | $\mu$ 는 온도에 지수적으로 민감 | 섬프 70–80 °C 잠정, 75 °C 사용 (§8). 실측 필요 |
| 회전수 | $\omega$ | **반영함 (§8)**: 2700 / 3600 / 4800 rpm |
| 크랭크 쪽 압력의 성격 | 두 부시 조각의 곡면·평면 유막 경계조건이자 조각을 감싼 기준압 | 값은 확정. 남은 것: 크랭크실이 어디에 연결되는지, 크랭크각에 따라 변하는지 (지금은 상수) |

### B. 확인 필요 (기존 가정을 그대로 쓸지)

| 항목 | 현재 값 | 확인할 내용 |
|---|---|---|
| 흡입 과열도 / 흡입 온도 | 포화~10 K (n 범위) | $n$ 과 흡입 밀도 $\rho_\mathrm{suc}$ (R22 포화 26.2 kg/m³) |
| 토출 밸브 개방 압력 상승 | $p_\mathrm{dis}$ 의 5 % (`DISCHARGE_VALVE_RISE_FRACTION`) → 1.565 MPa | 압력차가 작아져 같은 비율이 맞는지. 개방 압력이 크랭크 쪽 압력 1.569 MPa 와 거의 같아진다 |
| 냉매 용해에 따른 점도 저하 | 무시 (순수 오일) | R22–오일 용해도 자료, 또는 점도 스윕 범위 |
| 캐비테이션 floor $p_\mathrm{cav}$ | 0 MPa (하한) | 그대로 하한으로 둘지. 물리적 값은 오일/R22 혼합물의 포화압 |
| 시험기 하드웨어 | 기존 도면 (Ø77 / Ø68, $e = 4.5$ mm, 부시·홈 치수, 간극) | 냉매만 바뀌고 압축기·부시·간극이 같은지 |
| 재질 밀도, 마찰계수, 표면 거칠기 | 7200 / 7850 kg/m³, 0.10, 0.53 µm | 같은 부품이면 그대로 |

### C. 결과 해석에 영향 (알아두기)

- 가스 하중의 원인인 압력차가 R410A 의 0.36 배로 준다.
- **크랭크 쪽과 챔버 압력의 대소 관계는 R410A 와 같은 양상이다.** $p_\mathrm{rec} = 1.569$ MPa 는 토출 구간 압력 1.491 MPa 보다 높다.
  압축실 압력 $p_c(\theta)$ 가 크랭크 쪽보다 높은 구간은 $\theta = 348.9°$–$360°$ (사이클의 3.1 %) 뿐이다.
  이 구간은 토출이 닫힌 뒤 갇힌 체적이 더 압축되는 곳으로, 모델상 최대 4.76 MPa 이다 (R410A 는 약 349°–360°, 최대 10.0 MPa).
  그 밖의 크랭크각에서는 OUT 조각 유막의 Poiseuille 유동이 크랭크 쪽에서 챔버 쪽으로 한 방향이다.
  흡입실 쪽(IN 조각)은 늘 $p_s = 0.618$ MPa $< p_\mathrm{rec}$ 이다.
- 다만 크랭크 쪽과 토출의 차이가 0.078 MPa 로 작다 (R410A 는 0.76 MPa). 토출 구간 동안 OUT 조각 양끝의 압력차가 거의 없다.
- 갇힌 체적 압력은 원본 모델의 동작을 그대로 가져온 것이다.
- 영상 후처리 키트의 모델 비교값(`clearance_4`)은 R22 궤도로 키트를 다시 만들기 전까지 R410A 기준이다.

## 5. 다음 단계 (정보가 들어오면)

1. 오일 종류·온도로 $\mu$, $\alpha$ 를 정한다 (`src/mochi/common/films.py`, `src/mochi/common/contact.py`).
2. 기준 궤도를 다시 계산해 `results/` 를 R22 로 새로 만든다 (`scripts/run_production_orbit.py`). 숫자는 Tecplot `.dat` 로 내보낸다.
3. 필요하면 `scripts/build_field_kit.py` 로 영상 후처리 키트를 R22 궤도로 다시 만든다.
4. `PHYSICS.md`, `docs/HANDOFF.md` 의 조건 서술을 R22 로 고친다.

## 6. 결과와 테스트 상태 (6.3 / 15.2 / 16 kgf/cm²A, 2026-10-21)

### 6.1 돌기 접촉 — 접촉은 여전히 일어난다

`scripts/measure_load_sharing.py` (production 설정: 4 회전, 180 샘플, 접촉 켬) 로 하중을 유막과 돌기 접촉으로 나눴다.
막 두께 비 $\Lambda = h/\sigma$ 는 참 간극 $h$ 를 합성 거칠기 $\sigma = 0.53$ µm 로 나눈 값으로,
$\Lambda < 1$ 경계 윤활, 1–3 혼합 윤활, $> 3$ 완전 유막이다. 돌기 몫은 $F_\mathrm{asp}/(F_\mathrm{film}+F_\mathrm{asp})$.

| 유막 | R410A: $\Lambda$ 중앙값 / 돌기 몫 | R22: $\Lambda$ 중앙값 / 돌기 몫 | R22 에서 $\Lambda<1$ 인 크랭크각 | R22 유막 하중 (사이클 평균) |
|---|---|---|---|---|
| 곡면 IN | 1.44 / 25.0 % | 3.67 / 10.8 % | 0 % (최소 1.56) | 507 N (R410A 1101 N) |
| 곡면 OUT | 0.30 / 10.6 % | 1.33 / 11.5 % | **46.7 %** (최소 0.24) | 362 N (R410A 919 N) |
| 평면 IN | 1.86 / 34.2 % | 2.32 / 17.8 % | 0 % | 482 N (R410A 976 N) |
| 평면 OUT | 1.95 / 19.4 % | 2.27 / 17.9 % | 0 % | 347 N (R410A 889 N) |

- **곡면 OUT 은 사이클의 47 % 에서 경계 윤활이다.** 돌기 몫도 R410A 와 비슷하다 (11.5 % vs 10.6 %).
- 곡면 IN 은 절반 이상(55.6 %) 이 완전 유막이 되었다. 나머지 혼합 윤활 구간의 돌기 몫은 27 % 이다.
- 평면 유막은 둘 다 혼합 윤활 (Λ 2.1–2.4) 이다.
- 곡면 OUT 의 하중이 919 N 에서 362 N 으로 줄었는데도 경계 윤활이 남는다. 하중보다 조각의 자세(기울기)가 간극을 정하는 것으로 보인다 (미확인).
- 모든 수치는 점도 0.010 Pa·s (POE 가정) 기준이다. 오일이 정해지면 다시 돌려야 한다.
- 결과 원본: `results/load_sharing/share_r22.*` (이 조건), `share_r410a_baseline.*` (원본 R410A),
  `superseded_2026-10-20/` (폐기된 0.68 / 1.67 MPa 조건. 곡면 OUT 의 Λ<1 비율 65 %).

### 6.2 테스트

`PYTHONPATH=src pytest` 결과: 579 passed, 14 failed. 원인별로 나누면:

| 원인 | 테스트 | 처리 |
|---|---|---|
| 원본 `mochi-main` 에서도 이미 실패 (R22 와 무관) | `test_reference_harness` 2 건, `test_rotor_cylinder` 3 건, `test_rotor_bush_dynamics::test_seal_contact_is_engaged_and_physical` | 원본 작업 트리 상태 그대로 |
| R410A 수치를 직접 적어 둔 테스트 | `test_bush_film::test_default_boundary_conditions_use_the_chamber_pressures` (크랭크 쪽 압력 4.0 MPa 기대), `test_indicated_work::test_compressor_work_input_is_positive_and_of_the_right_scale` (하한 15 이 R22 에서 11.8) | R22 기준값으로 다시 정해야 함 |
| 밸브 개방 쪽 회귀값 | `test_chambers::test_delivery_pressure_is_continuous_at_the_valve_opening` (1.5540 MPa vs 기대 1.5651 MPa), `test_chambers::test_moving_the_compression_start_barely_moves_the_valve_angle` (0.503 vs 한계 0.5) | 원인 미조사 |
| 회전자 궤도 주기성 | `test_rotor_dynamics::test_orbit_is_periodic` (시작·끝 편심 차 0.23 µm vs 허용 0.22 µm) | 경계선상. 원인 미조사 |
| 부시 마찰 비율 | `test_rotor_bush_dynamics::test_bush_friction_is_positive_and_dwarfs_the_quasi_static_estimate` (기대 10 배 초과, 실제 7.4 배) | 가스 하중이 줄어든 결과로 보임. 확인 필요 |
| 접촉을 끈 성긴 해석이 멈추지 않음 | `test_rotor_bush_dynamics::test_the_gas_boundary_needs_the_contact_to_carry_it` | 아래 설명 |
| 영상 후처리 키트가 원본 코드 사본 | `test_field_kit_sync` | §3, §5-3 |

**2026-12-03 갱신.** 위 표에서 "R410A 수치", "밸브 개방 쪽 회귀값", "부시 마찰 비율"의 5 건은 원인을 확인하고 R22 기준으로 고쳤다(사용자 결정). 모델은 맞고 판정 기준이 R410A 조건에 맞춰져 있었다. 새 기준은 기록된 R22 조건 셋(기본 6.3 / 15.2 / 16.0 kgf/cm²A, SEER A, Pressure condition 2) 모두에서 성립한다.

| 테스트 | 원인 | 바꾼 기준 |
|---|---|---|
| 크랭크 쪽 압력 기본값 | 4.0 MPa 를 직접 적음 | `RECESS_PRESSURE_PA` |
| 밸브 개방 순간 압력 연속 | 탐색 구간 3.7–4.1 rad 가 R410A 개방각 220.6° 기준. R22 는 186.9° 에 열려 탐색이 이미 열린 뒤에서 시작함. 실제 개방점에서 압력은 7.6e-4 안에서 연속 | 압축 행정 전체에서 이분법으로 개방점 탐색 (허용오차 그대로) |
| 압축 시작각 → 밸브 개방각 민감도 | 압력비가 낮으면 일찍 열려 민감도가 커짐: 기본 0.503°, SEER A 0.486°, PC2 0.383° (R410A 0.352°) | 0.5° → 0.6° |
| 지시 일 크기 | 하한이 R410A 값. 기본 11.8 J (손계산 약 12.5 J), SEER A 13.4 J, PC2 18.3 J (R410A 24.4 J) | 15–35 J → 8–25 J, 450–1050 W → 240–750 W |
| 평면 경계 마찰 / Couette 전단 | 가스압이 낮아 평균 평면 돌기 하중이 669 → 219 N, 경계 마찰 36.5 → 11.8 W. 같은 성긴 궤도에서 비율 기본 8.6, SEER A 10.1, PC2 24.7 (R410A 23.4) | 10 배 → 5 배 |

남은 실패는 5 건이다. `test_seal_contact_is_engaged_and_physical`, `test_reference_harness` 2 건은 2026-10-08/09 저널 수정 전 결과를 고정한 테스트다(R410A 압력에서도 시일 법선력 평균 84.8 N 이라 R22 와 무관). `test_field_kit_sync` 2 건은 2026-10-29 kit 사본이 2026-11-27 `src` 분리 전 구조라서 실패한다. 이 셋은 그대로 둔다. 표의 `test_rotor_cylinder` 3 건, `test_orbit_is_periodic`, `test_the_gas_boundary_needs_the_contact_to_carry_it` 는 그 사이 통과하게 되었다.

**접촉 필요성 테스트.** R410A 에서는 Greenwood–Tripp 돌기 접촉을 끄면 (`flat_mixed_lubrication=False`)
OUT 조각의 곡면 유막이 젖은 구간 전체에서 닫혀 해석이 `ValueError` 로 멈췄다. R22 에서는 같은 설정
(16 샘플, 1 회전의 성긴 격자) 으로 한 회전이 멈추지 않고 끝난다. 그러나 §6.1 의 production 결과에서 곡면 OUT 은
여전히 경계 윤활 구간이 있으므로, 이것은 "접촉이 없다" 는 뜻이 아니다. 접촉을 끈 경로가 성긴 격자에서
닫힘 검사에 걸리지 않았을 뿐이다 (원인 미조사).

`ruff check` 는 원본에도 있던 2 건 외에 새 오류 없음.

## 7. 곡면 유막 격자 수렴 검사 ($N_\beta$, 2026-10-21)

곡면 유막의 격자점 수 $N_\beta$ (`n_beta`, production 121) 를 61 / 121 / 241 / 481 / 961 로 2 배씩 늘렸다.
나머지는 production 설정 (4 회전, 180 샘플, 접촉 켬) 으로 고정했다. 상대 오차는 가장 고운 격자 ($N_\beta = 961$) 기준
$|v - v_{961}|/|v_{961}|$ 이다. 수렴 극한은 가장 고운 세 단계로 **Richardson extrapolation** (리처드슨 외삽:
격자를 2 배씩 줄일 때 값이 변하는 비율로 격자 간격 0 의 극한값과 수렴 차수를 추정하는 방법) 해서 구했다.
한 단계 계산 시간은 238–336 s 이다.

| 양 | 61 | 121 (production) | 241 | 481 | 961 | 판정 |
|---|---|---|---|---|---|---|
| OUT 곡면 최소 간극 $h_\mathrm{min}$ (µm) | 0.292 | 0.127 | 0.0436 | 0.0139 | 0.0113 | 단조 수렴, 차수 3.5, 극한 **0.0110 µm** |
| IN 곡면 최소 간극 (µm) | 0.824 | 0.828 | 0.850 | 0.793 | 0.841 | ±3.5 % 안에서 흩어짐 |
| OUT 곡면 $\Lambda < 1$ 비율 | 0.428 | 0.467 | 0.467 | 0.467 | 0.472 | 121 이상 샘플 1 개 (1/180) 차이 |
| OUT 곡면 돌기 하중 몫 | 0.1142 | 0.1147 | 0.1141 | 0.1149 | 0.1141 | 0.7 % 안 — 수렴 |
| IN 곡면 돌기 하중 몫 | 0.114 | 0.108 | 0.085 | 0.155 | 0.105 | 비단조, 흩어짐 큼 |
| 곡면 유막 마찰 손실 (W) | 2.352 | 2.372 | 2.306 | 2.817 | 2.412 | 비단조, 481 이 튐 |
| 부시 전체 마찰 손실 (W) | 13.75 | 13.45 | 13.40 | 13.90 | 13.50 | 3 % 안 (121 은 0.3 %) |

**결론**

- **OUT 최소 간극은 production 격자에서 수렴하지 않는다.** $N_\beta = 121$ 은 0.127 µm 로 극한 0.0110 µm 의 약 11 배다.
  간극(마모 여유) 을 인용할 때는 $N_\beta \ge 481$ 을 써야 한다 (481 에서 극한 대비 26 %, 961 에서 2.3 %).
  원본 R410A 에서도 같은 결론이었다 (`docs/bush_contact_necessity_2026-09.md` §5: 121 이 31.7 % 낙관적, 481 이상 권고).
  극한값으로 막 두께 비는 $\Lambda_\mathrm{min} = 0.0110 / 0.53 \approx 0.021$ 이다. R410A 와 달리 극한이 양수라
  두 면이 겹치지는(penetration) 않지만, 돌기 높이에 비해 거의 닿아 있다.
- **접촉 판단에 쓰는 양은 121 로 충분하다.** OUT 의 $\Lambda<1$ 비율과 돌기 하중 몫은 격자에 거의 무관하다.
  최소 간극은 접촉 영역 안 몇 개 격자점의 값이지만, 하중은 접촉 영역 전체의 적분이라 덜 민감하다.
  §6.1 의 "R22 에서도 OUT 은 접촉한다" 는 결론은 격자에 대해 안정적이다.
- **마찰 손실과 IN 쪽 양은 격자 수렴이 아니라 궤도 잡음이 지배한다.** 단조 경향이 없고 481 한 단계만 튄다.
  원본 R410A 검사 (`docs/friction_convergence.md`) 에서도 곡면 마찰은 속도 상태의 느슨한 허용오차
  (`velocity_atol` $10^{-6}$) 때문에 ±28 % 흩어졌다. 부시 전체 손실은 3 % 안이다.
- 측정 방법 주의: 해석 중 film probe 로 받은 곡면 유막의 `min_separation_m` 은 젖은 구간만 보므로 접촉이 닫히면 0.05 µm
  (막 두께 하한) 에 붙는다. 처음 돌린 결과가 241 이상에서 0.0500 µm 로 고정된 것이 이 때문이었다
  (`results/convergence/n_beta/superseded_probe_separation/`). 위 표는 궤도의 참 간극 (`out_curved_separation_m`, 랜드 전체) 을 썼다.
  `scripts/measure_load_sharing.py` 의 $\Lambda$ 값도 같은 probe 값을 쓰므로, 고운 격자에서는 최소 $\Lambda$ 가 하한에 붙을 수 있다
  ($N_\beta = 121$ 인 §6.1 의 값은 참 간극과 같아 영향 없음).

결과: `results/convergence/n_beta/` — 양마다 `.dat` (값, 상대 오차) 와 그림 한 장, 크랭크각별 참 간극
`out_separation_vs_theta.dat`, `in_separation_vs_theta.dat` (격자마다 zone 하나), 요약 `summary.txt`.
다시 돌리려면:

```bash
cd C:/Users/user/Desktop/mochi_R22
for n in 61 121 241 481 961; do PYTHONPATH=src ../mochi-main/.venv/Scripts/python scripts/bush_grid_convergence.py run --n-beta $n --out results/convergence/n_beta & done; wait
PYTHONPATH=src ../mochi-main/.venv/Scripts/python scripts/bush_grid_convergence.py report --out results/convergence/n_beta
```

## 8. 윤활유 교체 (ISO VG 32 polyol ester oil) 와 회전수별 궤도, field kit 갱신 (2026-10-21)

명세: `docs/oil_change_POE_VG32_median.md` (mochi-main 에서 복사). 이 명세 §1 의 운전점 (0.68 / 1.67 MPa) 은 폐기된 조건이다.
압력은 §1 의 6.3 / 15.2 / 16 kgf/cm²A 그대로 두었다.

### 8.1 오일 물성

- 새 모듈 `src/mochi/common/oil.py`. **polyol ester oil** (폴리올 에스테르 오일, 문헌 표기 POE) ISO VG 32 등급 10 종의 중앙값
  `POE_VG32_MEDIAN` 을 기본값으로 쓴다. 민감도 해석용으로 `POE_VG32_LOW`, `POE_VG32_HIGH` 를 함께 넣었다.
  기존 오일 (POE VG68, 80 °C, 0.010 Pa·s 상수) 은 `LEGACY_POE_VG68_80C_PA_S` 로 남겼다.
- 물성은 온도 함수다. 동점도 (kinematic viscosity) $\nu$ 는 ASTM D341 Walther 식, 밀도 $\rho$ 는 15 °C 값에서 선형,
  점성 (dynamic viscosity) 은 $\mu = \nu\rho$ 이다. 냉매 희석 보정은 인자 자리만 있고, 값을 넣으면 `NotImplementedError` 로 멈춘다.
- **사용 온도는 75 °C 이다.** 명세의 섬프 (oil sump, 쉘 바닥의 오일 저장 공간) 온도가 70–80 °C 잠정이라 그 중앙값을 썼다
  (`OIL_TEMPERATURE_C`). 모든 유막·베어링·접촉 모델의 기본 점성 `LUBRICANT_VISCOSITY_PA_S` 가 여기서 나온다.

| 온도 | 점성 $\mu$ | 기존 0.010 Pa·s 대비 |
|---|---|---|
| 70 °C | 10.96 mPa·s | +9.6 % |
| **75 °C (사용)** | **9.54 mPa·s** | **−4.6 %** |
| 80 °C | 8.36 mPa·s | −16.4 % |

- 검증: `tests/test_oil.py` 17 건 통과. 명세 §4 검증표와 최대 0.06 % 차이로 일치한다 (허용 0.5 %). LOW / HIGH 오일의 70, 80 °C 동점도도
  명세 §4.1 범위와 같다.
- 압력-점도 계수 $\alpha$ = 15 GPa⁻¹ 은 명세에 값이 없어 그대로 두었다.
- 바꾼 파일: `src/mochi/common/oil.py` (새 파일), `src/mochi/common/films.py` (점성 상수를 `mochi.common.oil` 에서 가져옴),
  `src/mochi/common/contact.py` (하드코딩된 0.010 세 곳), `tests/test_oil.py` (새 파일), `docs/notation.md` ($\mu$ 행).

### 8.2 회전수별 궤도

`scripts/predict_speed_sweep.py` 로 production 설정 궤도를 2700 rpm (45 Hz), 3600 rpm (60 Hz), 4800 rpm (80 Hz) 에서 계산했다.
결과: `results/cache/speed_sweep/orbit_<rpm>rpm.npz`, 크랭크각별 표 `results/data/speed_sweep/prediction_<rpm>rpm.csv`, `.dat`.

| 회전수 | 계산 시간 | 부시 마찰 | 시일 마찰 | 저널 마찰 | OUT 곡면 최소 간극 | IN 곡면 최소 간극 | 평면 최소 간극 (IN / OUT) |
|---|---|---|---|---|---|---|---|
| 2700 rpm | 305 s | 16.85 W | 1.38 W | 26.89 W | 0.128 µm (92°) | 0.93 µm | 1.18 / 1.16 µm |
| 3600 rpm | 218 s | 21.89 W | 5.22 W | 47.32 W | 0.130 µm (92°) | 1.00 µm | 1.22 / 1.16 µm |
| 4800 rpm | 332 s | 33.88 W | 12.30 W | 83.75 W | 0.131 µm (94°) | 0.92 µm | 1.24 / 1.17 µm |

- 간극 값은 $N_\beta = 121$ 기준이다. §7 에서 OUT 곡면 최소 간극은 이 격자에서 극한보다 약 11 배 크게 나왔으므로,
  OUT 0.13 µm 는 실제로는 0.01 µm 수준으로 보아야 한다. 0.1 µm 차이는 영상 측정 분해능보다 훨씬 작아 field kit 비교에는 영향이 없다.
- IN 곡면 간극의 최댓값은 회전수가 오를수록 줄어든다 (2700: 5.3 µm, 3600: 4.2 µm, 4800: 2.8 µm).

### 8.3 field kit

- `bench/truth.py`: 모델 궤도를 회전수로 고른다 (`MODEL_RPMS = (2700, 3600, 4800)`, 기본 3600, `select_orbit`).
  `model_dof`, `orbit_frames`, `orbit_separations` 에 `rpm` 인자를 추가했다.
- `bench/field.py`: `settings.json` 에 `model_rpm` (첫 프레임 정렬에 쓸 회전수, 기본 3600) 과 `frame_rate_fps`
  (넣으면 영상에서 회전수를 계산해 `model_rpm` 과 10 % 넘게 다르면 경고) 를 추가했다.
  - `clearance_4`: 측정값과 함께, 같은 크랭크각의 세 회전수 모델값 열 (`*_model_2700rpm_um` 등) 을 모두 쓴다.
  - `model_clearance_by_speed` (새 파일): 모델만, 크랭크각 1° 간격, 네 간극 × 세 회전수.
  - `phase_average`: 구간 중앙 크랭크각의 세 회전수 모델값을 함께 쓴다.
  - 간극 그림 (`clearance_*.png`): 측정점과 세 회전수 모델 곡선 (흑백 선 종류로 구분, `model_rpm` 은 굵은 선, 범례는 그래프 위).
- `scripts/build_field_kit.py`: 키트에 세 궤도를 넣는다. 점검용 합성 영상 `sample_bmp` 는 3600 rpm 궤도로 다시 만들었다.
- `field_kit/README.txt`, `field_kit/settings.json` 갱신.
- **보간 오류 수정.** 모델값을 궤도 샘플 (2° 간격) 사이에서 구할 때, 부시 조각의 절대 위치를 직선으로 보간했다.
  조각은 크랭크 원 (편심 4.5 mm) 을 따라 움직이므로, 이 방식은 호를 현으로 잘라 최대 약 $e\,\Delta\theta^2/8 \approx 0.7$ µm 의 오차를 만들었다
  (모델 곡선의 톱니 모양). 지금은 조각 위치를 홈 중심 $O_h$ 기준으로 보간하고 $O_h$ 는 목표 크랭크각에서 정확히 계산한다.
  샘플 크랭크각에서 키트의 간극 계산과 해석 프로그램의 간극이 0.007 µm 안으로 일치한다. 원본 키트에도 있던 오류다.
- **자체 점검 (self test) 결과 OK.** 크랭크각 RMS 0.014°, 곡면 간극 RMS IN 0.29 / OUT 0.48 µm, 평면 간극 RMS IN 1.53 / OUT 0.47 µm.
  평면 IN 의 1.5 µm 는 흡입 조각 자세각 측정 잡음 (196 µrad × 평면 반길이 약 6 mm) 때문이다.
  평면 간극 자체가 1.2–1.3 µm 이고 합성 영상 벤치에서 확인된 측정 범위는 10 µm 이상이므로, **평면 간극의 측정–모델 비교는 분해능 아래다.**

### 8.4 테스트

`PYTHONPATH=src pytest`: 599 passed, 13 failed. 실패 13 건은 오일 교체 전과 같은 목록이다 (§6.2 의 14 건에서 `test_field_kit_sync` 가 빠짐).
`ruff check` 는 바꾼 파일에서 새 오류 없음.

### 8.5 아직 반영하지 않은 것

- 실제 오일 RB32G 의 물성과 R22 적용 승인 여부 (명세 §6). 이름이 비슷한 ENEOS Ze-GLES RB32 는 R22 사용 금지로 명시돼 있다.
- 냉매 희석. 섬프에서 R22 가 10–16 wt% 녹으면 동점도가 1–5 mm²/s 로 크게 떨어질 수 있다 (명세 §5). 지금 결과는 순수 오일 기준이다.
- 섬프 온도 실측. 70 °C 와 80 °C 사이에서 점성이 +9.6 % 에서 −16.4 % 까지 변한다.
- §6.1 (접촉 하중 몫) 과 §7 ($N_\beta$ 수렴) 은 기존 오일 (0.010 Pa·s), 1800 rpm 결과다.

다시 돌리려면:

```bash
cd C:/Users/user/Desktop/mochi_R22
for r in 2700 3600 4800; do PYTHONPATH=src ../mochi-main/.venv/Scripts/python scripts/predict_speed_sweep.py $r & done; wait
PYTHONPATH=src ../mochi-main/.venv/Scripts/python scripts/build_field_kit.py --sample
```

### 8.6 덱 (`docs/ppts/1022_exp analysis_R22.pptx`, 2026-10-21)

원본 `1022_exp analysis.pptx` 의 사본 (60 장). 원본 23–26 (R410A, 1800–7200 rpm) 뒤에 27–29 (시험기용 R22 + POE, 2700 / 3600 / 4800 rpm,
같은 틀), 30 (손실일·일률, R410A) 뒤에 31 (같은 틀, 시험기; `make_deck_figs_rpm.py p26`), 부록 A 물성 뒤에 47 (시험기용 입력 물성) 을 넣었다.
36 (가시화 시험 조건) 의 윤활유를 광유 → POE VG32 로 고쳤고, 변경 이력에 v2.2 를 넣었다 (표 본문 13 → 12 pt).
36 의 시험 케이스 표 (0.68 / 1.67 MPa, 1800–7200 rpm) 는 아직 그대로다.

field kit (2026-10-21): 측정 (`1_measure.bat`, `bench.field measure-cases`) 과 모델 비교 (`2_compare.bat`, `compare-cases`) 를 분리했다.
영상은 `bmp_input/<rpm>rpm`, 결과는 `results/<rpm>rpm/measure_<시각>/` 과 그 안의 `compare/`. 비교의 부시 위치는 홈 중심 $O_h$ 기준.
자체 점검 RESULT: OK (크랭크각 0.014°, 곡면 간극 0.29 / 0.48 µm).
GIF 는 `docs/decks/swing_bush_work/figs/make_deck_figs_rpm.py` (mochi-main 에서 복사; 프레임은 `bench.truth.orbit_frames` 의 홈 중심 기준 보간)
로 만들었고, 유막 형상 궤도 `results/cache/speed_sweep_films/` 는 field kit 궤도와 같은 결과다 (physics `0ff216ec0e21`, 차이 0).

```bash
for r in 2700 3600 4800; do PYTHONPATH="src;." ../mochi-main/.venv/Scripts/python docs/decks/swing_bush_work/figs/make_deck_figs_rpm.py run $r & done; wait
for r in 2700 3600 4800; do PYTHONPATH="src;." ../mochi-main/.venv/Scripts/python docs/decks/swing_bush_work/figs/make_deck_figs_rpm.py gifs $r & done; wait
```

## 9. 첫 가시화 시험 (2026-10-23): 측정 압력 기록과 field kit 의 시험기 영상 대응

### 9.1 측정 압력 — 기록만, 아직 적용하지 않음

| 양 | 게이지압 (사용자) | 절대압 = 게이지 + 1 atm | MPa (abs) | R22 포화온도 |
|---|---|---|---|---|
| 흡입 $p_\mathrm{suc}$ | 5.73 kgf/cm²G | **6.763 kgf/cm²A** | 0.6632 | 9.13 °C |
| 토출 $p_\mathrm{dis}$ | 16.06 kgf/cm²G | **17.093 kgf/cm²A** | 1.6763 | 43.69 °C |
| 크랭크 쪽 $p_\mathrm{rec}$ | 16 kgf/cm²G (2026-10-23 사용자: 게이지압) | **17.033 kgf/cm²A** | 1.6704 | — |

1 atm = 101 325 Pa = 1.0332 kgf/cm². 압력비 $p_\mathrm{dis}/p_\mathrm{suc}$ = 2.53.

- 이 압력은 **SEER A 온도 (9.1 / 43.7 °C) 를 R22 로 맞춘 포화압력**과 같다 (§1.1 에서 "같은 온도를 R22 로
  맞추면 6.76 / 17.10 kgf/cm²A" 라고 적은 값). 지금 코드의 6.3 / 15.2 kgf/cm²A (R290 포화압력, 압력비 2.41) 와 다르다.
- 폴리트로프 지수: CoolProp HEOS 등엔트로피 압축 0.6632 → 1.6763 MPa 에서 $n$ = 1.094 (포화 증기) ~ 1.100 (과열 10 K).
  지금 값 1.10 그대로 써도 된다. 토출 온도 58.5 ~ 68.4 °C.
- 크랭크 쪽: 사용자 (2026-10-23) — 16 kgf/cm² 도 **게이지압**이다 (2026-10-21 에 절대압으로 확인했던 것을 정정).
  16 kgf/cm²G + 1 atm = **17.033 kgf/cm²A = 1.6704 MPa**. 이번 시험에서도 같은 값이라고 가정했다 (따로 주어지지 않음).
  - 이번 시험: 크랭크 쪽 압력 17.033 은 토출 17.093 kgf/cm²A 보다 **0.06 kgf/cm² (6 kPa) 낮다** — §4 C 의 "크랭크 쪽 > 토출"
    관계가 거의 같아지며 뒤집힌다. 토출 구간에서 부시 막의 압력차 방향이 바뀔 수 있다.
  - 지금 코드 (6.3 / 15.2): 크랭크 쪽 압력이 16 → 17.033 kgf/cm²A 로 1.03 kgf/cm² 높아진다 (토출보다 1.83 kgf/cm² 위).
  - 코드 (`chamber.RECESS_PRESSURE_PA = 16.0 * KGF_PER_CM2_PA`) 는 아직 고치지 않았다. 고치면 physics fingerprint 가
    바뀌어 궤도·덱 그림·field kit 를 다시 돌려야 하므로, 적용할 조건을 정할 때 함께 바꾼다. 두 기록 조건 모두
    정정된 크랭크 쪽 압력을 갖고 있어 아래 명령 하나로 같이 바뀐다.

기록: 2026-12-03 부터 `inputs/cases/test_2026-10-23.toml`, `inputs/cases/seer_a_r290_pressures.toml`
(`status = "recorded"`). `src/mochi/common/rig_conditions.py` 는 이 파일들을 옛 이름으로 보여 주는 호환층이다.
적용(2026-12-03 부터): `apply_rig_condition.py` 는 없앴다(`chamber.py` 에 숫자를 다시 박기 때문; `archive/scripts/E_input_registry/`).
`inputs/registry.toml` 의 `default_case` 를 바꾸고 version, `inputs/CHANGELOG.md`, `tools/check_inputs.py --lock`
순서로 한다(`inputs/README.md` §2). 지금 기본 케이스는 `chamber_default` (6.3 / 15.2 / 16.0 kgf/cm²A).

적용하면 physics fingerprint 가 바뀌므로 다음을 다시 돌린다: `scripts/predict_speed_sweep.py 2700|3600|4800`,
`docs/decks/swing_bush_work/figs/make_deck_figs_rpm.py run|gifs <rpm>` 와 `p26`, `scripts/build_field_kit.py`.

### 9.2 field kit — 시험기 영상 (4800 rpm, 2500 frame/s, 1280 × 800, 126 장)

- 증상: 크랭크각이 0.36 회전, 180° 근처에서 멈춤. 원인: 합성 영상 전제 (관측창 전체가 영상 안, 빈 공간이 검다,
  21.6 µm/px) 가 실제 영상과 다르다. 실제: 17.70 µm/px, 관측창이 영상보다 큼, 빈 공간은 기름 무늬 (회색).
- 고친 것: `settings.json` 의 `"registration": "vane"` — 베인 양쪽 경계 거리 = 베인 폭 7.998 mm 로 스케일과 x,
  롤러·부시 도면 윤곽 맞춤 ($\theta_k = \theta_0 \pm k(1+\delta)\,\Delta\theta$, $\Delta\theta = 6n/f_s$) 으로 y 와 크랭크각
  (`bench/pipeline/register.py`), `"crank_mode": "outline"`. 결과 4.04 회전, 4855 rpm, 전 프레임에서 윤곽 일치.
  합성 영상 self test 는 그대로 (크랭크각 0.0138°).
- 2단계 비교에 막 전체 간극 GIF 추가: `film_profile_{in,out}_{curved,flat}.gif` + `.csv/.dat` (곡면 $h(\beta)$,
  평면 $h(s)$, 측정과 시험 회전수 모델).
- **아직 안 되는 것: 9 자유도와 간극.** 패치 추적이 실제 영상에서 따라가지 못한다 (수백 µm ~ mm 오차, 음수 간극).
  부시 윤곽 맞춤 (`register.fit_poses`) 도 시도했으나 간극은 원리적으로 잴 수 없다: 막의 양쪽 면이 영상의 어두운 선
  하나 위에 있다 (곡면 $c_c$ = 28.5 µm = 1.6 px, 평면 $c_f$ = 13 µm = 0.7 px). 롤러 자세 맞춤도 회전과 이동이 구분되지
  않아 약 0.7 mm 틀렸다. 남은 길: 윤곽 맞춤으로 프레임마다 ±1 px 자세를 잡고, 그 위에서 각 부품 표면 무늬 (패치)
  로 µm 운동을 재는 혼합 방식.

### 9.3 혼합 방식 (조밀 무늬 정합 + 윤곽 점검, `bench/pipeline/dense.py`, `"tracker": "dense"`)

- 부품마다 가장자리 15 px 를 뺀 표면 무늬 전체를 대역통과 (0.8–6 px) + 국소 대비 정규화 영상에서 Gauss–Newton 으로
  맞춘다. 첫 회전은 겹침 60 % 이상인 기준 프레임, 이후는 첫 회전의 같은 크랭크각 프레임. 부시는 도면 윤곽 맞춤과
  3 px 넘게 다르면 윤곽 자세에서 다시 맞춘다.
- 합성 영상 벤치 (정답 대비 RMS, 패치 추적기 대비): 간극 0.10–0.18 µm (0.23–1.57), 부시 자세각 25–48 µrad
  (97–204), 부시 x 0.07–0.11 µm (0.25–0.48), 부시 y·$e_{cy}$ 3.0–3.3 µm (1.8–2.8). 4 회전 144 장에서도 오차가 쌓이지 않음.
- 시험기 영상 (4800 rpm, 126 장, `field_kit/results/4800rpm/measure_20261023_023809`): **쓸 수 없음**. 무늬 상관
  (ZNCC 중앙값) 롤러 0.34, 흡입 부시 0.53, 토출 부시 0.70 (벤치 0.98 이상). 모델과 RMS 차이: 곡면 간극 232 / 356 µm,
  평면 62 / 53 µm, $e_c$ 177 / 216 µm, 곡면 간극이 음수. 원인 진단: 한 프레임 (9°) 사이에서도 부시 상관이
  "움직인 위치" 0.61 / "정지" 0.55 — 창의 정지 무늬가 절반을 차지하고, 3 프레임 뒤에는 움직인 위치 상관도
  0.1–0.3 으로 떨어진다 (연마면의 조명 반사가 위치에 따라 바뀜). 고정된 베인은 0.9 이상. 같은 크랭크각끼리
  (다른 회전) 도 부시 0.56–0.89, 롤러 0.37.
- 결론: 이 촬영으로는 간극을 잴 수 없다 (윤곽: 막 양면이 한 선, 무늬: 부품과 함께 움직이지 않음).
  필요: 부시·롤러 끝면에 부품에 붙은 무늬 (스펙클 도장, 레이저 마킹), 반사를 줄이는 확산 조명, 창 청소.

### 9.4 제품압력 2700 rpm 수동 윤곽과 자동 인식 `"tracker": "edges"` (2026-10-25)

- 입력: `field_kit/bmp_input/제품압력/2700 RPM/` 44 장 (1280 × 1024, 한 회전), ImageJ `RoiSet_1cycle.zip`
  (다중 점 ROI 7 개: `Vane_D`, `Vane_S`, `B_D_flat`, `B_D_arc`, `B_S_flat`, `B_S_arc`, `R_curve`; 점마다 프레임 번호).
  프레임 속도 미기록 → 2000 frame/s 가정 (평균 8.22°/frame = 2741 rpm). 제품압력 값은 아직 받지 않았다
  (그 압력의 모델 궤도 없음, 케이스 `settings.json` 에 `compare_model: false`).
- 표시된 점은 막이 아니라 끝면 모따기 경계: 두 부품 사이 어두운 띠 약 0.3 mm (16–20 px), 막은 13–28.5 µm.
  수동 맞춤 (`bench/manual.py`) 이 추정한 모따기 거리 $\delta$: 베인 0.101, 그루브 0.141, 흡입 부시 0.150,
  토출 부시 0.172 mm. 맞춤 잔차 28–31 µm (점 산포 약 1.6 px).
- 스케일은 그루브 중심 행정 (501.2 px = 모델 8.997 mm → 17.949 µm/px). 프레임별 크랭크각을 자유롭게 두면
  스케일이 정해지지 않는다 (작은 스케일 = 사점에 못 미친 각도로 같은 높이를 맞춤). 카메라 기울기 +0.77°.
- 회전 속도 변동: Δθ 6.9–9.6°/frame (압축 구간에서 약 15 % 느림). 등속 가정 (기존 윤곽 맞춤) 은 크랭크각을
  최대 15.7° (RMS 5.9°) 틀렸다.
- 수동 윤곽 간극 (최소 간극 중앙값): 곡면 흡입 −59, 토출 −105 µm, 평면 흡입 +39, 토출 −3 µm. **절대 수준은 쓸 수
  없다**: 부시 평면·곡면 모따기가 같다는 가정과 스케일 (0.2 % = 16 µm / 8 mm) 에 걸려 있고, 그루브 중심 궤적이
  베인과 0.5° 어긋나 좌우 위치 RMS 60 µm (원근 또는 표시 편향). 부시 평면 표시선이 베인에 대해 15–27 mrad
  기울어진 프레임이 있다 (평면 간극 13 µm 로는 2 mrad 이상 불가 → 표시 산포). 믿을 것: 크랭크각, 속도 변동,
  사이클 동안의 상대 변화.
- 자동 인식 개선 `bench/pipeline/edges.py` (수동 표시 방식을 그대로): 베인 기울기만큼 영상 회전, 베인 자체의
  밝은 면 경계 + $\delta_\mathrm{vane}$ 로 스케일, ±15° 가장자리 탐색 + 그루브 중심을 모델 궤적에 맞춘 크랭크각
  (3차 조화항), 밝은 면 경계에 $\delta$ 만큼 줄인 도면 윤곽 맞춤 (그루브 원 중심, 부시 $x, y, \varphi$).
  수동 대비 (같은 44 장):

  | | 개선 전 (dense) | edges | 수동 |
  |---|---|---|---|
  | 스케일 (µm/px) | 17.801 | 17.991 | 17.949 |
  | 크랭크각 오차 RMS / 최대 (°) | 5.9 / 15.7 | 1.1 / 2.4 | — |
  | 수동 점–윤곽 거리, 그루브 / 흡입 / 토출 (px) | 5.6 / 6.9 / 2.3 | 1.9 / 2.1 / 1.7 | 1.6 / 1.7 / 1.6 |
  | 최소 간극 중앙값 차 (µm) | — | 3.5 / 2.5 / 1.8 / 7.8 | — |

  가장자리 평활 폭 1–3 px 에 둔감 (2 px 채택). 첫 구현의 수평 보정 부호 오류가 크랭크각과 위치를 2배 기울였다
  (그루브 x 가 사점 사이 280 µm 흘러감) — `scipy.ndimage.rotate(img, +tilt)` 가 맞다.
- SEER_A 4800 rpm 영상 (126 장) 에도 같은 방식: 스케일 17.875 (그루브 행정 점검 17.772) µm/px, 4.04 회전, 모든 프레임에서
  윤곽이 가장자리를 따른다 (dense 의 61 번 프레임 실패 없음). 간극 절대 수준은 같은 한계.
- field kit: 케이스 폴더 `bmp_input/<압력 조건>/<회전수>rpm` → `results/` 같은 경로, 케이스 폴더 `settings.json`
  이 공통 설정을 덮어씀, `RoiSet*.zip` 이 있으면 `manual_<시각>` 도. 기본 `"tracker": "edges"`,
  `edge_inset_mm` 기본값 = 위 수동 추정. 덱: `archive/scripts/D_image_early/make_visualisation_deck.py` →
  `field_kit/results/제품압력/2700 RPM/제품압력_2700rpm_수동윤곽_간극.pptx`.
- **2026-10-26 도면 모따기 C0.1 (45°) 적용** (네 부품 모두, 사용자 제공): `edge_inset_mm` 기본 0.10 (수동·자동 공통,
  `manual.fit(..., inset)`; 수동 summary 는 점에 맞춘 best-fit 값도 출력). 2700 rpm 제품압력:
  - 면별 띠 폭 (자세와 무관한 원·직선 맞춤, 수동 점): 베인 0.101, 그루브 0.140, 흡입 곡면 0.107, 흡입 평면 0.187,
    토출 곡면 0.171, 토출 평면 0.174 mm -> C0.1 과 맞는 면은 베인과 흡입 곡면뿐.
  - 수동 맞춤 잔차 (그루브 / 흡입 / 토출): 28 / 31 / 28 -> 44 / 51 / 66 µm. 최소 간극 중앙값 (in 곡면 / in 평면 /
    out 곡면 / out 평면): −87.4 / 49.4 / −125.6 / −30.6 µm.
  - 자동 (edges, C0.1): 크랭크각 수동 대비 RMS 2.8° / 최대 8.0° (전 1.1 / 2.4), 점–윤곽 거리 3.2 / 4.0 / 5.1 px
    (전 1.9 / 2.1 / 1.7), 간극 프레임별 차 RMS 46–120 µm (전 17–33). 비교: `comparison_C0.1/`.
  - 곡면 간극은 모따기와 무관하게도 음수: 그루브 원과 부시 곡면 원의 중심 거리 107 (흡입) / 138 (토출) µm
    > 반경 차 29 µm -> h_min −78 / −110 µm. 음수의 원인은 모따기 가정이 아니라 점 위치 자체 (원근: 부시 끝면과
    로터 끝면의 축 방향 높이 차가 비텔레센트릭 렌즈에서 배율·위치를 다르게 만들 가능성, 미확인).
- **2026-10-26 10 사이클 기록** (제품압력 2700 RPM 폴더에 440장 추가, 2000 frame/s): edges + C0.1 → 10.00 회전,
  평균 2733 rpm (프레임별 2249–3298, 매 회전 같은 변동), 배율 18.001 µm/px (그루브 행정 점검 18.284 — 1.6 % 차, 미해결),
  수평 보정 +0.88° (44장만 쓸 때 +0.71°). 영상만으로 찾은 모따기 경계 (`edges.boundary`) 가 실제 윤곽 안쪽에 있는
  거리 중앙값: 베인 0.108, 그루브 0.139, 흡입 부시 0.111, 토출 부시 0.117 mm (C0.1 이면 0.100). 크랭크각 10° 구간의
  사이클 간 간극 SD 9–15 µm. 첫 44장 수동 대비 크랭크각 RMS 2.9° / 최대 6.5°, 간극 RMS 72–115 µm.
  덱: `archive/scripts/D_image_early/make_contour_check_deck.py` → `제품압력_2700rpm_윤곽감지_검증.pptx` (빨강 = C0.1 실제 윤곽, 파랑 = 영상 경계).
  `edges.run` 은 기울기 영상을 프레임마다 만든다 (`EdgeFrames`; 440장을 한꺼번에 두면 ~5 GB).
- **2026-10-28 결과 폴더 이름 규칙** (`bench/runs.py`): 이름은 무엇을 돌렸는지만 —
  `measure_<프레임 수>f_<tracker>[_<inset>]`, `manual_<프레임 수>f_<inset>`, 덱 작업 폴더
  `comparison_…`, `contour_check_…` (inset: `C0.1` = 네 부품 모두 0.1 mm, `inset0.1-0.14-0.15-0.17` = 부품별,
  `fit` = 수동 점에 맞춤; 같은 이름이면 `_2`). 날짜·시각은 폴더의 `case.json` (`started`) 와 회전수 폴더의
  `runs.txt` (1회 1줄: 시각, 폴더, 프레임 수, inset, 배율, 최소 간극 중앙값 4개, 직전 같은 종류 대비 바뀐 설정).
  "가장 최근" 은 `started` 로 정한다. 날짜 이름의 예전 폴더는 `bench/tidy_results.py` 가 바꾸고,
  `measure-cases` / `compare-cases` 가 실행 전에 자동으로 부른다. 기존 결과 (2700 RPM 9개, 4800rpm 3개,
  SEER_A/4800rpm 4개) 를 이 규칙으로 바꿨다.
- self test (합성 영상, 기본 patch 경로): RESULT OK, 크랭크각 0.0163° (전 0.0138°), out 곡면 간극 0.945 µm
  (전 0.475). 10-21 의 kit lib 로 돌려도 같은 값이 나와 코드가 아닌 실행 환경 차이 (Python 자체 갱신 추정).
- **2026-10-28 수동(파란) 윤곽 단독 분석** (`archive/scripts/D_image_early/blue_contour_analysis.py`, 덱 `archive/scripts/D_image_early/make_blue_contour_decks.py`
  → `제품압력_2700rpm_수동윤곽_분석.pptx` (8장), CAD·9 DOF 없이 44장):
  (1) 보이는 베인 폭 7.798 mm (7.998 − 2 × C0.1) 기준. 10-28 저녁 갱신: 가장자리 = 틈 쪽 어두운 경계 q = 0.3
  (어두운 밝기 + 0.3 × (밝은 면 − 어두운 밝기) 를 틈 쪽에서 처음 넘는 위치, 9줄 블록, 3 px 밖 제외 재맞춤,
  `archive/scripts/D_image_early/vane_dark_trim.py`), 44장 폭 434.72 ± 0.36 px (프레임 간) → 17.938 µm/px (수동 점 434.43 px, 17.950,
  프레임 간 1.03 px). 정의에 따라 폭 432.9–437.6 px (기울기 최대점 ~ q = 0.1); 폭이 세로 위치에 따라 430.0–439.5 px
  (±1.1 %), 모든 정의·프레임·시험 촬영 (C001H001S*.bmp) 에서 같은 모양 → 영상에 고정 (광학 왜곡 또는 모따기 형상,
  미구분). 그루브 행정은 9 DOF (저널 편심) 에 따라 달라 검증 기준에서 제외 (사용자 10-28). 남은 검증: 베인 폭 +
  그루브 지름 (모따기 치우침 상쇄) 또는 격자 촬영. 아래 (2)–(4) 숫자는 17.938 µm/px 기준 (윤곽 자체는 수동).
  (2) 강체 정렬 후 프레임별 윤곽 − 평균 형상 평균 편차: 부시 13–21 µm, 고정 베인 15–28 µm (= 표시 산포) → 사이클 중
  형상 변동은 표시 산포 안.
  (3) 부시 평면은 베인 쪽으로 볼록 (2차 처짐 105 / 118 µm, 부시 고정 구간 −3…+4 mm 에서도 32 / 34 µm, 위치와 무상관
  → 영상 고정 왜곡 아님). 보이는 곡면 지름 15.650 / 15.583 mm (도면 15.944 − 2 × C0.1 = 15.744; 도면 = 코드
  CAD, 사용자 확인 10-28) → 곡면 쪽 띠 0.147 / 0.181 mm. 곡면 중심–평면 거리 4.150 / 4.158 (평면 3.992 → 평면 쪽 띠
  0.158 / 0.166 mm). 평면·곡면 모두 C0.1보다 넓고 토출 쪽이 더 넓음 (기존 수동 맞춤 inset 0.15 / 0.17과 일치).
  롤러 그루브 (구멍이라 보이는 경계 = R + 0.1; 사용자 도면 R 7.998 → 8.098): 흡입 쪽 원호 8.098, 토출 쪽 8.036 mm
  (+0.000 / −0.062), 두 원호 중심이 좌우 0.165 mm 떨어져 한 원으로 맞추면 8.141. 실제 윤곽 기준 반지름 차
  (그루브 원호 − 부시) 0.073 / 0.045 mm (도면 0.026).
  (4) 윤곽을 법선 방향 0.1 mm 바깥으로 옮겨 직접 잰 최소 간극 중앙값: 흡입 곡면 13, 흡입 평면 71, 토출 곡면 −22,
  토출 평면 86 µm (9 DOF 방식 −87 / 49 / −126 / −31).
- **2026-10-28 배율 검증·추적 방식** (2700 RPM, 44장): 베인 폭 + 그루브 지름 (같은 y, 모따기 치우침 상쇄)
  17.939 µm/px, 경계 치우침 d ≈ 0.12 mm (`archive/scripts/D_image_early/scale_vane_groove.py`); 부시 곡면 R 세 번째 검증은 원호 맞춤
  증폭 때문에 약함 (±0.5 %). 같은 y 에서 베인 폭과 그루브 지름이 반대로 변함 (상관 −0.85) → 베인 폭 휨은 렌즈
  왜곡이 아니라 경계 겉보기 위치 변화가 주원인; 점 격자 (192.168.0.11_C001H001S0003.bmp, 초점 설정이 달라 배율
  16.41 µm/px) 로 본 렌즈 왜곡은 베인 열에서 ±0.21 % 뿐. 베인 d(y) 를 간극에 옮겨 빼면 곡면 간극 −70 / −101 µm
  (물리적으로 불가) → 미채택. patch 추적 (`measure_44f_patch`, 카메라 흔들림은 베인 조각으로 제거됨) 은 롤러
  회전 편차 RMS 15.8 mrad (edges 0.02), 흡입 부시 x 150 µm (edges 27) 로 사용 불가: 프레임당 8.4° 회전 → 매 프레임
  재기준·누적, 부시 조각 3/6 (반사). 덱 `제품압력_2700rpm_추적방식_patch_vs_edges.pptx`. 안 쓰는 결과 16개는
  `2700 RPM/old/` 로 옮김 (runs.txt 폴더 칸도 old/ 로 갱신).
- **2026-10-28 키트 edges 베인 기준으로 변경** (`bench/pipeline/edges.py`): 프레임마다 베인 측면을 어두운 경계
  q = 0.3 으로 다시 찾아 그 프레임의 기울기·가로 위치로 맞춤 (카메라 흔들림 제거), 배율 = 평균 베인 폭 + C0.1.
  44장 (`measure_44f_edges_C0.1_2`, 이전 방식 `measure_44f_edges_C0.1`) 수동 윤곽 대비: 크랭크각 RMS 2.83 → 1.88°,
  롤러 편심 x 15.6 → 10.1 µm, 흡입 부시 x 26.9 → 16.3 µm (상관 0.46 → 0.87), 흡입 곡면 간극 44.6 → 34.0 µm,
  토출 곡면 78 → 64, 토출 평면 95 → 84 µm. 배율 17.991 → 17.929 µm/px. 평면 간극 수준은 더 음수로 이동 (흡입
  평면 중앙값 11 → −69 µm): 베인 경계는 어두운 경계, 부시 경계는 여전히 가장 가파른 기울기라 정의가 섞임 → 부시·
  그루브 경계 정의를 맞추는 것이 다음 단계. y 기준 (베인 뿌리 필렛) 은 보류 (사용자 10-28).
- **2026-10-28 모델 없는 측정 (crank_mode "nominal", 키트 기본)**: 모델 검증에 관측이 모델을 쓰지 않도록 (사용자
  결정) 첫 프레임 = 0°, Δθ = 6 × rpm / fps (rpm 은 폴더 이름 "45Hz 2700 RPM" 등, fps 는 .cihx recordRate). 그루브
  원은 영상 전체 탐색, 부시는 그루브 중심·각 0 에서 시작, y 원점 = 측정 그루브 중심 행정 중간 ↔ CAD 행정 중간.
  44장 (`measure_44f_edges_C0.1_3`): 모델 사용 결과 (`_2`) 와 간극·부시 위치 거의 같음 (간극 RMS 차 8–44 µm,
  토출 곡면은 수동 대비 64 → 47 µm 로 오히려 나음). 공칭 크랭크각은 모델 맞춤 각도와 평균 −12°, SD 5.5° (−19 …
  −3°) 차이 → 모델과 같은 θ 로 비교할 때 위상 오차, e_cy 오차 685 µm RMS. 입력 폴더가 `Pressure condition 2/…`
  로 바뀜; 케이스 탐색을 임의 깊이·Hz 표기로 일반화 (`case_folders`, `rpm_of`). results/제품압력 → Pressure
  condition 2 이동은 10-29 완료 (`results/Pressure condition 2/2700 RPM`; 스크립트 기본 경로도 변경).
- **2026-10-29 영상 평균 형상 (키트 `shape_file`, `field_kit/shapes/r22_image_mean.json`)**: 44장 수동 윤곽 정렬
  평균 + C0.1 = 실제 윤곽. 부시 R 7.925 / 7.891 (CAD 7.972), 평면 휨 105 / 118 µm, 그루브 좌우 원호 R 7.998 /
  7.936 (중심 차 0.165). `bench/pipeline/shapes.py`: 맞춤 윤곽과 간극 둘 다 (CAD 치수 넣으면 gap.py 와 0.05 µm
  안에서 같음, `tests/test_field_shapes.py`). 44장 공칭 크랭크각 (`measure_44f_edges_C0.1_4`) 최소 간극 중앙값:
  흡입 곡면 43, 흡입 평면 90, 토출 곡면 10, 토출 평면 88 µm (CAD 형상 −30 / −69 / −60 / −131; 수동 윤곽 직접
  13 / 71 / −22 / 86); 음수 프레임은 토출 곡면 10장 (최소 −14 µm) 뿐. 경계 응답 groove 2.03 → 2.24, 흡입 2.03 →
  2.37, 토출 4.73 → 7.22 (형상이 영상에 더 잘 맞음). 형상은 같은 44장 수동 윤곽에서 왔으므로 이 기록에는
  순환 검증; 다른 케이스 (같은 압축기) 에 적용해 확인 필요.
