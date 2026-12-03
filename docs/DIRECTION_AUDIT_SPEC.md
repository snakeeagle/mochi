# 힘·모멘트 방향 검증과 좌표 정의 통합 (Claude Code 작업 지침)

> 작성일: 2026-12-03. 대상 폴더: `C:\Users\user\Desktop\mochi_R22`
>
> 목적: 지금까지 사람이 찾아내 고친 방향 오류(회전 방향, 거울 처리, 마찰·응력 부호, 하중 중복)가 **다시 생기지 않게 하는 장치**를 만든다. 장치는 두 가지다.
> 1. **구조:** 좌표·기구학 정의를 `src`의 한 모듈로 모으고, 모든 하중 항을 "누가 누구에게, 어디에" 형식의 장부로 내보낸다.
> 2. **테스트:** 입력값과 무관하게 성립해야 하는 물리 성질 다섯 가지(일률 부호, 에너지 수지, 무질량 막 평형, 거울, 기준계 불변성)와 두 모델 사이의 기구학 일치를 검사한다.
>
> 관련 지침: `docs/INPUT_REGISTRY_SPEC.md`(입력 폴더, `--scan-scripts`). 이 지침은 그 지침의 **0단계와 1단계가 병합된 뒤** 시작한다(9절).
>
> 지킬 것:
> - 파일은 `mochi_R22`와 `mochi-main` 안에서만 찾는다.
> - 1단계(좌표 모듈 통합)와 2단계(하중 장부)는 **결과를 바꾸지 않는다.** 비트 단위 동일성으로 확인한다.
> - 3단계 테스트에서 실패가 나와도 **바로 고치지 않는다.** 실패 목록을 보고하고, 사용자 확인을 받은 항목만 4단계에서 하나씩 고친다.
> - 모델 스위치(`seal_contact`, `curved_shear_moment` 등)와 실험 영상 처리(`bench/`), `film9/reference.py`는 이번 범위 밖이다(10절).

---

## 1. 배경: 지금까지의 방향 오류

### 1.1 원인 세 가지

| 원인 | 내용 |
|---|---|
| (1) 좌표계 | 크랭크각 θ는 시계방향 +, 몸체 자세 φ·φ_k와 홈 둘레각 β는 반시계방향 +로 한 좌표계 안에 섞여 있다. 흡입(IN)·토출(OUT) 조각은 `side = ±1`로 거울 처리한다. 이 규약이 `docs/notation.md`에만 글로 있고, 코드에는 같은 식이 여러 곳에 복사되어 있다(2절) |
| (2) 마찰·응력 방향 | 응력의 부호와 "그 응력이 어느 벽에 주는 힘인가"를 혼동하거나, 어느 벽이 움직이는지(패드 대 러너)를 잘못 잡는 것 |
| (3) 하중 중복 | 같은 표면 구간에 두 출처의 압력(선형 가스압과 유막 압력 등)을 함께 주는 것 |

### 1.2 수정 이력 (`CHANGES.md`)과 이 지침의 테스트

| 날짜 | 오류 | 원인 | 영향 (당시 보고) | 잡았어야 할 테스트 |
|---|---|---|---|---|
| 2026-10-08 | 크랭크 핀 저널 회전 방향: θ 시계, φ 반시계인데 동반 속도·마찰 토크 부호를 같은 방향으로 처리 | (1) | 1800 rpm 시일 법선력 평균 315 → 19.6 N | T1 일률 부호 |
| 2026-10-09 | 저널 π-film 적분 구간을 β ∈ [0, π]로 고정 (쐐기가 뒤집히면 틀림) | (2) | 반경 방향 힘이 바깥으로 | 기존 수치해 비교(`verification.py`)로 잡힘. 이 지침의 5가지 밖 |
| 2026-10-10 | 평면 막: 흡입 조각의 쐐기 부호와 모멘트 거울 누락 | (1) | IN 자세 부호 반전 | T4 거울 |
| 2026-10-12 | 평면 막 쐐기를 패드 좌표에서 풀면서 패드 자신의 속도를 러너 속도로 넘김(`pad_moves`) | (2) | 부시 손실 51.29 → 51.19 W | T5 병진 불변 |
| 2026-10-13 | 덱 부록 벽 전단식: 조각마다 Couette 부호 반대, 이중 음수 | (2) | 문서만 | 문서–코드 대조(범위 밖) |
| 2026-11-23 | 롤러–실린더 시일 마찰 `+μN sgn(v)` (모든 각에서 양의 일) | (2) | 3600 rpm에서 작음 | T1 일률 부호 |
| 2026-11-26 | 곡면 막 Poiseuille 전단을 홈에 반대 부호로 전부 넘김 (Poiseuille 전단은 두 벽에 같은 방향) | (2) | 조각당 약 2 N | T3 무질량 막 평형 |
| 2026-11-26 | 홈 원호 가스압: 젖은 랜드를 막 반력과 챔버 가스로 이중 계산, 홈 바닥에 크랭크 쪽 압력 대신 챔버압 | (3) | 9 자유도 롤러 가스 모멘트 최대 15.5 → 3.8 N·m | T3 장부, T2 가스 일 |
| 2026-12-03 발견 | `scripts/generate_results.py` 7232–7233행 평면 간극 그림에 `wet_offset·γ` 보정 없음 | (1) | 그림만, 약 0.2 µm | T0, `--scan-scripts` (d) |

열려 있는 것: `film9/reference.py`가 블레이드 − 조각 속도를 쐐기에는 맞게 쓰지만, 막 전단과 경계 마찰에는 같은 숫자를 조각 속도로 쓴다(2026-10-12 기록). 범위 밖이지만 T5를 `reference.py`에 적용하면 드러날 것이므로 10절에 남긴다.

---

## 2. 지금 코드에서 같은 정의가 있는 곳 (2026-12-03 기기 코드)

### 2.1 `src`

| 정의 | 위치 |
|---|---|
| 크랭크 핀 O_c = e(sin θ, cos θ)와 미분 | `film9/dynamics.py` 763, 1322, 1493행 / `gt7/bush_contact6.py` 346, 387행 / `common/contact.py` 562행 / `common/journal.py` 857행 / `film9/animation.py` 357행 |
| 홈 중심 O_h, n̂, τ̂, 조각 기준 위치 | `film9/dynamics.py` `evaluate` 안 / `gt7/bush_contact6.py` `roller_pose`, `piece_reference` |
| 면 중심 방향, 곡면·평면 간극, 접근량 δ_k, 기울기 γ_k, 바깥 법선 | `film9/dynamics.py` 800–915행 / `gt7/bush_contact6.py` 445–540행 (주석 "copied from evaluate()") |
| 미끄럼 속도 | film9: `shear_c = φ̇ − φ̇_k`, `entrainment_c`, `flat_slider_film(pad_moves=True)` / gt7: 절점별 `slip_c`, `slip_f`를 따로 유도 |

이미 공유하는 것: `common/geometry.prescribed_state`, `common/rigid_body._reference_attitude`, `rotor_land_interval`, `piece_contour_points`, `uniform_pressure_segment`.

### 2.2 `scripts/`

`INPUT_REGISTRY_SPEC.md` 6.6.2절의 표(14개 파일)가 같은 목록이다. 실험·부품 도면 좌표(`make_marker_order` 등 6개)는 의도적으로 다른 좌표계이므로 옮기지 않는다.

---

## 3. 1단계: 좌표 정의 모듈 `src/mochi/common/frames.py`

### 3.1 담을 것

```python
# 규약 (docs/notation.md 머리말과 같은 내용을 docstring에)
#   월드: 실린더 중심 원점, x = 흡입(IN) 쪽 +, y = 베인·챔버 쪽 +
#   θ: 상사점 0, 시계방향 +.  φ, φ_k, β: 반시계방향 +.  side: IN +1, OUT −1
#   하중은 항상 (받는 몸체, 힘, 그 몸체 기준점에 대한 모멘트)

@dataclass(frozen=True)
class BodyState:                 # 위치·자세·속도·각속도 (기준점: 롤러 O_b, 조각 O_p, 베인 중선, 실린더 O)
    x: float; y: float; phi: float; vx: float; vy: float; omega: float

@dataclass(frozen=True)
class KinematicState:            # 한 순간의 모든 몸체
    theta: float
    rotor: BodyState
    pieces: dict[int, BodyState]          # side -> 조각
    vane: BodyState = BodyState.fixed()   # 지금은 항상 고정. 불변성 테스트(T5)만 바꾼다
    cylinder: BodyState = BodyState.fixed()

def crank_pin(geom, theta, omega) -> tuple[vec, vec, vec]        # 위치, 속도, 가속도
def roller_axes(phi) -> tuple[vec, vec]                          # n̂, τ̂
def groove_centre(rotor: BodyState, lever) -> tuple[vec, vec]    # O_h와 속도
def piece_reference(geom, bush, theta, side) -> tuple[vec, vec, vec]
def face_centre_angle(side, phi_k) -> float                      # (0 or π) + φ_k
def flat_approach(side, x_k, shift) -> float                     # δ_k
def flat_tilt(side, phi_k) -> float                              # γ_k = −side·φ_k
def wet_offset(full_length, wetted_length) -> float
def curved_gap(beta, ecc, clearance) -> array                    # c_c − (e_x cos β + e_y sin β)
def flat_gap(s, clearance, approach, tilt, wet) -> array         # (c_f − (δ − w·γ)) + s·γ
def point_velocity(body: BodyState, point) -> vec
def slip(of: BodyState, relative_to: BodyState, point, tangent) -> float   # "of"면이 "relative_to"면에 대해 미끄러지는 속도
def mirror(state: KinematicState) -> KinematicState              # x → −x, φ → −φ, IN ↔ OUT, θ → −θ, 속도도 같은 변환
def rotate(state: KinematicState, alpha) -> KinematicState       # 전체를 α만큼 강체 회전 (T5)
def translate_velocity(state, u) -> KinematicState               # 모든 몸체 속도에 같은 u를 더함 (T5)
```

- 이름이 곧 규약이다. 특히 `slip(of=..., relative_to=...)`처럼 **누가 누구에 대해 움직이는지를 인자 이름으로 강제**한다. `pad_moves` 같은 호출부 플래그는 이 함수로 대체한다(동작은 같게).
- 모듈은 `geometry`, `rigid_body`보다 아래 층이다(다른 `common` 모듈을 import하지 않는다).

### 3.2 바꿀 곳

- `src`: 2.1절 표의 모든 위치가 `frames`를 import한다. `film9/dynamics.evaluate`, `gt7/bush_contact6.roller_pose / piece_reference / piece_loads`, `common/contact.py` 562행, `common/journal.py` 857행, `film9/animation.py` 357행.
- 하중 계산 함수가 `θ` 대신 `KinematicState`를 받을 수 있게 한다. 기존 호출(θ에서 처방 운동을 만드는 경로)은 `KinematicState.from_orbit(...)`으로 감싸 그대로 둔다. T4, T5가 처방 운동이 아닌 상태(거울상, 회전, 속도 추가)를 넣을 수 있어야 하기 때문이다.
- `scripts/`: `INPUT_REGISTRY_SPEC.md` 6.6.2절의 14개 파일. 단, `generate_results.py` 7232–7233행은 `frames.flat_gap`으로 바꾸면 그림이 달라지므로(`wet_offset·γ` 추가) **따로 커밋**하고 바뀐 값을 보고한다.
- `--scan-scripts` 조건 (d)를 보고 모드에서 실패 모드로 바꾼다.

### 3.3 확인

- 1회전 9 자유도 유막 모델 궤도와 G-T(Greenwood–Tripp 접촉) 7 자유도 정역학 프레임 6장이 **비트 단위로 같다**(`scripts/check_code_move_equivalence.py` 방식).
  - 연산 순서를 유지해 비트 동일을 목표로 한다. 순서 때문에 마지막 자리가 다르면 위치와 이유를 보고하고, 상대 1e-12 안이면 사용자 확인 후 진행한다.
- 같으면 `film9/io.py` `_SAME_PHYSICS_AS`에 새 지문을 연결한다. 물리 지문은 import를 따라 모듈을 모으므로 `frames.py`는 자동으로 포함된다(2026-10-08 기록처럼 빠지는 모듈이 없는지 목록을 출력해 확인한다).
- `pytest` 결과가 이전과 같다.

---

## 4. 2단계: 하중 장부 (load ledger)

두 모델이 **실제로 몸체에 준 하중**을 항목별로 내보내는 진단 함수다. 테스트(T1–T3)는 이 장부만 본다. 하중을 따로 다시 계산하면 장부와 해석이 어긋날 수 있으므로, 장부는 해석 코드가 하중을 더하는 바로 그 자리에서 기록한다.

```python
@dataclass(frozen=True)
class LoadTerm:
    name: str            # 예: "curved_film_pressure", "flat_boundary_friction", "groove_gas_linear"
    source: str          # gas | film_pressure | couette | poiseuille | asperity | friction | seal | journal | damping | inertia
    on: str              # "rotor" | "piece+1" | "piece-1" | "vane" | "cylinder" | "pin"
    partner: str | None  # 반작용을 받는 몸체 (가스는 None)
    force: vec           # 월드 좌표, on 몸체가 받는 힘
    moment: float        # on 몸체 기준점에 대한 모멘트
    segment: tuple[str, float, float] | None   # 표면 구간 ("piece+1:curved", β0, β1) 또는 ("rotor:groove", β0, β1)

film9: integrate_rotor_bush_orbit(..., ledger=callback)      # 프레임마다 list[LoadTerm]
gt7:   Bush6Model.ledger(theta, q, qdot) -> list[LoadTerm]
```

- 몸체별 장부 합 = 해석이 운동방정식에 넣은 합력·합모멘트. 상대 1e-12로 확인한다(장부가 따로 놀지 않는다는 보증).
- 고정 몸체(베인, 실린더)가 받는 반작용도 기록한다. T3에 필요하다.
- 장부 기록 코드는 결과를 바꾸지 않는다. 3.3절과 같은 비트 동일 확인을 한다.

---

## 5. 3단계: 테스트

### 5.1 입력

- 입력은 `inputs/`의 최신 값에 **선언된 덮어쓰기**를 얹어 만든다(`inputs.resolve(case, overrides, reason)`). 검증용 조건은 `tests/audit/cases/*.toml`에 둔다. `inputs/cases/`에는 넣지 않는다.

```toml
# tests/audit/cases/hidden_terms.toml
base = "pc2"
rpm = 3600
reason = "audit: 지금 0이거나 작은 항을 살려 부호 오류를 드러냄"
[overrides]
"contact.gt7.seal_normal_n" = 172.0          # m_r ω² e (0.2697 kg, 3600 rpm, e 4.5 mm)
"parts.roller.cm_offset_tau_m" = 0.05e-3
"lubricant.cavitation_pressure_pa" = 0.1e6
"contact.friction.journal_equivalent" = 0.05
```

| 파일 | 내용 | 쓰는 테스트 |
|---|---|---|
| `base_seer_a.toml`, `base_pc2.toml` | 덮어쓰기 없음, 3600 rpm | 전부 |
| `hidden_terms.toml` | 위 예 | T1, T3, T4, T5 |
| `frictionless.toml` | μ_b = μ_s = μ_j = 0 | T4(궤도) |
| `no_gas.toml` | 모든 압력 = 흡입압 | T2(마찰만) |

- 순간 상태 표본: 기준 케이스 probe에서 크랭크각 12개, 그리고 각 상태에서 위치를 간극의 ±80 % 안에서, 속도를 ω·e 크기로 흔든 상태 5개(난수 시드 고정). 모두 `KinematicState`로 만든다.

### 5.2 테스트 정의

| 이름 | 무엇을 | 판정 | 잡는 원인 |
|---|---|---|---|
| **T0** 기구학 일치 | 같은 `KinematicState`를 film9와 gt7에 넣었을 때 홈 중심, 면 중심 방향, 랜드 구간, 곡면·평면 간극, 법선, 미끄럼 속도가 같다. 남은 스크립트가 `frames`만 쓰는지는 `--scan-scripts` (d)가 맡는다 | 상대 1e-12 | (1) |
| **T1** 항목별 일률 부호 | 장부의 소산 항(경계 마찰, 시일 마찰, 저널 마찰 토크, Couette 전단, Hunt–Crossley 감쇠) 각각에 대해, 두 몸체가 받는 힘·모멘트와 **각 몸체의 실제 속도**로 쌍 일률 P = F_on·v_on + M_on·ω_on + F_partner·v_partner + M_partner·ω_partner를 계산한다. 접촉면의 미끄럼 속도는 쓰지 않는다 | 모든 표본에서 P ≤ 1e-9·\|F\|\|v\| | (2) |
| **T2a** 가스 일 = 지시 일 | 한 바퀴 동안 가스가 롤러와 두 조각에 한 일의 합(베인은 고정이라 일이 0) = 챔버 ∮p dV(`chamber.indicated_work_j`)의 부호 반대 | 0.1 % | (3) |
| **T2b** 한 바퀴 에너지 수지 | 주기 궤도에서 (크랭크 핀이 한 일 + 가스 일) = (장부 소산 항의 합 + 막 점성 소산) + ΔE_k(주기면 0). `no_gas` 케이스에서도 따로 | gt7 0.1 %, film9 0.5 % (막 구적 오차) | (2), (3) |
| **T3a** 무질량 막·접촉 평형 | 경계면마다 (on 힘 + partner 힘 + 막 끝 가스압이 막에 준 힘) = 0, 같은 점에 대한 모멘트도 0. Poiseuille 전단이 두 벽에 같은 방향인 것을 포함 | 접촉·가스 1e-9, 막 1e-4 (격자를 키우면 줄어드는지 함께 보고) | (2), (3) |
| **T3b** 표면 장부 | 몸체 표면(조각 윤곽, 롤러 홈 원호, 베인 측면)의 각 구간이 압력 출처 하나에만 배정된다. 구간의 합 = 윤곽 전체, 겹침 0. 롤러 쪽 랜드 구간과 조각 쪽 랜드 구간이 같다 | 각도 1e-9 rad | (3) |
| **T4a** 법칙 수준 거울 | 모든 하중 함수에 대해 F(mirror(s)) = mirror(F(s)). 마찰을 켠 상태로 한다(시간을 뒤집지 않으므로 마찰도 거울상이 된다). 압력은 흡입 ↔ 압축 교환 | 상대 1e-12 | (1) |
| **T4b** 궤도 수준 거울 | gt7: 기존 `scripts/bush6_validate.py` v2(μ_b = 0, 3프레임)를 테스트로 옮기고 프레임을 12개로 늘림 | 위치 1e-3 µm, 각 1e-3 mrad | (1) |
| **T5a** 병진 불변 | 모든 몸체(베인, 실린더 포함) 속도에 같은 u를 더해도 막·마찰·감쇠 하중이 같다. 쐐기 항과 압착 항이 함께 바뀌어 상쇄되어야 한다 | 상대 1e-10 | (2) |
| **T5b** 회전 불변 | 전체 상태를 α(예: 0.3 rad)만큼 회전하면 힘은 α만큼 회전하고 모멘트는 같다. 가스압은 그대로 | 상대 1e-12 | (1) |

- T5에 필요하므로 베인·실린더 속도를 0이 아닌 값으로 넣을 수 있어야 한다(3.2절). 실제 해석에서는 계속 0이다.
- 이미 있는 검사와의 관계:
  - `films.check_energy_sign`은 정의돼 있지만 `src`에서 부르는 곳이 없다. T1에서 쓴다.
  - G-T 접촉 모델 확인 스크립트 `bush6_validate.py`의 V1–V5 중 테스트로 옮길 수 있는 것은 옮기고, 스크립트는 그 테스트를 부르게 한다.
  - `tests/test_indicated_work.py`는 지시 일의 크기만 본다. T2a는 그것을 하중 쪽과 맞춘다.

### 5.3 파일

```text
tests/audit/
  cases/*.toml
  conftest.py               # inputs.resolve 로 케이스 → 설정, 상태 표본 생성
  test_t0_kinematics.py
  test_t1_power_sign.py
  test_t2_energy.py         # 느림: @pytest.mark.slow (주기 궤도 필요)
  test_t3_balance.py
  test_t4_mirror.py
  test_t5_invariance.py
```

- 실패하는 테스트는 지우거나 판정을 느슨하게 하지 않는다. `@pytest.mark.xfail(strict=True, reason="audit F-xx: ...")`로 표시하고 7절 보고서의 번호를 단다. 고치면 `xfail`이 풀려 통과해야 한다.

---

## 6. 4단계: 수정

- 3단계 보고 뒤, 사용자가 고르는 항목만 한 커밋에 하나씩 고친다.
- 커밋마다 남길 것:
  - 수정 전후 SEER A, PC2 3600 rpm 비교(최소 간극, δφ_r, ε_j, 시일 하중, 부시 손실, 롤러 가스 모멘트)
  - `CHANGES.md` "Fixed —" 항목: 원인 분류 (1)/(2)/(3), 어느 테스트가 잡았는지, 크기
  - `tools/check_inputs.py --results`로 낡은 것으로 잡히는 결과 목록과 다시 돌릴 목록
  - 물리 지문 변경 (`_SAME_PHYSICS_AS`에는 넣지 않는다. 결과가 바뀌었으므로)
- `PHYSICS.md`, `docs/notation.md`에서 해당 식의 부호를 확인하고, 코드와 다르면 같이 고친다.

---

## 7. 보고할 것

1. 1단계: `frames.py` 함수 목록, 바꾼 위치(파일:행, `src`와 `scripts`), 비트 동일성 결과, `_SAME_PHYSICS_AS` 항목, 물리 지문이 포함하는 모듈 목록
2. `generate_results.py` 평면 간극 그림 수정 전후 값
3. 2단계: 장부 항목 이름 목록(모델별), 몸체별 합 일치 결과
4. 3단계: 테스트별 결과표. 실패마다 번호(F-01, …), 케이스, 크랭크각, 크기, 원인 분류 추정, 관련 코드 위치
5. 1.2절 표의 과거 오류 중 하나를 일부러 되살렸을 때(예: 시일 마찰 부호, `pad_moves=False`, 홈 원호 이중 계산) 해당 테스트가 실패하는지. **이 지침의 테스트가 실제로 오류를 잡는지에 대한 증거**이므로 빼지 않는다. 되살린 코드는 커밋하지 않는다
6. 4단계에서 고친 항목과 바뀐 숫자

## 8. 문서

| 파일 | 내용 |
|---|---|
| `docs/notation.md` | 머리말 좌표 규약 옆에 "코드 정의: `mochi.common.frames`" 한 줄 |
| `ARCHITECTURE.md` | `frames` 모듈의 위치(층)와 "좌표·간극·미끄럼 속도는 여기서만 정의" |
| `PHYSICS.md` | 하중 장부와 테스트 T0–T5 한 절 (판정 기준 포함) |
| `AGENTS.md` / `CLAUDE.md` | 한 줄: "새 하중 항은 장부에 기록하고, 좌표·간극 식은 `frames`에서 import" |
| `CHANGES.md` | 단계별 항목 |

## 9. 순서 (두 지침 합쳐서)

1. `INPUT_REGISTRY_SPEC` 0단계(스크립트 정리) → 1단계(값 옮기기) 병합
2. 이 지침 1단계(좌표 모듈) → 2단계(장부). `INPUT_REGISTRY_SPEC` 2단계(기록·점검)는 이와 **병렬로 진행해도 된다.** 단 같은 파일(`film9/dynamics.py`, `gt7/bush_contact6.py`, `film9/io.py`)을 건드리므로 브랜치를 나누고, 병합은 하나씩 하며 병합마다 비트 동일을 다시 확인한다
3. 이 지침 3단계(테스트 작성·실행·보고)
4. 사용자 확인 후 이 지침 4단계와 `INPUT_REGISTRY_SPEC` 3단계를 한 항목씩

## 10. 범위 밖

- `film9/reference.py`(참조기 모델)의 좌표와 부호. 1.2절 끝의 열린 항목은 나중에 T5를 그 모델에 적용해 확인한다
- `bench/`, `field_kit/`의 실험·영상 좌표계
- 덱·발표자료의 식과 코드의 대조
- 모델 스위치와 모델 선택(예: 시일 법선 N_c = 0 가정)
