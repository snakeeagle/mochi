# 입력 설정 폴더(`inputs/`)와 실행 전 점검 (Claude Code 작업 지침)

> 작성일: 2026-12-03. 대상 폴더: `C:\Users\user\Desktop\mochi_R22`
>
> 목적: 물성, 부품 형상, 윤활유, 접촉, 운전 케이스, 격자 같은 **입력값을 저장소 루트의 `inputs/` 한 곳에서만 관리**한다. 모든 결과에 "어떤 입력으로 돌렸는가"를 기록하고, 실행 전에 그 입력이 최신이 아니면 **멈춘다.**
>
> 사용자 결정 (2026-12-03):
> 1. `inputs/`가 **유일한 원본**이다. `src`는 작은 로더로 값을 읽는다. `src`의 지금 상수 이름은 남기되, 값은 로더에서 받는다.
> 2. 실행하려는 입력이나 읽으려는 결과가 최신 값과 다르면 **경고 후 멈춘다.** 일부러 옛 값으로 돌릴 때만 `--allow-stale`로 계속하고, 그 사실을 결과에 기록한다.
> 3. 케이스 정보를 `src`에 넣지 않는다. 케이스는 `inputs/cases/`의 데이터 파일이다.
> 4. 이 작업 전에 지금 쓰지 않는 스크립트 82개를 `archive/scripts/`로 옮긴다(7절 0단계). `generate_results.py`는 남기되 `--scan-scripts` 점검 대상으로 둔다.
> 5. `--scan-scripts`는 숫자 하드코딩뿐 아니라 **좌표·기구학 정의를 스크립트에서 다시 적는 것**도 잡는다(6.6절).
>
> 관련 지침: `docs/DIRECTION_AUDIT_SPEC.md`(좌표 정의 모듈, 하중 장부, 방향 검증 테스트). 그 지침은 이 지침의 0·1단계가 병합된 뒤 시작하고, 이 지침의 2단계와는 병렬로 진행할 수 있다(그 지침 9절).
>
> 지킬 것:
> - 파일은 `mochi_R22`와 `mochi-main` 안에서만 찾는다.
> - **1단계(7절)가 끝날 때 물리 결과는 한 비트도 바뀌면 안 된다.** 값을 옮기기만 하고 고치지 않는다.
> - 값을 바꾸는 수정(7절 3단계)은 1단계 검증을 통과한 뒤에만 한다.
> - 0단계(스크립트 정리)는 파일 이동과 문서 경로 수정만 한다. 물리 코드와 결과는 바뀌지 않는다.
> - `film9/reference.py`(다른 압축기 검증)의 입력은 이번 범위 밖이다(11절).

---

## 1. 지금 상태와 문제

### 1.1 입력이 흩어져 있는 곳 (2026-12-03 기기 코드)

| 종류 | 위치 | 예 |
|---|---|---|
| 재질 E, ν | `common/contact.py` 116–118행 | SKD11 210 GPa / 0.30, SKH51 207 / 0.29, STS 440C 200 / 0.28 |
| 밀도, CAD 질량·관성, 질량중심 | `common/journal.py` 681–691행, `common/rigid_body.py` 60–61, 295–310행 | 7700, 8130, 0.275 kg, 2.11e-4, 6.341 g, −0.074 mm, 크랭크 0.925 mm |
| 형상 | `common/geometry.py` `RotaryGeometry.default()`(36–37행 ID 77, OD 68 mm 등), `SwingBush`(735–738행), `MouthGeometry`, `AxialBands`; `common/journal.py` 66–68행; `common/rigid_body.py` 333–335행(홈 각도); `common/films.py` 57행(축 방향 간극) | 실린더 높이 21 mm, 저널 반경 14.118 mm, 길이 21 mm, 유격 11 µm |
| 윤활유 | `common/oil.py` 64–82, 131–135행; `film9/dynamics.py` 178행(공동 압력); `common/contact.py` 220행(압력-점도 계수) | POE VG32 median, 75 °C → 0.00954 Pa·s |
| 접촉 | `common/contact.py` 76–79, 213–234행; `common/rigid_body.py` 313행(μ_b); `gt7/bush_contact6.py` 81, 85행과 `Bush6Config` 기본값(χ, μ_j, μ_s, F_seal) | σ 0.53 µm, β 10 µm, η 1e10, 상한 5 GPa, μ_b 0.10, μ_j 0.01 |
| 운전 조건 | `common/chamber.py` 50–72행(기본값), `common/rig_conditions.py`(기록만), **`scripts/run_clearance_study.py` `CONDITIONS`**(실제 비교 결과에 쓰임) | 기본 6.3 / 15.2 / 16.0 kgf/cm²A; SEER A 5.73 / 16.06 G; PC2 5.73 / 22.92 G, 크랭크 쪽 압력 4.0 MPa |
| 격자·표본 | `film9/io.py` 245행 `PRODUCTION`, `scripts/run_clearance_study.py` `GRID`, `Bush6Config` 기본값 | 121/81, 연구 242/162, 가스 격자 180 |

### 1.2 이 구조 때문에 생긴 문제 (2026-12-02 점검)

- 운전 조건이 세 곳에 있고 값이 다르다. `apply_rig_condition.py`는 정규식으로 `chamber.py` 소스를 고쳐 쓴다.
- 크랭크 쪽 압력 게이지 보정(16 kgf/cm²G → 1.6704 MPa)이 SEER A 케이스에는 들어갔지만, `chamber.py` 기본값에는 "아직 미적용"이다(`R22_CONDITIONS.md` §9.1).
- 스크립트가 `src`의 값과 다른 입력으로 다시 계산한다.
  - `measure_load_sharing.py`, `bush_grid_convergence.py`: `AsperityParams()` = 두 면 모두 115 GPa. production은 재질에 따라 면별 114.2 / 110.7 GPa다(곡면 SKH51–SKD11, 평면 SKH51–STS 440C; `CHANGES.md` 2026-11-26).
  - `cavitation_reynolds_check.py`: `VISCOSITY = 0.010`(옛 VG68). production은 0.00954 Pa·s다.
  - σ = 0.53 µm와 4σ가 스크립트 8곳 이상에 숫자로 박혀 있다.
- `field_kit/lib/mochi`(2026-10-29 사본)를 실험 비교 스크립트가 import한다.
- 9 자유도 결과 캐시에는 코드 지문만 있고 입력값 기록이 없다. G-T(Greenwood–Tripp 접촉) 7 자유도 `meta.json`에는 접촉 설정과 압력이 있지만 질량, 형상, 입력 버전은 없다.
- 좌표·기구학 정의(크랭크 핀 위치, 홈 중심, 면 중심 방향, 접근량, 기울기, 간극 식)가 `src` 안에서도 한 함수로 모여 있지 않고, `scripts/`에는 그 복사본이 14개 파일에 있다(6.6절 표). 그중 `generate_results.py` 7232–7233행은 이미 `src`와 다르다(평면 간극에 젖지 않은 끝 보정 `wet_offset·γ`가 없음).
- `scripts/` 168개 중 82개는 끝난 일회성 작업이다(덱 패치, 수정 확인 비교, 적분기 연구, 초기 영상 처리). 점검 도구가 이것까지 훑으면 위반 목록이 쓸모없이 길어진다.

---

## 2. 폴더 구조

```text
inputs/
  README.md          규약과 절차 (4절). 한국어
  CHANGELOG.md       입력 변경 기록 (버전마다 한 항목)
  registry.toml      버전, 날짜, 기본 케이스, 파일 목록
  registry.lock      파일 내용 지문 (tools/check_inputs.py --lock 이 씀, 손으로 고치지 않음)
  materials.toml     재질별 E, ν, ρ
  parts.toml         부품 → 재질, CAD 질량·관성, 질량중심
  geometry.toml      실린더, 롤러, 부시, 베인, 저널, 홈, 축 방향 치수
  lubricant.toml     사용 오일, 오일 표, 온도, 공동 압력, 압력-점도 계수
  contact.toml       G–T 돌기 통계, 접촉 짝(재질 조합과 정의), 마찰계수, 시일, G-T 7 모델 가정
  numerics.toml      막 격자, 가스 격자, 표본 수, 회전 수
  cases/
    _template.toml   새 케이스 틀
    chamber_default.toml   지금 chamber.py 기본값 (6.3 / 15.2 / 16.0 kgf/cm²A, n 1.10)
    seer_a.toml
    pc2.toml
    test_2026-10-23.toml   rig_conditions.py 의 기록 (status = "recorded")
  scan_allow.toml    스크립트 점검(6.4절)에서 일부러 허용하는 숫자 목록
```

- 형식은 TOML이다. Python 3.11의 `tomllib`로 읽을 수 있고(`pyproject.toml`의 `requires-python >= 3.11`), 주석을 달 수 있다.
- `inputs/`는 `src` 밖이다. `pyproject.toml`의 패키지 범위는 바꾸지 않는다.

### 2.1 파일 예 (값은 지금 코드 그대로)

```toml
# materials.toml
[SKD11]
youngs_modulus_pa = 210.0e9
poisson = 0.30
density_kg_m3 = 7700.0
source = "Uddeholm Sverker 21 (AISI D2) 데이터시트; 재질 확인 사용자 2026-11-26"

[SKH51]
youngs_modulus_pa = 207.0e9   # 자료 범위 200–207 GPa
poisson = 0.29
density_kg_m3 = 8130.0
source = "SB Specialty Metals / MakeItFrom (AISI M2); 재질 확인 사용자 2026-11-26"

[STS440C]
youngs_modulus_pa = 200.0e9
poisson = 0.28
source = "Upmet / MakeItFrom; 실린더·베인 재질 확인 사용자 2026-11-26"

[CAD_DEFAULT]
density_kg_m3 = 7850.0
source = "CAD 기본 재질 밀도 (CAD 질량·관성의 기준)"
```

```toml
# parts.toml
[roller]
material = "SKD11"
cad_mass_kg = 0.275
cad_polar_inertia_kg_m2 = 2.11e-4      # 보어 중심 O_b 기준
cad_density = "CAD_DEFAULT"
cm_offset_n_m = -0.074e-3
cm_offset_tau_m = 0.0
check_mass_kg = 0.2697                 # 로더가 계산값과 대조 (4.3절)
source = "CAD (사용자 2026-11-26); 질량중심 방향 −n̂ 은 가정 (CAD에 방향 정보 없음)"

[bush_piece]
material = "SKH51"
cad_mass_kg = 6.341e-3
cad_density = "CAD_DEFAULT"
check_mass_kg = 6.567e-3

[crank]
material = "미정"
cm_radius_m = 0.925e-3                 # 기록용, 계산에 쓰지 않음

[cylinder]
material = "STS440C"

[vane]
material = "STS440C"
```

```toml
# contact.toml
[asperity]
roughness_m = 0.53e-6          # 합성 RMS, Ra 0.3 µm 설계 기준
summit_radius_m = 10.0e-6
summit_density_per_m2 = 1.0e10
pressure_cap_pa = 5.0e9        # G-T 7 절점 압력 상한

[pairs.bush_curved]            # 부시 곡면 ↔ 롤러 홈
a = "SKH51"
b = "SKD11"
definition = "gt"              # 1/E' = Σ(1−ν²)/E
check_e_prime_pa = 114.2e9

[pairs.bush_flat]              # 부시 평면 ↔ 베인
a = "SKH51"
b = "STS440C"
definition = "gt"
check_e_prime_pa = 110.7e9

[pairs.seal]                   # 롤러 ↔ 실린더
a = "SKD11"
b = "STS440C"
definition = "hertz"           # E' = 2/Σ(1−ν²)/E
check_e_prime_pa = 223.7e9

[friction]
bush_boundary = 0.10
journal_equivalent = 0.01      # G-T 7 의 μ_j
seal = 0.10

[seal]
palmgren_base_coeff = 3.84e-5  # 베어링강 실험식; R22 계수는 E' 비로 로더가 계산
pressure_viscosity_coeff_per_pa = 15.0e-9

[gt7]
hunt_crossley_chi_s_per_m = 300.0
seal_normal_n = 0.0            # 가정: F_seal = 0 (발표자료 6쪽; Yanagisawa 1982, Kim 2025)
load_threshold_n = 1.0
```

```toml
# cases/pc2.toml
label = "Pressure condition 2"
status = "active"              # active | recorded | retired
suction_kgf_cm2_g = 5.73
discharge_kgf_cm2_g = 22.92
recess_pa = 4.0e6              # 지금 스크립트 값 그대로. 절대/게이지 표기를 R22_CONDITIONS.md 와 대조해 보고
polytropic_exponent = 1.09
speeds_rpm = [2700, 3000, 3600]
source = "scripts/run_clearance_study.py CONDITIONS (2026-11-03) 에서 옮김"
```

- 형상, 윤활유, 격자도 같은 방식이다. **필드 이름은 지금 `src`의 dataclass 필드 이름과 상수 이름을 그대로 쓴다.** 그래야 옮긴 뒤 대조가 쉽다.

---

## 3. 로더: `src/mochi/common/inputs.py`

`src`에 새로 넣는 유일한 모듈이다. 값은 들어 있지 않고, 읽고 검사하고 파생값을 계산한다.

```python
@dataclass(frozen=True)
class Inputs:
    version: str            # registry.toml 의 version
    digest: str             # 정규화한 내용의 sha256 앞 12자리 (4.2절)
    materials: ...
    parts: ...
    geometry: ...
    lubricant: ...
    contact: ...
    numerics: ...
    cases: dict[str, Case]
    default_case: str

def current() -> Inputs: ...                  # 한 번 읽고 캐시
def resolve(case: str | None = None, overrides: dict[str, float] | None = None,
            reason: str = "") -> Resolved: ...   # 케이스 + 선언된 덮어쓰기 적용
```

- **폴더 찾기:** 환경변수 `MOCHI_INPUTS`가 있으면 그 경로, 없으면 이 파일에서 위로 올라가며 `inputs/registry.toml`이 있는 첫 폴더. 못 찾으면 바로 오류로 멈춘다. 기본값으로 조용히 넘어가지 않는다.
- **검사:** 필수 필드, 단위 접미사(`_pa`, `_m`, `_kg`, `_deg`, `_c`), 양수 조건, 재질·짝 참조가 있는지.
- **파생값:** 면별 E′(정의에 따라), R22 시일 Palmgren 계수, 재질 밀도비로 보정한 질량·관성, 오일 온도에서의 점도·밀도. `check_*` 값이 있으면 상대오차 1e-3 안에서 대조하고, 벗어나면 멈춘다. 입력을 잘못 고쳤을 때 잡기 위한 장치다.
- **`src`의 기존 상수:** 이름은 그대로 두고 값만 로더에서 받는다. 예:
  ```python
  # common/contact.py
  _IN = inputs.current()
  E_PRIME_BUSH_ROLLER_PA = _IN.contact.pairs["bush_curved"].e_prime_pa
  BUSH_CURVED_ASPERITY = AsperityParams(reduced_modulus_pa=E_PRIME_BUSH_ROLLER_PA, ...)
  ```
  재질 E·ν, 밀도, CAD 값, 형상 기본값, 오일, 마찰계수, 공동 압력, 기본 압력이 모두 이렇게 바뀐다.
- **로더로 옮기지 않는 것:**
  - 단위 변환과 수학 상수(`MM`, `FULL_TURN_RAD`, `KGF_PER_CM2_PA`)
  - 알고리즘 허용오차(`SEALING_GAP_TOLERANCE_M` 등)
  - G–T 적분 피팅 상수(코드의 일부)
  - `PRODUCTION`의 모델 스위치(`seal_contact`, `curved_shear_moment` 등). 방법론이므로 `src`에 남긴다. 격자와 표본 수만 `numerics.toml`로 옮긴다.
  - 강–강 일반값(`DEFAULT_REDUCED_MODULUS_PA` 115 GPa, `REDUCED_MODULUS_PA`, `PALMGREN_LINE_CONTACT_COEFF`)은 `reference.py`용이라 `src`에 남긴다.

---

## 4. 규약 (`inputs/README.md`에 그대로 쓴다)

### 4.1 값 하나하나

- 키 이름에 단위를 붙인다. SI 단위가 기본이고, 도면·데이터시트 단위(kgf/cm²G 등)는 키 이름에 그대로 밝힌다.
- 표(`[...]`)마다 `source`를 둔다: 도면 번호, CAD, 데이터시트, "사용자 확인 YYYY-MM-DD".
- 가정으로 정한 값(F_seal = 0, 질량중심 방향 등)은 `source`에 "가정"이라고 쓰고 근거를 적는다.
- 파생값은 저장하지 않는다. 사람이 확인할 값은 `check_*`로만 둔다.

### 4.2 버전과 지문

- `registry.toml`의 `version`은 `YYYY.MM.DD-n` 형식이다.
- `registry.lock`에는 `inputs/`의 모든 TOML을 정규화(키 정렬, 숫자 표기 통일, 주석 제외)한 sha256이 들어 있다. `tools/check_inputs.py --lock`만 이 파일을 쓴다.
- `--lock`은 `CHANGELOG.md`에 새 `version` 항목이 없으면 거절한다.

### 4.3 절차

**물성이나 형상을 고칠 때**
1. 해당 TOML의 값과 `source`를 고친다. `check_*`가 있으면 같이 고친다.
2. `registry.toml`의 `version`을 올린다.
3. `CHANGELOG.md`에 항목을 쓴다: 날짜, 바뀐 키, 이전 값 → 새 값, 이유, 근거.
4. `python tools/check_inputs.py --lock`
5. `python tools/check_inputs.py --results`로 이제 낡은 결과 폴더 목록을 본다. 다시 돌릴지 정한다.

**케이스를 추가할 때**
1. `cases/_template.toml`을 복사해 `cases/<이름>.toml`을 만들고, `status = "active"` 또는 `"recorded"`로 둔다.
2. 2–4번은 위와 같다. 케이스만 추가하면 이미 있는 결과는 낡지 않는다(6.3절).

**기본 케이스를 바꿀 때**
- `registry.toml`의 `default_case`만 바꾼다. `src` 소스를 고쳐 쓰지 않는다. `apply_rig_condition.py`는 이 절차로 대체되어 없어진다(7절).

---

## 5. 결과에 남길 기록 (stamp)

모든 결과에 같은 형식의 `inputs` 블록을 남긴다.

```json
"inputs": {
  "version": "2026.12.03-1",
  "digest": "a1b2c3d4e5f6",
  "case": "pc2",
  "overrides": {"contact.friction.bush_boundary": 0.05},
  "override_reason": "민감도: μ_b",
  "stale_allowed": false,
  "resolved": {
    "lubricant": {"oil": "POE_VG32_MEDIAN", "temperature_c": 75.0,
                  "viscosity_pa_s": 0.009535, "density_kg_m3": 949.2,
                  "cavitation_pressure_pa": 0.0},
    "contact": {"sigma_m": 5.3e-7, "beta_m": 1e-5, "eta_per_m2": 1e10,
                "e_prime_pa": {"bush_curved": 1.1418e11, "bush_flat": 1.1071e11, "seal": 2.2368e11},
                "mu": {"bush_boundary": 0.05, "journal_equivalent": 0.01, "seal": 0.10},
                "cap_pa": 5e9, "seal_palmgren_coeff": 3.96e-5},
    "case": {"suction_pa": 663246.0, "discharge_pa": 2346700.0, "recess_pa": 4.0e6,
             "polytropic_exponent": 1.09, "rpm": 3600},
    "parts": {"roller_mass_kg": 0.2697, "bush_piece_mass_kg": 0.006567, "roller_cm_offset_m": [-7.4e-5, 0.0]},
    "geometry_digest": "...",
    "numerics": {"n_beta": 121, "n_s": 81, "grid_samples": 180}
  }
}
```

- **`resolved`는 실행이 실제로 쓴 값에서 만든다.** 로더 값을 그대로 복사하면 안 된다. 예: 9 자유도는 `integrate_rotor_bush_orbit` 안에서 고른 `asperity_curved`, `asperity_flat`, 점도에서 만들고, G-T 7은 `Bush6Config`에서 만든다. 그래야 스크립트가 다른 값을 몰래 넘겼을 때 드러난다.
- 남길 곳:
  - 9 자유도: 결과 캐시 행(`film9/io.py` `load_cache`/저장 함수), `film_probe` 기록, 궤도 결과 객체
  - G-T 7: `meta.json` (지금 `config` 옆에)
  - 보고서 스크립트의 `summary.json`
- **probe 기록에 실제로 쓴 매개변수를 넣는다.** 특히 면별 G–T 매개변수와 점도. 다시 계산하는 스크립트(`measure_load_sharing.py`, `bush_grid_convergence.py`, `fluctuation_diag.py`, `inertia_map_q.py`, `cavitation_reynolds_check.py`)는 매개변수를 직접 만들지 말고 probe의 값을 쓰게 한다.

---

## 6. 실행 전 점검 (preflight)

### 6.1 API

```python
inputs.verify_run(resolved: dict, *, declared: Resolved, allow_stale: bool, label: str) -> None
inputs.verify_results(paths: list[Path], *, allow_stale: bool) -> None
class StaleInputError(RuntimeError): ...
```

- 공통 명령행 인자 도우미 `inputs.add_cli_args(parser)`를 둔다: `--case`, `--allow-stale`.
- `integrate_rotor_bush_orbit`와 `solve_static_orbit` / `solve_dynamic_orbit`(G-T 7)은 **계산 시작 전에** `verify_run`을 부른다. 스크립트가 잊을 수 없게 하려는 것이다.
- 결과를 읽어 그림이나 표를 만드는 스크립트는 읽기 전에 `verify_results`를 부른다.

### 6.2 멈추는 경우 세 가지

1. **입력 폴더 자체가 잠금과 다르다.** 내용 지문 ≠ `registry.lock`이면, 값을 고쳤는데 버전과 CHANGELOG를 갱신하지 않은 것이다.
2. **실행이 쓰려는 값이 최신 입력 + 선언된 덮어쓰기와 다르다.** 상대오차 1e-9 넘게 다른 항목이 하나라도 있으면 멈춘다. 선언하지 않은 덮어쓰기(`AsperityParams()` 같은 기본값 생성, 박아 둔 점도)가 여기서 걸린다.
3. **읽으려는 결과의 `inputs` 기록이 최신과 다르다.** 기록이 없는 옛 결과는 "기록 없음"으로 보고 같은 취급을 한다.

**테스트의 덮어쓰기:** 테스트도 같은 규칙을 따른다. 검증용 조건(마찰 끄기, 지금 0인 항 살리기, 흡입·토출 교환 등)은 `tests/audit/cases/*.toml`에 "기준 케이스 + 덮어쓰기 + 이유"로 두고 `inputs.resolve(case, overrides, reason)`로 읽는다. 선언된 덮어쓰기이므로 점검을 통과한다. 이 파일들은 `inputs/`에 넣지 않으므로 버전, CHANGELOG, lock과 무관하다(`DIRECTION_AUDIT_SPEC.md` 5.1절).

### 6.3 무엇이 "다르다"인가

- 케이스 파일이 추가되기만 했으면, 다른 케이스로 돌린 결과는 낡지 않는다.
- 결과가 쓴 케이스의 값, 또는 케이스와 무관한 파일(materials, parts, geometry, lubricant, contact, numerics)의 해당 값이 바뀌었으면 낡은 것이다.
- 비교는 `resolved`의 값끼리 한다. 버전 문자열만 비교하지 않는다. 그래서 상관없는 항목을 고쳐도 결과가 괜히 낡은 것으로 잡히지 않는다.

### 6.4 메시지 형식 (한국어)

```text
[입력 점검] 멈춤: 최신 입력과 다른 값 3개 (inputs 2026.12.03-1)
  항목                              이 실행/결과        최신 입력          바뀐 버전
  contact.e_prime_pa.bush_flat      115.0 GPa          110.7 GPa         2026.11.26-1
  contact.e_prime_pa.bush_curved    115.0 GPa          114.2 GPa         2026.11.26-1
  lubricant.viscosity_pa_s          0.010              0.009535          2026.10.21-1
  출처: scripts/measure_load_sharing.py (선언되지 않은 덮어쓰기)
  일부러 옛 값으로 돌리려면 --allow-stale 을 붙이세요. 결과에 stale_allowed = true 로 기록됩니다.
```

- "바뀐 버전"은 `CHANGELOG.md`에서 그 키가 마지막으로 바뀐 항목을 찾아 적는다.
- `--allow-stale`로 계속하면 `inputs.stale_allowed = true`와 다른 항목 목록을 결과에 남긴다. 그림을 만드는 스크립트는 그림 설명 줄에 "옛 입력" 표시를 붙인다.

### 6.5 도구: `tools/check_inputs.py`

| 명령 | 하는 일 |
|---|---|
| (인자 없음) | 폴더 검사: 형식, 참조, `check_*` 대조, 잠금 일치 |
| `--lock` | 잠금 갱신 (CHANGELOG 항목 필수) |
| `--results [폴더]` | `results/` 아래 모든 `meta.json`, `summary.json`, 캐시의 `inputs` 기록을 최신과 비교해 낡은 결과 목록을 출력 |
| `--scan-scripts` | `scripts/`를 훑어 6.6절의 조건 (a)–(f)를 보고. `--strict`이면 위반이 있을 때 종료 코드 1 |

### 6.6 `--scan-scripts` 조건

대상은 `scripts/*.py`다. `archive/`와 `field_kit/`은 훑지 않는다. 일부러 둔 것은 `inputs/scan_allow.toml`에 파일, 행 패턴, 조건, 이유를 적어 허용한다.

| 조건 | 잡는 것 | 방법 |
|---|---|---|
| (a) 입력값 숫자 | 레지스트리 값과 같은 숫자 리터럴: σ 0.53e-6, 4σ, 점도 0.010 / 0.009535, E′ 115e9 / 114.2e9 / 110.7e9, μ 0.10 / 0.01, 케이스 압력, 밀도, 질량. **mm 단위 형상값도 대조한다**(e 4.5, ℓ_g 25.0, c_c 28.5 µm, R_p 7.972, w_v 7.998, 저널 Ø28.236 등). 스크립트가 mm로 박아 둔 경우가 많기 때문이다 | AST(Abstract Syntax Tree, 파이썬 구문 트리)의 숫자 상수를 레지스트리 값의 SI·mm·µm 표현과 상대 1e-6으로 대조 |
| (b) 기본값 생성자 | R22 전용 값이 있는데 기본값으로 만드는 것: `AsperityParams()`, `RotaryGeometry()`(`.default()` 아님) 등 | AST 호출 이름 |
| (c) 금지 import | `mochi_legacy`, `archive.*`, `field_kit/lib`를 `sys.path`에 넣는 코드, `archive/scripts/`의 모듈 | AST import + `sys.path` 조작 문자열 |
| (d) 좌표·기구학 재정의 | 아래 6.6.1절 패턴 | AST 패턴 + 정규식 (정규화한 소스) |
| (e) 목록에 없는 스크립트 | `scripts/INDEX.md`에 없는 `scripts/*.py` | 파일 목록 대조 |
| (f) 낡은 모듈 경로 | 2026-11-27 분리 전 경로(`mochi.dynamics`, `mochi.geometry` 등 `mochi.common/film9/gt7` 밖의 `mochi.*`) | AST import |

#### 6.6.1 조건 (d)의 패턴

| 이름 | 잡는 꼴 (변수 이름은 달라도 같은 구조면 잡는다) |
|---|---|
| `pin` | `e·sin(θ)`와 `e·cos(θ)`를 한 튜플·배열에 넣는 것 (크랭크 핀 / 보어) |
| `groove` | `ℓ·cos(φ)`, `ℓ·sin(φ)`를 보어 위치에 더하는 것 (홈 중심) |
| `arc_center` | `(0 if side > 0 else π) + φ_k` |
| `approach`, `tilt` | `shift − side·x`, `−side·φ` |
| `curved_gap` | `c − (e_x cos β + e_y sin β)` |
| `flat_gap` | `c_f − (δ − w·γ) + s·γ` 및 `(c_f − δ) − side·s·φ` |
| `slider_crank` | `e cos θ + √(ℓ² − e² sin² θ)` (처방 운동의 홈 높이) |
| `film_force` | `∫ p cos β`, `∫ p sin β` 꼴의 막 압력 적분으로 힘을 만드는 것 |

- 이 정의들이 있어야 할 곳은 `src`의 좌표 정의 모듈 하나다(이름 예: `mochi.common.frames`; 만드는 일은 별도 지침 `DIRECTION_AUDIT_SPEC.md`).
- **그 모듈이 생기기 전까지 (d)는 보고만 하고 `--strict`에서도 실패로 세지 않는다.** 모듈이 생기면 실패로 바꾼다.
- 의도적으로 다른 좌표계는 `scan_allow.toml`에 `frame = "reference"`(참조기 모델) 또는 `frame = "rig"`(실험·부품 도면 좌표)로 허용한다. 대상: `make_marker_order.py`, `make_offset_contour_order.py`, `make_vane_lines_order.py`, `ws_case.py`, `ws_flatplate_case.py`, `rig_shape_consistency.py`. 이유 칸에 "어느 좌표계인지, 모델 좌표와 어떻게 바뀌는지"를 적는다.

#### 6.6.2 검출기 확인용 기대 목록 (0단계 뒤 남는 스크립트, 2026-12-03 기기 코드)

검출기를 만든 뒤 아래가 **모두** 잡히는지 확인한다(누락 0). 이 목록은 `tests/test_scan_scripts.py`의 기대값이다.

| 파일:행 | 패턴 |
|---|---|
| `bush6_compare.py` 181–211 | pin, groove, arc_center, approach, tilt, curved_gap |
| `bush6_contact.py` 185–186 | pin + groove (기준 홈 중심) |
| `bush6_validate.py` 126, 245, 283, 304–321 | groove, arc_center, approach, curved_gap, flat_gap |
| `fluctuation_analysis.py` 194–207, 221–222 | pin + groove, arc_center, approach, tilt, curved_gap |
| `film_pressure_snapshot.py` 294–297 | pin, n̂ |
| `generate_results.py` 870, 3726, 7123–7125, 7198–7200, 7232–7233, 7333, 7478, 7837 | pin, groove, arc_center, curved_gap, flat_gap(**`src`와 다름**) |
| `predict_speed_sweep.py` 85–86, `oil_pocket_dynamic.py` 55–57 | pin + groove |
| `chamber_pressure_gif.py` 103, `reconstruct_curved_clearance.py` 116 | arc_center, curved_gap |
| `exp_phase_check.py` 20–24, `gap_error_budget.py` 51–59, `exp_bush_y_check.py` 18–33 | slider_crank, (a) 숫자 4.5 / 25.0 / 28.5 / 47° |
| `cavitation_reynolds_check.py` 110–120 | film_force |

- 막 압력을 다시 푸는 스크립트들(`measure_load_sharing`, `inertia_map_q`, `fluctuation_diag`, `film_flow_field` 등)은 전단·동반 속도를 probe에서 받으므로 (d)에 걸리지 않아야 한다. 걸리면 검출기 오탐이다.

---

## 7. 옮기기와 고치기

### 0단계: 스크립트 정리 (사용자 결정 2026-12-03)

`scripts/`의 82개를 `git mv`로 `archive/scripts/<묶음>/`에 옮긴다. **내용은 고치지 않는다**(import 경로도 그대로). 옮긴 파일은 실행 보장 대상이 아니다.

| 묶음 (폴더) | 파일 |
|---|---|
| `A_deck` (18): 끝난 발표자료 패치와 옛 덱 생성기 | `apply_pifilm_deck`, `apply_review_v3`, `apply_review_v4`, `add_quasi1d_equations_p3`, `update_slide29_void`, `recolor_ob_black`, `make_improvement_slides`, `make_bdf_stiffness_slide`, `compare_journal_sign_deck`, `merged_deck_figures`, `mathtype_ole`, `make_model_overview_deck`, `make_swing_bush_deck`, `make_stage5_figures`, `make_polytropic_slide`, `stepped_vane_domain_figure`, `journal_finite_vs_short`, `make_daikin_model_deck` |
| `B_fix_checks` (11): 수정 직후 한 번 돌린 비교 | `seal_sign_fix_run`, `seal_sign_fix_compare`, `compare_flat_tilt_fix`, `compare_journal_sign`, `groove_gas_compare`, `groove_gas_moment_compare`, `groove_land_mismatch`, `bush6_grid_check`, `bush6_contact_2700`, `chamfer_boundary_compare`, `chamfer_boundary_recheck` |
| `C_integrator` (14): 10월 적분기·수치 연구 | `explicit_integrator_study`, `explicit_capture`, `compare_integrators`, `make_integrator_deck`, `make_integrator_figures`, `_film_probe`, `bdf_one_step_amplification`, `bdf_stiffness_compressor`, `make_bdf_stiffness_figures`, `rtol_convergence`, `step_size_study`, `run_crank_bench`, `crank_bench_report`, `run_orbit_sweep` |
| `D_image_early` (39): `ws_*` 이전의 영상·보정 처리 | `vane_bow_frames`, `vane_dark_frame`, `vane_dark_trim`, `vane_edge_frame`, `vane_fillet_y`, `vane_fit_frame`, `vane_knee_frame`, `vane_method_repeat`, `vane_zoom_frame`, `blue_contour_analysis`, `dark_band_gaps`, `discharge_edges_testshot`, `grid_dots_calibration`, `make_blue_contour_decks`, `make_bush_repeat_slide`, `make_contour_check_deck`, `make_image_shapes`, `make_patch_vs_edge_deck`, `make_visualisation_deck`, `negative_gap_gif`, `scale_third_bush`, `scale_vane_groove`, `flat_datum_eval`, `flat_datum_vs_rig`, `flat_datum_w`, `flat_line_check`, `final_bush_compare`, `microscope_grid_calib`, `microscope_vs_rig_tilt`, `template_vs_microscope_png`, `width_calib_radius_check`, `ref_length_w`, `roller_groove_w_datum`, `rig_groove_edge`, `make_align_tool_data`, `gap_map_gif`, `run_chamfer_case`, `run_chamfer_case_ckpt`, `make_chamfer_gap_deck` |

**옮기기 전 확인 (하나라도 걸리면 그 파일은 옮기지 말고 보고)**
- 남는 `scripts/`, `tests/`, `src/`, `bench/`가 옮길 파일을 import하지 않는다. 2026-12-03 분석에서는 아래 5개가 걸려 목록에서 이미 뺐다. 이 다섯은 `scripts/`에 남는다.
  - `bush_contour_merge`, `chamfer_band`, `chamfer_w_map` (← `ws_case.py`)
  - `flat_datum_rebuild`, `flat_datum_place` (← `ws_flatplate_case.py`)
- 테스트가 import하는 스크립트(`measure_load_sharing`, `validate_reference_bush`, `build_field_kit`, `generate_results`, `make_review_deck`, `inertia_map_q`)는 목록에 없다. 다시 확인한다.
- 문자열 경로로 부르는 경우도 찾는다(`subprocess`, `runpy`, `"scripts/xxx.py"`).

**옮긴 뒤**
- `archive/scripts/README.md`에 묶음별 이유, 날짜, 근거 문서, 다시 돌리는 방법(필요한 `PYTHONPATH`)을 적는다.
- 이 파일들을 실행 방법으로 안내하는 문서는 경로를 `archive/scripts/...`로 고친다: `docs/DRAFT_REVIEW_v4.md`, `docs/EXP_IMAGE_ANALYSIS_SUMMARY.md`, `docs/explicit_integrator_study_2026-10.md`, `docs/notation.md`(bdf 두 줄), `R22_CONDITIONS.md`(영상 처리 6개). `CHANGES.md`의 지난 항목은 이력이므로 고치지 않는다.
- `tools/bush_align/README.md`가 `make_align_tool_data`를 가리키면 경로를 고친다. `align_data.js`는 그대로 둔다.
- `ruff check .`가 `archive/scripts`에서 새로 실패하면 `pyproject.toml`에 `extend-exclude = ["archive/scripts"]`를 넣는다. 다른 설정은 바꾸지 않는다.
- `scripts/INDEX.md`를 만든다: 남은 86개 각각의 한 줄 목적, 주 입력(케이스, 캐시, probe, 실험 자료), 주 출력, 상태(`active` / `check`). `generate_results.py`는 `check`로 표시하고 "좌표 정의 복사본 다수, `mochi_legacy` 의존, `tests/test_orbit_configuration.py`가 import"라고 적는다.
- 확인: `pytest` 결과가 옮기기 전과 같다(실패하던 테스트 목록 포함). 남은 스크립트마다 `python -c "import ast; ast.parse(...)"`와 `PYTHONPATH=src:scripts python -c "import <name>"`가 옮기기 전과 같은 결과를 낸다.
- 커밋 하나: "Archive 82 finished scripts (decks, fix checks, integrator study, early image pipeline)".

### 1단계: 값 옮기기 (결과 불변)

- 1.1절 표의 값을 모두 `inputs/`로 옮기고, 로더와 `src` 상수 연결을 만든다.
- **케이스 값은 지금 스크립트 값 그대로** 옮긴다. `chamber_default.toml`의 크랭크 쪽도 지금 코드 값(16.0 kgf/cm²A)이다. 게이지 보정은 3단계에서 사용자 확인 후에 한다.
- `scripts/run_clearance_study.py`의 `CONDITIONS`, `GRID`는 로더에서 읽는 얇은 함수로 바꾼다. 이름은 남겨서 import하는 스크립트가 깨지지 않게 한다.
- `common/rig_conditions.py`의 기록은 `cases/`로 옮기고(`status = "recorded"`), 모듈은 로더를 부르는 얇은 호환층으로 남긴다.
- 검증:
  - 1회전 궤도와 G-T 정역학 프레임 몇 장이 **비트 단위로 같아야 한다.** `scripts/check_code_move_equivalence.py`와 같은 방식이다.
  - 같으면 `film9/io.py` `_SAME_PHYSICS_AS`에 새 지문을 옛 지문으로 연결한다. 기존 캐시가 그대로 유효해진다.

### 2단계: 기록과 점검

- 5절의 기록과 6절의 점검을 넣는다.
- 물리 지문(`physics_fingerprint`)에 입력 지문을 합친다. 케이스와 무관한 파일만 포함하고, 케이스와 격자는 행 기록으로 비교한다.
  - **이것을 빠뜨리면 안 된다.** 값이 `src` 밖으로 나가면 지금의 소스 해시는 입력이 바뀌어도 변하지 않고, 낡은 캐시가 유효한 것처럼 보인다.
- `apply_rig_condition.py`를 없애고 `default_case` 절차(4.3절)로 바꾼다. `R22_CONDITIONS.md`는 설명 문서로 남기되, 값은 `inputs/cases/`를 가리키게 한다.

### 3단계: 드러난 어긋남 고치기 (결과가 바뀜, 하나씩)

| 항목 | 수정 | 바뀌는 결과 |
|---|---|---|
| `measure_load_sharing.py`, `bush_grid_convergence.py` | probe에 기록된 면별 G–T 매개변수 사용 | 하중 분담 그림, 격자 수렴 표의 돌기 몫 (1–4 %) |
| `cavitation_reynolds_check.py` | 점도를 probe 값으로 | 공동 비교 결과 |
| σ, 4σ 숫자를 박아 둔 스크립트 8곳 이상 | 로더 값 사용 | 그림 문턱선 (값은 같음) |
| `make_review_deck.py` G–T 피팅 상수 | `common/contact.py`에서 import | 없음 |
| `chamber_default` 크랭크 쪽 압력 게이지 보정 | **사용자 확인 후에만.** `R22_CONDITIONS.md` §9.1 | production 기본 궤도 전체 |

- 각 항목은 따로 커밋하고, `--results`로 낡은 결과 목록을 보고한다.

### 4단계: field kit

- `scripts/build_field_kit.py`가 `inputs/` 사본과 잠금을 `field_kit/lib/inputs/`에 함께 넣게 한다. kit의 실행도 같은 기록을 남긴다.
- 저장소 쪽에서 kit 결과를 읽는 스크립트(`ws_*`, `rig_*`, `gap_map_gif.py`, `run_chamfer_case.py`, `bush6_validate.py`의 kit orbit 항목)는 `verify_results`로 점검한다. 지금 kit(2026-10-29)은 곧바로 낡은 것으로 잡힐 것이다. 다시 만들지는 사용자에게 묻는다.
- `generate_results.py`의 `mochi_legacy` 의존은 `--scan-scripts` 결과에 올리고, 처리 방법을 사용자에게 묻는다.

---

## 8. 테스트

| 파일 | 내용 |
|---|---|
| `tests/test_inputs_loader.py` | 폴더 검사 통과; 면별 E′ 114.2 / 110.7 / 223.7 GPa; 질량 0.2697 kg, 6.567 g; 점도 0.009535 Pa·s; `check_*`가 틀리면 멈춤; 폴더를 못 찾으면 멈춤 |
| `tests/test_inputs_digest.py` | 주석·키 순서만 바꾸면 지문 불변, 값 하나 바꾸면 변함; 잠금 불일치 시 `StaleInputError` |
| `tests/test_inputs_preflight.py` | 선언 안 한 덮어쓰기(예: `AsperityParams()`)로 9 자유도 평가를 시작하면 멈춤; 선언하면 통과하고 기록됨; `--allow-stale`이면 계속하고 `stale_allowed = true`; 기록 없는 옛 결과를 읽으면 멈춤 |
| `tests/test_inputs_equivalence.py` | 1단계 비트 동일성 (느리면 `@pytest.mark.slow`) |
| `tests/test_scan_scripts.py` | 6.6.2절 기대 목록이 모두 잡힘(누락 0); probe 재생 스크립트는 (d)에 안 걸림; 작은 가짜 스크립트로 (a)–(f) 각각 한 번씩 걸림; `scan_allow.toml`로 허용하면 빠짐; `INDEX.md`에 없는 파일이 (e)로 걸림 |
| 기존 테스트 | 모두 통과. 실패하는 기존 4개의 상태가 바뀌면 보고 |

---

## 9. 문서

| 파일 | 내용 |
|---|---|
| `inputs/README.md` | 4절 규약과 절차, 6.4절 메시지 예, 자주 하는 작업 세 가지(물성 수정, 케이스 추가, 기본 케이스 변경) |
| `inputs/CHANGELOG.md` | 첫 항목 `2026.12.03-1`: "src 상수에서 옮김, 값 변화 없음". 그 위에 지금까지의 입력 변경을 거슬러 기록: 2026-10-21 오일 변경(VG68 0.010 → POE VG32 median), 2026-11-26 재질 질량·면별 E′·질량중심, 2026-11-26 F_seal = 0. `CHANGES.md`에서 날짜와 근거를 옮긴다 |
| `ARCHITECTURE.md` | "입력은 `inputs/`, `src`는 `common/inputs.py`로 읽는다" 한 절. import 방향: `inputs`는 다른 `common` 모듈보다 먼저 |
| `CHANGES.md` | "Added — input registry (inputs/), stamps and preflight (2026-12-03)" |
| `AGENTS.md` / `CLAUDE.md` | 세 줄: "입력값은 `inputs/`에서만 고친다. `src`나 `scripts`에 숫자를 박지 않는다. 고친 뒤 `tools/check_inputs.py --lock`" / "새 스크립트는 `scripts/INDEX.md`에 한 줄 추가. 좌표·간극 식은 다시 적지 말고 `src`에서 import" / "끝난 일회성 스크립트는 `archive/scripts/<묶음>/`로 옮기고 README에 이유를 적는다" |
| `scripts/INDEX.md` | 0단계에서 만듦. 스크립트 추가·이동 때마다 갱신 |
| `archive/scripts/README.md` | 0단계에서 만듦 |

---

## 10. 넘겨줄 때 보고할 것

0. 0단계: 옮긴 파일 수(묶음별), 옮기지 못한 파일과 이유, 고친 문서 경로, `pytest` 전후 비교
1. `inputs/` 파일 목록과 각 파일로 옮긴 `src`/`scripts` 상수 표(원래 위치 → 키)
2. 1단계 비트 동일성 결과와 `_SAME_PHYSICS_AS` 항목
3. `tools/check_inputs.py --results` 결과: 지금 낡은 것으로 잡히는 결과 폴더 목록
4. `--scan-scripts` 결과: 조건 (a)–(f)별 위반 목록과 각각의 처리(고침 / `scan_allow.toml` / 사용자 판단 필요). (d)는 6.6.2절 기대 목록과 대조한 결과(누락, 추가로 잡힌 것)를 따로 표로
5. PC2 크랭크 쪽 압력 4.0 MPa의 절대·게이지 표기 대조 결과
6. 3단계에서 고친 항목과 바뀐 숫자

## 11. 범위 밖

- `film9/reference.py`(다른 압축기 검증)의 입력과 강–강 일반값
- 실험 영상 처리(`bench/`)의 보정값(배율 17.889 µm/px, 위상 오프셋 등). 필요하면 나중에 `inputs/rig/`로 같은 규약을 적용한다.
- `PRODUCTION`의 모델 스위치
