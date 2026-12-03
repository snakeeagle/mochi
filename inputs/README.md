# inputs/ — 입력 레지스트리

물성, 부품 질량, 형상, 윤활유, 접촉 매개변수, 격자, 운전 케이스를 모두 여기에 둔다.
`src` 는 `mochi.common.inputs` 로만 읽고, 숫자를 직접 적지 않는다. 설계 문서는
`docs/INPUT_REGISTRY_SPEC.md`(2026-12-03 1단계까지 적용).

```text
inputs/
  registry.toml      version, default_case, 읽을 파일 목록
  materials.toml     재질: 영률, 푸아송비, 밀도
  parts.toml         부품: 재질, CAD 질량·관성, 질량중심
  geometry.toml      형상(도면 mm 값), 포트, 부시, 저널, 축방향 간극
  lubricant.toml     오일 종류, 사용 온도, 오일별 Walther 상수
  contact.toml       돌기(asperity) 매개변수, 면별 재질 쌍, 마찰계수, 시일, G–T 7 자유도 설정
  numerics.toml      격자와 회전수(production, G–T, clearance study)
  cases/*.toml       운전 케이스(압력, polytropic 지수, 회전수); _template.toml 은 복사용
  scan_allow.toml    --scan-scripts 허용 목록(2단계)
  CHANGELOG.md       입력 변경 기록(버전마다 한 항목)
  registry.lock      내용 지문(tools/check_inputs.py --lock 만 씀, 손으로 고치지 않음)
```

## 1. 규약

**값 하나하나**
- 키 이름에 단위를 붙인다(`_m`, `_mm`, `_pa`, `_kg`, `_kg_m3`, `_deg` …). SI 단위가 기본이고,
  도면·데이터시트 단위(kgf/cm²G 등)는 키 이름에 그대로 밝힌다. 로더는 단위 접미사가 없는
  숫자 키를 거절한다(무차원 키는 `inputs.py` 의 목록에 있어야 한다).
- 표(`[...]`)마다 `source` 를 둔다: 도면 번호, CAD, 데이터시트, "사용자 확인 YYYY-MM-DD".
- 가정으로 정한 값(시일 법선력 $F_\mathrm{seal} = 0$, 롤러 질량중심 방향 등)은 `source` 에
  "가정"이라고 쓰고 근거를 적는다.
- 파생값(접촉 탄성계수 $E'$, 재질 질량, 점성 $\mu$ 등)은 저장하지 않는다. 사람이 확인할 값은
  `check_*` 로만 둔다. 로더가 계산한 값과 상대 $10^{-3}$ 넘게 다르면 읽기를 멈춘다.

**버전과 지문**
- `registry.toml` 의 `version` 은 `YYYY.MM.DD-n` 형식이다.
- `registry.lock` 에는 모든 TOML 을 정규화(키 정렬, 숫자 표기 통일, 주석 제외)한 sha256 이
  들어 있다. 주석이나 키 순서만 바꾸면 지문은 그대로다.
- `--lock` 은 `CHANGELOG.md` 에 현재 `version` 의 `## <version>` 항목이 없으면 거절한다.

**압력 표기**: 케이스의 압력은 한 포트에 한 가지만 쓴다. `*_kgf_cm2a`(절대), `*_kgf_cm2g`
(게이지, 1 atm = 1.0332 kgf/cm² 를 더함), `*_pa`(절대 Pa). 1 kgf/cm² = 98 066.5 Pa.

## 2. 자주 하는 작업

**물성이나 형상을 고칠 때**
1. 해당 TOML 의 값과 `source` 를 고친다. `check_*` 가 있으면 같이 고친다.
2. `registry.toml` 의 `version` 을 올린다.
3. `CHANGELOG.md` 에 항목을 쓴다: 날짜, 바뀐 키, 이전 값 → 새 값, 이유, 근거.
4. `PYTHONPATH=src python tools/check_inputs.py --lock`
5. (2단계 이후) `python tools/check_inputs.py --results` 로 이제 낡은 결과 폴더 목록을 본다.

**케이스를 추가할 때**
1. `cases/_template.toml` 을 복사해 `cases/<이름>.toml` 을 만들고 `status = "active"` 또는
   `"recorded"` 로 둔다(`recorded` = 기록만, 아직 적용하지 않음).
2. 위의 2–4번과 같다. 케이스만 추가하면 다른 케이스로 돌린 결과는 낡지 않는다.

**기본 케이스를 바꿀 때**(옛 `scripts/apply_rig_condition.py` 를 대신한다)
1. `registry.toml` 의 `default_case` 한 줄만 고친다. 기본 케이스에는 크랭크 쪽 압력,
   `polytropic_exponent`, `frequency_hz` 가 있어야 한다.
2. 위의 2–4번과 같다. `mochi.common.chamber` 의 `SUCTION_PORT_PRESSURE_PA` 등과
   `RotaryGeometry.default()` 의 회전 주파수가 이 케이스에서 온다. 물리 결과가 바뀌므로
   production 캐시를 다시 돌려야 한다.

## 3. 점검

```text
PYTHONPATH=src python tools/check_inputs.py                    # 폴더 검사 + 잠금 일치
PYTHONPATH=src python tools/check_inputs.py --lock             # 잠금 갱신
PYTHONPATH=src python tools/check_inputs.py --results          # 낡은 결과 목록
PYTHONPATH=src python tools/check_inputs.py --scan-scripts     # scripts/ 정적 검사 (--strict)
```

**실행 전 점검(preflight).** 유막 9 자유도 적분기(`integrate_rotor_bush_orbit`)와 G–T 모델
(`Bush6Model`)은 계산을 시작하기 전에, 실제로 쓸 값을 레지스트리 + 선언한 덮어쓰기와 비교한다
(상대 $10^{-9}$). 다르면 멈추고, 통과하면 결과에 `inputs` 기록(stamp)을 남긴다(궤도 객체의
`inputs_stamp`, `Bush6Model.inputs_stamp`, 캐시 행과 `meta.json` 의 `"inputs"`).

- 케이스는 이름으로 선언하거나(`inputs_declared=inputs.resolve("pc2")`), 네 압력 값이 등록된
  케이스와 정확히 같으면 그 케이스로 본다(`case_inferred = true`).
- 일부러 바꾼 값은 선언한다: `inputs.resolve(case, {"contact.mu.seal": 0.05}, reason="...")`,
  또는 민감도·스윕 실행이면 `declare_reason="..."` (그 실행이 기본값과 다른 모든 값을 이유와
  함께 덮어쓰기로 기록).
- 결과를 읽어 그림·표를 만드는 스크립트는 `preflight.guard_results([...])` 로 결과의 기록을
  최신 입력과 대조한다. 기록이 없는 옛 결과(2026-12-03 이전)도 멈춘다. 일부러 읽으려면
  `--allow-stale`.
- 테스트는 `tests/conftest.py` 가 기록만 하는 `record` 모드로 돌린다(옛 테스트는 시험 조건을
  선언 없이 만든다). `@pytest.mark.preflight` 테스트는 멈추는 `enforce` 모드다.

최신 입력과 다른 값으로 실행하거나 낡은 결과를 읽으면 다음처럼 멈춘다(명세 §6.4 의 형식):

```text
[입력 점검] 멈춤: 최신 입력과 다른 값 3개 (inputs 2026.12.03-1)
  항목                              이 실행/결과        최신 입력          바뀐 버전
  contact.e_prime_pa.bush_flat      115.0 GPa          110.7 GPa         2026.11.26-1
  contact.e_prime_pa.bush_curved    115.0 GPa          114.2 GPa         2026.11.26-1
  lubricant.viscosity_pa_s          0.010              0.009535          2026.10.21-1
  출처: scripts/measure_load_sharing.py (선언되지 않은 덮어쓰기)
  일부러 옛 값으로 돌리려면 --allow-stale 을 붙이세요. 결과에 stale_allowed = true 로 기록됩니다.
```

**물리 지문.** `physics_fingerprint` 는 소스와 함께 케이스와 무관한 파일(materials, parts,
geometry, lubricant, contact, numerics)과 기본 케이스 값을 해시한다(`Inputs.physics_digest`).
이 값을 고치면 캐시가 낡은 것으로 잡힌다. 다른 케이스로 돌린 결과는 기록의 케이스 값으로
대조한다. `scan_allow.toml` 은 입력값이 아니라서 내용 지문에서 빠진다.
