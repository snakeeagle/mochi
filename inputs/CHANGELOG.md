# inputs/ CHANGELOG

입력값이 바뀔 때마다 `registry.toml` 의 `version` 을 올리고 여기에 한 항목을 쓴다
(날짜, 바뀐 키, 이전 값 → 새 값, 이유, 근거). `tools/check_inputs.py --lock` 은 현재
`version` 의 항목 제목(`## <version>`)이 없으면 잠금을 거절한다. 규약은 `README.md`.

## 2026.12.03-2

- 값 변화 없음. 주석과 `label` / `note` / `source` 문구만 바꿨다: 마우스 → 챔버 쪽, 리세스 → 크랭크 쪽
  (사용자 2026-12-03, `CLAUDE.md` 규칙 8). 키 이름(`recess_pa`, `recess_kgf_cm2_g`, `[mouth]`, 포트
  `recess`)은 그대로다. 물리 지문은 `9ba1a7703a05` 그대로이고, 잠금을 다시 썼다.

## 2026.12.03-1

- (2단계, 같은 날) 값 변화 없음. 내용 지문에서 `scan_allow.toml` 을 뺐다(입력값이 아니라
  `--scan-scripts` 검토 기록이므로, 고칠 때마다 version 을 올리지 않게). 잠금을 다시 썼다.
- **`src` 상수에서 옮김, 값 변화 없음.** 입력 레지스트리 1단계(`docs/INPUT_REGISTRY_SPEC.md`).
  `common/{contact,chamber,geometry,journal,rigid_body,films,oil}.py`, `film9/{dynamics,io}.py`,
  `gt7/bush_contact6.py` 의 상수, `common/rig_conditions.py` 의 기록, `scripts/run_clearance_study.py`
  의 `CONDITIONS` / `GRID` 를 `inputs/*.toml` 로 옮겼다.
- 근거: 숫자 상수 173개가 옮기기 전과 비트 단위로 같고, 1회전 궤도와 G–T(Greenwood–Tripp)
  정역학 프레임 6장(배열 80개)이 비트 단위로 같다. `film9/io.py` `_SAME_PHYSICS_AS` 에
  `c36fb23462f9 → e49c0fee2131`.
- 케이스 값은 옮기기 전 코드 값 그대로다. `chamber_default` 의 크랭크 쪽 압력 16.0 kgf/cm²A 는 게이지
  값으로 읽어야 할 수 있으나(`R22_CONDITIONS.md` §9.1) 3단계에서 사용자 확인 후에만 고친다.

---

아래는 레지스트리를 만들기 전의 입력 변경을 `CHANGES.md` 에서 거슬러 옮긴 기록이다. 당시에는
`src` 상수였으므로 레지스트리 version 은 없다.

### 2026-11-26 — 시일 법선력 $F_\mathrm{seal} = 0$ (G–T 7 자유도 모델, 사용자 결정)

- `contact.toml [gt7] seal_normal_n`: $m_r\omega^2 e$ → 0. $O_b = O_c$ 를 처방하면 부정정이라
  원심 하중을 저널 반력으로 보낸다. 상한 민감도 케이스 `M1-A_Nc_upper`(172.5 N).
  9 자유도 모델은 바뀌지 않았다. 이 값은 가정이다. 당시 `CHANGES.md` 에 적은
  Yanagisawa 1982 인용은 근거로 확인되지 않았다.

### 2026-11-26 — 면별 접촉 탄성계수 $E'$

- `contact.toml [pairs]`: 일반 강–강 115 GPa → 곡면(SKH51–SKD11) 114.2 GPa, 평면
  (SKH51–STS 440C) 110.7 GPa, 시일(SKD11–STS 440C, Hertz) 223.7 GPa.
- `contact.toml [seal] palmgren_base_coeff` 3.84e-5 를 $E'$ 비로 환산 → 3.96e-5.

### 2026-11-26 — 롤러 질량중심(CAD)

- `parts.toml [roller] cm_offset_n_m`: 단순 단면 적분 −2.13e-3 → CAD −0.074e-3 m,
  `cm_offset_tau_m` 0. 방향 $-\hat n$ 은 가정. `crank.cm_radius_m` 0.925e-3 은 기록만.

### 2026-11-26 — 재질 기반 질량·관성

- `materials.toml`: 롤러 SKD11 7700 kg/m³, 부시 SKH51 8130 kg/m³ (사용자 확인).
- `parts.toml`: CAD 값(밀도 7850)을 밀도비로만 환산. $m_r$ 0.275 → 0.2697 kg,
  $I_r$ 2.11e-4 → 2.070e-4 kg·m², $m_p$ 6.341 → 6.567 g.

### 2026-10-21 — 윤활유 교체

- `lubricant.toml`: POE VG68 80 °C 상수 0.010 Pa·s → POE VG32 10종 중앙값
  (`POE_VG32_MEDIAN`), 75 °C, 0.009535 Pa·s. 근거 `docs/oil_change_POE_VG32_median.md`,
  `R22_CONDITIONS.md` §8. 옛 값은 `legacy_poe_vg68_80c_pa_s` 로 남김.
