# 질량특성·접촉 탄성계수 재질 기준 갱신 (Claude Code 작업 지침)

> 작성일: 2026-11-26. 대상 폴더: `C:\Users\user\Desktop\mochi_R22`
>
> 목적: 롤러와 부시의 질량특성을 실제 재질과 CAD 값으로 맞추고, 접촉 탄성계수를 접촉 짝의 실제 재질로 맞춘다. **스위치 없이** 기본값으로 고정해, 이후 결과를 뽑을 때마다 항상 적용되게 한다.
>
> 근거: 사용자 확인 사항 (2026-11-26)
> - 재질: 롤러 SKD11, 부시 SKH51, 실린더와 베인 STS 440C. 크랭크 핀 재질은 미정이다.
> - 롤러 질량 0.275 kg과 관성 2.11 × 10⁻⁴ kg·m²는 CAD 기본 강철 밀도(7850 kg/m³)로 뽑은 값이다.
> - CAD 질량중심:
>   - 롤러: 보어 중심에서 **0.074 mm**
>   - 크랭크: 회전축에서 **0.925 mm** (핀 단면 중심은 회전축에서 4.5 mm)
>   - 부시 조각: 원호 중심 O_p에서 5.63–5.64 mm

---

## 0. 작업 순서 (요약)

1. 1절 "이미 반영된 것"이 코드에 그대로 있는지 확인한다. 고치지 않는다.
2. 2절에 따라 롤러 질량중심 오프셋을 CAD 값 상수로 바꾼다. **새 스위치를 만들지 않는다.**
3. 3절 기록용 상수(크랭크 질량중심)를 추가한다.
4. 4절에 따라 접촉 탄성계수를 접촉 짝별 상수로 나눈다. 이것도 **새 스위치를 만들지 않는다.**
5. 5절 테스트를 추가하고, 관련 테스트를 돌린다.
6. 6절 문서를 고친다.
7. 7절 전후 비교 계산을 돌리고 결과를 보고한다.
8. `GROOVE_ARC_GAS_FIX.md`도 함께 할 경우, 이 문서와 그 문서의 코드 수정을 모두 끝낸 뒤 그 문서의 재계산을 **한 번만** 돌린다. 이 문서 7절의 비교 계산은 재계산과 별개의 짧은 실행이다.
9. 파일은 `mochi_R22`와 `mochi-main` 안에서만 찾는다. `field_kit/lib` 복사본과 `reference.py`(다른 압축기 검증용)는 고치지 않는다.

---

## 1. 이미 반영된 것 (2026-11-26, 확인만)

재질 밀도 비율로 CAD 값을 보정한 기본값이다. 표면 적분은 쓰지 않는다.

| 상수 | 위치 | 값 |
|---|---|---|
| `CAD_DEFAULT_DENSITY_KG_M3` | `src/mochi/common/journal.py` | 7850.0 |
| `ROTOR_MATERIAL_DENSITY_KG_M3` | `journal.py` | 7700.0 (SKD11) |
| `ROTOR_CAD_MASS_KG` → `ROTOR_MASS_KG` | `journal.py` | 0.275 → 0.2697 kg |
| `ROTOR_DENSITY_KG_M3` | `src/mochi/film9/dynamics.py` | = `ROTOR_MATERIAL_DENSITY_KG_M3` |
| `BUSH_DENSITY_KG_M3` | `dynamics.py` | 8130.0 (SKH51) |
| `ROTOR_CAD_POLAR_INERTIA_KG_M2` → `ROTOR_POLAR_INERTIA_KG_M2` | `dynamics.py` | 2.11e-4 → 2.070e-4 kg·m² |
| `BUSH_PIECE_CAD_MASS_KG` → `BUSH_PIECE_MASS_KG` | `dynamics.py` | 6.341 g → 6.567 g |

- I_p는 단면 적분 관성을 m_p에 맞춰 키우므로 자동으로 따라간다(약 2.81 × 10⁻⁷ kg·m²).
- `scripts/bush6_validate.py` V4는 이미 `BUSH_PIECE_MASS_KG`를 쓴다.
- 위 값이 다르면 고치지 말고 보고한다.

---

## 2. 롤러 질량중심 오프셋: 단면 적분 → CAD 상수

### 2.1 현재 상태

- `rotor_centre_of_mass_offset_m(geometry)`(`dynamics.py`)는 단순화 단면(외경 원 − 챔버 쪽 − 보어)을 적분한다. 결과는 n̂ 방향 −2.14 mm, τ̂ 방향 +0.03 mm다.
- 이 값을 운동방정식에서 쓰는 곳은 두 군데다.
  - `dynamics.py` `integrate_rotor_bush_orbit` (약 1262행, `if cm_coupling:` 블록) → 9 자유도 유막 모델
  - `src/mochi/gt7/bush_contact6.py` (약 274행, `self.rotor_cm_n, self.rotor_cm_tau = ...`) → M0/M1/M2 접촉 모델
- 실제 롤러는 단면 모델에 없는 형상(크랭크 쪽 채널 단차, 경량화 등) 때문에 질량중심이 보어 중심에서 0.074 mm밖에 떨어져 있지 않다.

### 2.2 바꿀 내용

`dynamics.py`의 질량 상수 블록(`BUSH_PIECE_MASS_KG` 근처)에 다음을 추가한다.

```python
# Rotor centre of mass relative to the bore centre O_b, rotor frame (n_hat = O_b -> groove,
# tau_hat = its CCW normal). CAD value (user, 2026-11-26): |r_G/B| = 0.074 mm. The CAD
# direction is not recorded; it is taken along -n_hat, the direction of the simplified-section
# estimate (-2.14 mm, +0.03 mm). Replace both components if the CAD direction becomes known.
# The simplified-section integral (rotor_centre_of_mass_offset_m) is kept as a geometry
# check only and is NOT used by any equation of motion.
ROTOR_CM_OFFSET_N_M = -0.074e-3
ROTOR_CM_OFFSET_TAU_M = 0.0
```

운동방정식의 두 호출을 이 상수로 바꾼다.

```python
# dynamics.py, integrate_rotor_bush_orbit
if cm_coupling:
    rotor_cm_n, rotor_cm_tau = ROTOR_CM_OFFSET_N_M, ROTOR_CM_OFFSET_TAU_M
```
```python
# bush_contact6.py
self.rotor_cm_n, self.rotor_cm_tau = ROTOR_CM_OFFSET_N_M, ROTOR_CM_OFFSET_TAU_M
```

- `bush_contact6.py`의 import에서 `rotor_centre_of_mass_offset_m`을 빼고 두 상수를 가져온다.
- `rotor_centre_of_mass_offset_m` 함수는 지우지 않는다. docstring에 "geometry check only; the equations of motion use ROTOR_CM_OFFSET_N_M / _TAU_M (CAD)"를 추가한다.
- 그 밖에 `rotor_centre_of_mass_offset_m`을 운동방정식이나 결과 계산에 쓰는 곳이 있으면(scripts 포함) 모두 상수로 바꾸고 목록을 보고한다.

### 2.3 스위치에 대한 결정

- **CAD 값과 단면 적분 값을 고르는 인자나 플래그를 새로 만들지 않는다.** 결과를 뽑을 때는 항상 CAD 값이 쓰인다.
- 기존 `cm_coupling` 인자(2026-09 도입, `io.PRODUCTION`에서 `True`)는 그대로 둔다. 결합을 끈 회귀 비교용이다.
- 결과를 만드는 스크립트 중 `cm_coupling=False`를 넘기는 곳이 있는지 `scripts/`를 검색해 보고한다. 있어도 고치지 말고 목록만 적는다.

### 2.4 예상 효과 (3600 rpm)

| 항 | 2.14 mm (이전) | 0.074 mm (CAD) |
|---|---|---|
| 모멘트 결합 m_r(r × a_Ob) | 약 0.37 N·m (M_gas 최대 22 N·m의 1.7 %) | 약 0.013 N·m |
| 병진 결합 m_r α r | 약 15 N | 약 0.5 N |
| 병진 결합 m_r φ̇² r | 약 2.7 N | 약 0.09 N |
| 평행축 차이 m_r r² | 1.2 × 10⁻⁶ kg·m² (I_r의 0.6 %) | 1.5 × 10⁻⁹ kg·m² (무시) |

- 공전 원심력 m_r e ω² = 172.5 N은 바뀌지 않는다.
- 평행축 차이가 무시할 크기이므로, CAD 관성 2.11 × 10⁻⁴의 기준점(질량중심인지 보어 중심인지)은 구분하지 않는다.

---

## 3. 크랭크 질량중심 (기록용, 모델 미사용)

`journal.py`의 롤러 질량 상수 아래에 추가한다.

```python
# Crankshaft (eccentric part) centre of mass from the rotation axis, CAD (user, 2026-11-26).
# The pin section centre is e = 4.5 mm from the axis, but the CM is only 0.925 mm off it, so
# the crank's own centrifugal load is m_crank * omega^2 * 0.925 mm (about 1/5 of using e).
# It goes to the main bearings; no model in this package uses it (the crank is prescribed).
# The crank material/mass is not fixed yet.
CRANK_CM_RADIUS_M = 0.925e-3
```

- 어떤 계산에도 연결하지 않는다.

---

## 4. 접촉 탄성계수: 강–강 단일값 → 접촉 짝별 값

### 4.1 현재 상태

| 상수 (`src/mochi/common/contact.py`) | 값 | 정의 | 쓰는 곳 |
|---|---|---|---|
| `DEFAULT_REDUCED_MODULUS_PA` | 115.0 GPa | G–T: 1/E′ = Σ(1−ν²)/E (강–강, E 210, ν 0.3) | `AsperityParams` 기본값 → 부시 곡면과 평면 **둘 다** |
| `REDUCED_MODULUS_PA` | 230.8 GPa | Hertz: E′ = 2/Σ[(1−ν²)/E] (강–강) | 시일 혼합 EHL(Elastohydrodynamic Lubrication) 후처리: `ehl_film_thickness_m`(Dowson–Higginson), `_mixed_ehl_friction_force_n`의 Hertz 반폭 |
| `PALMGREN_LINE_CONTACT_COEFF` | 3.84 × 10⁻⁵ (mm·N) | Palmgren 선접촉 실험식 δ = C_P Q^0.9 / L^0.8 | 시일 법선력 `hertz_line_contact_force_n` → 9 자유도 운동방정식(`dynamics.py` 약 1814, 2052행)과 `integrate_sealing_contact` |

- 한 개의 `AsperityParams`가 부시 곡면(부시–롤러)과 평면(부시–베인)에 같이 쓰인다.
  - `dynamics.py` `integrate_rotor_bush_orbit` 약 1271행 `asperity = ...` → 1524행(평면), 1544행(곡면), 그리고 후처리 마찰 루프(약 2116–2150행)
  - `bush_contact6.py` `Bush6Config.asperity` → `pressure_law`(390행) → 곡면(452행), 평면(511행)
- 시일 강성은 E′가 아니라 Palmgren 계수로 정해진다. Palmgren 식은 베어링강끼리의 실험식이라 재질 정보가 계수 안에 숨어 있다.

### 4.2 재질 값 (사용자 확인 2026-11-26)

| 부품 | 재질 | E | ν |
|---|---|---|---|
| 롤러 | SKD11 | 210 GPa | 0.30 |
| 부시 | SKH51 | 207 GPa (자료 범위 200–207) | 0.29 |
| 실린더, 베인 | STS 440C | 200 GPa | 0.28 |

### 4.3 바꿀 내용: `contact.py`

`DEFAULT_REDUCED_MODULUS_PA` 근처에 다음을 추가한다. 값은 식으로 계산하고 숫자로 박지 않는다.

```python
# Elastic constants of the R22 swing compressor parts (user, 2026-11-26).
ROLLER_YOUNGS_MODULUS_PA, ROLLER_POISSON = 210.0e9, 0.30  # SKD11
BUSH_YOUNGS_MODULUS_PA, BUSH_POISSON = 207.0e9, 0.29  # SKH51 (data range 200-207 GPa)
CYLINDER_YOUNGS_MODULUS_PA, CYLINDER_POISSON = 200.0e9, 0.28  # STS 440C, cylinder and vane


def gt_reduced_modulus_pa(e1: float, nu1: float, e2: float, nu2: float) -> float:
    """Greenwood-Tripp composite modulus: 1/E' = (1-nu1^2)/E1 + (1-nu2^2)/E2."""
    return 1.0 / ((1.0 - nu1**2) / e1 + (1.0 - nu2**2) / e2)


def hertz_reduced_modulus_pa(e1: float, nu1: float, e2: float, nu2: float) -> float:
    """Hertz / Dowson-Higginson modulus: E' = 2 / [(1-nu1^2)/E1 + (1-nu2^2)/E2]."""
    return 2.0 * gt_reduced_modulus_pa(e1, nu1, e2, nu2)


#: Bush curved face on the rotor groove (SKH51-SKD11), G-T definition. 114.2 GPa.
E_PRIME_BUSH_ROLLER_PA = gt_reduced_modulus_pa(
    BUSH_YOUNGS_MODULUS_PA, BUSH_POISSON, ROLLER_YOUNGS_MODULUS_PA, ROLLER_POISSON
)
#: Bush flat face on the vane (SKH51-STS 440C), G-T definition. 110.7 GPa.
E_PRIME_BUSH_VANE_PA = gt_reduced_modulus_pa(
    BUSH_YOUNGS_MODULUS_PA, BUSH_POISSON, CYLINDER_YOUNGS_MODULUS_PA, CYLINDER_POISSON
)
#: Rotor-cylinder seal (SKD11-STS 440C), Hertz definition. 223.7 GPa.
E_PRIME_SEAL_PA = hertz_reduced_modulus_pa(
    ROLLER_YOUNGS_MODULUS_PA, ROLLER_POISSON, CYLINDER_YOUNGS_MODULUS_PA, CYLINDER_POISSON
)

#: G-T parameters per bush face (roughness and summit statistics unchanged).
BUSH_CURVED_ASPERITY = AsperityParams(reduced_modulus_pa=E_PRIME_BUSH_ROLLER_PA)
BUSH_FLAT_ASPERITY = AsperityParams(reduced_modulus_pa=E_PRIME_BUSH_VANE_PA)
```

- `AsperityParams` 정의 **뒤에** 두 객체를 만든다(정의 순서 주의).
- `DEFAULT_REDUCED_MODULUS_PA`(115 GPa), `AsperityParams()`의 기본값, `DEFAULT_ASPERITY`, `REDUCED_MODULUS_PA`(230.8 GPa), `PALMGREN_LINE_CONTACT_COEFF`의 **값은 바꾸지 않는다.** `reference.py`(다른 압축기 검증)가 이 기본값을 쓰기 때문이다. 각 상수의 주석에 "generic steel-steel; the R22 model uses the per-pair values below"를 덧붙인다.

시일 Palmgren 계수를 재질에 맞춘다.

```python
# Palmgren's line-contact law is a bearing-steel fit; its material enters only through the
# coefficient. Hertz line-contact approach scales as 1/E' to leading order, so the R22 seal
# (SKD11 on STS 440C) uses the coefficient scaled by the steel-steel / actual E' ratio.
SEAL_PALMGREN_COEFF = PALMGREN_LINE_CONTACT_COEFF * REDUCED_MODULUS_PA / E_PRIME_SEAL_PA  # 3.96e-5
```

- 근거: Hertz 선접촉의 접근량은 로그 항을 빼면 δ ∝ (Q/L)/E′다. 그래서 E′ 비율로 계수를 고치는 것이 1차 근사다. Palmgren의 Q^0.9 지수는 실험값이므로 그대로 둔다.
- 기준 강–강 E′로 코드의 `REDUCED_MODULUS_PA`(E 210 GPa)를 쓴다. 베어링강을 E 207 GPa로 보면 비율이 1.032 대신 1.017이 된다. 어느 쪽이든 영향은 작으므로(4.6절), 코드 안에서 일관된 210 GPa 기준을 쓴다. 이 점을 주석에 적는다.

### 4.4 바꿀 내용: 모델 연결

**9 자유도 (`dynamics.py` `integrate_rotor_bush_orbit`)**

- `asperity` 한 개를 `asperity_curved`와 `asperity_flat` 두 개로 나눈다.
  ```python
  asperity_curved = (
      asperity_params if asperity_params is not None
      else replace(BUSH_CURVED_ASPERITY, roughness_m=roughness_m)
  )
  asperity_flat = (
      flat_asperity_params if flat_asperity_params is not None
      else replace(BUSH_FLAT_ASPERITY, roughness_m=roughness_m)
  )
  ```
- `dynamics.py`와 `bush_contact6.py`는 `dataclasses.replace`를 아직 import하지 않는다. 필요한 곳에 추가한다. `contact.py`에서 `BUSH_CURVED_ASPERITY`, `BUSH_FLAT_ASPERITY`, `SEAL_PALMGREN_COEFF`, `E_PRIME_SEAL_PA`를 가져온다.
- 인자 `asperity_params`는 "부시 곡면(부시–롤러) G–T 파라미터 덮어쓰기"로 의미를 좁힌다. 평면용 `flat_asperity_params: AsperityParams | None = None`을 새로 둔다. 둘 다 민감도 분석용이고, production은 둘 다 `None`이다. 이것은 옛 값과 새 값을 고르는 스위치가 아니다. 기본 경로는 항상 짝별 값이다.
- `asperity`를 쓰던 곳을 모두 면에 맞게 바꾼다. 평면: `_flat_asperity_contact`(약 1524행), 후처리 평면 마찰. 곡면: `_curved_asperity_contact`(약 1544행), 후처리 곡면 마찰(약 2142행). `asperity.roughness_m`(약 1911행)은 두 면의 거칠기가 같으므로 `asperity_flat.roughness_m`로 쓴다. 바꾼 줄 목록을 보고한다.
- 시일 법선력 두 곳(약 1814, 2052행)을 `hertz_line_contact_force_n(softened, cyl_height, coeff=SEAL_PALMGREN_COEFF)`로 바꾼다.
- 시일 혼합 EHL 마찰이나 Λ를 9 자유도 결과에서 계산하는 곳이 있으면 `reduced_modulus_pa=E_PRIME_SEAL_PA`를 넘긴다. 없으면 없다고 보고한다.

**접촉 모델 (`bush_contact6.py`)**

- `Bush6Config.asperity`를 `asperity_curved: AsperityParams = BUSH_CURVED_ASPERITY`, `asperity_flat: AsperityParams = BUSH_FLAT_ASPERITY` 두 필드로 나눈다. `validate`도 둘 다 확인한다.
- `pressure_law(h)`를 `pressure_law(h, face)`로 바꾼다. `face`는 `"curved"` 또는 `"flat"`이다. 452행은 `"curved"`, 511행은 `"flat"`을 넘긴다.
- `law="winkler"`(민감도용 대안 법칙)의 `winkler_modulus_pa`는 이번에 고치지 않는다. production은 `"gt"`다.

**시일 단독 모델 (`contact.py`)**

- `integrate_sealing_contact`의 `contact_load`가 `coeff=SEAL_PALMGREN_COEFF`를 쓰게 한다. 혼합 EHL 계산(약 563행)과 `ehl_film_thickness_m` 호출(약 574행)에 `reduced_modulus_pa=E_PRIME_SEAL_PA`를 넘긴다.
- `mixed_ehl_friction_power_w`, `ehl_film_thickness_m`의 기본 인자는 `REDUCED_MODULUS_PA` 그대로 둔다. 일반 함수이기 때문이다. R22 경로에서 부르는 곳만 짝별 값을 넘긴다.

**스크립트와 테스트**

| 파일 | 고칠 곳 |
|---|---|
| `scripts/bush6_validate.py` (103, 143행) | `AsperityParams()` → 곡면 검증에 `BUSH_CURVED_ASPERITY`, 평면 검증에 `BUSH_FLAT_ASPERITY` |
| `scripts/bush6_reference_9dof.py` (59, 116행) | 같은 방식. 각 줄이 어느 면인지 확인한 뒤 바꾼다 |
| `scripts/fluctuation_diag.py` (324행), `scripts/inertia_map_q.py` (422행) | E′ 배율 민감도: `asperity_params=replace(BUSH_CURVED_ASPERITY, roughness_m=0.53e-6, reduced_modulus_pa=E_PRIME_BUSH_ROLLER_PA * factor)`와 `flat_asperity_params=...E_PRIME_BUSH_VANE_PA * factor`를 같이 넘긴다. 배율 1이 production과 같아야 한다 |
| `tests/test_bush6_contact.py` (102행) | `asp = AsperityParams()` → 곡면 비교에 `BUSH_CURVED_ASPERITY`, 평면 비교에 `BUSH_FLAT_ASPERITY`. 이 테스트는 모델과 같은 파라미터를 써야 통과한다 |
| `tests/test_rotor_bush_dynamics.py` (800, 1044, 1047행) | 함수 단위 테스트라 `AsperityParams()` 그대로 둔다 |

- 위 목록 밖에서 `AsperityParams()`, `DEFAULT_ASPERITY`, `DEFAULT_REDUCED_MODULUS_PA`, `REDUCED_MODULUS_PA`, `hertz_line_contact_force_n`을 R22 결과 계산에 쓰는 곳이 있으면 짝별 값으로 바꾸고 보고한다. `reference.py`와 `field_kit/lib`는 고치지 않는다.

### 4.5 스위치에 대한 결정

- 강–강 단일값과 짝별 값을 고르는 플래그를 만들지 않는다. R22 결과는 항상 짝별 값으로 계산된다.
- `asperity_params` / `flat_asperity_params`는 민감도 덮어쓰기 인자다. `io.PRODUCTION`에 넣지 않는다.

### 4.6 예상 효과

| 접촉 | 짝 | 이전 | 이후 | 차이 | 예상 영향 |
|---|---|---|---|---|---|
| 부시 곡면 (G–T) | SKH51–SKD11 | 115.0 GPa | 114.2 GPa | −0.7 % | 간극 변화 수 nm |
| 부시 평면 (G–T) | SKH51–440C | 115.0 GPa | 110.7 GPa | −3.7 % | 같은 하중에서 간극 약 10–13 nm 감소 (접촉 중 간극 0.5–1.5 µm의 1–2 %) |
| 시일 강성 (Palmgren) | SKD11–440C | C_P 3.84 × 10⁻⁵ | 3.96 × 10⁻⁵ | 같은 접근량에서 하중 −3.4 % | 저널–시일 하중 분배가 조금 바뀜 |
| 시일 EHL (후처리) | SKD11–440C | 230.8 GPa | 223.7 GPa | −3.1 % | h_min ∝ E′^−0.03이라 +0.1 %, Hertz 반폭 +1.6 % → 시일 마찰 손실 변화 1 % 미만 |

- E_b = 200 GPa(자료 하한)이면 곡면 112.2 GPa(−2.4 %), 평면 108.8 GPa(−5.4 %)다. 이 경우도 판정에 영향이 없을 것으로 본다.
- G–T 압력은 E′에 비례한다. 같은 하중을 지려면 간극이 조금 줄어든다. 압력 상한 5 GPa는 그대로 둔다.

---

## 5. 테스트

`tests/test_mass_properties.py`에 추가한다.

```python
def test_rotor_cm_offset_is_the_cad_value() -> None:
    from math import hypot
    from mochi.film9.dynamics import ROTOR_CM_OFFSET_N_M, ROTOR_CM_OFFSET_TAU_M
    assert hypot(ROTOR_CM_OFFSET_N_M, ROTOR_CM_OFFSET_TAU_M) == pytest.approx(0.074e-3, rel=1e-9)


def test_piece_cm_offset_matches_cad() -> None:
    """Raster piece CM from O_p (5.633 mm) agrees with CAD 5.63-5.64 mm."""
    from math import hypot
    geometry = RotaryGeometry.default()
    piece = bush_piece_mass_properties(geometry, 1.0)
    shift = 20.0e-6  # reference piece shift (piece_shift_m)
    assert hypot(*piece.cg_offset_m) - shift == pytest.approx(5.635e-3, abs=0.02e-3)
```

- `shift`는 코드의 실제 기준 shift 상수를 가져와 쓴다. 숫자로 박지 않는다.
- 롤러 오프셋 상수를 쓰는 곳이 `integrate_rotor_bush_orbit`과 `bush_contact6`에 실제로 연결됐는지 확인하는 테스트를 하나 둔다. 예: 짧은 평가 한 번에서 결합 항이 상수로 계산되는지.

접촉 탄성계수 테스트는 `tests/test_contact_moduli.py`(새 파일)에 둔다.

```python
import pytest
from mochi.common.contact import (
    BUSH_CURVED_ASPERITY, BUSH_FLAT_ASPERITY, DEFAULT_REDUCED_MODULUS_PA,
    E_PRIME_BUSH_ROLLER_PA, E_PRIME_BUSH_VANE_PA, E_PRIME_SEAL_PA,
    PALMGREN_LINE_CONTACT_COEFF, REDUCED_MODULUS_PA, SEAL_PALMGREN_COEFF,
    gt_reduced_modulus_pa, hertz_reduced_modulus_pa,
)


def test_pair_moduli_from_materials() -> None:
    assert E_PRIME_BUSH_ROLLER_PA == pytest.approx(114.18e9, rel=1e-3)
    assert E_PRIME_BUSH_VANE_PA == pytest.approx(110.71e9, rel=1e-3)
    assert E_PRIME_SEAL_PA == pytest.approx(223.68e9, rel=1e-3)


def test_definitions_reduce_to_the_old_steel_values() -> None:
    """Same formulas with E 210 GPa, nu 0.3 on both sides give the old constants."""
    assert gt_reduced_modulus_pa(210e9, 0.3, 210e9, 0.3) == pytest.approx(115.4e9, rel=1e-3)
    assert hertz_reduced_modulus_pa(210e9, 0.3, 210e9, 0.3) == pytest.approx(REDUCED_MODULUS_PA, rel=1e-12)


def test_generic_defaults_untouched() -> None:
    """reference.py (other compressor) keeps the generic steel-steel values."""
    assert DEFAULT_REDUCED_MODULUS_PA == 115.0e9
    assert PALMGREN_LINE_CONTACT_COEFF == 3.84e-5


def test_per_face_asperity_and_seal_coefficient() -> None:
    assert BUSH_CURVED_ASPERITY.reduced_modulus_pa == E_PRIME_BUSH_ROLLER_PA
    assert BUSH_FLAT_ASPERITY.reduced_modulus_pa == E_PRIME_BUSH_VANE_PA
    assert SEAL_PALMGREN_COEFF == pytest.approx(3.962e-5, rel=1e-3)
```

- 기존 115.0 GPa는 강–강 G–T 정의(115.4 GPa)를 반올림한 값이다. 두 번째 테스트에서 그 차이(0.3 %)를 허용 오차로 확인한다.
- 연결 테스트를 하나 더 둔다. `Bush6Model` 기본 설정으로 `pressure_law`를 같은 h에서 곡면과 평면으로 부르면, 두 압력의 비가 E′ 비(114.2/110.7)와 같아야 한다. 9 자유도 쪽은 `integrate_rotor_bush_orbit`이 기본 인자에서 두 면에 다른 E′를 쓰는지 확인한다(예: 짧은 평가 한 번에서 평면 G–T 하중을 `BUSH_FLAT_ASPERITY`로 다시 계산해 맞는지).

돌릴 테스트: `test_mass_properties.py`, `test_contact_moduli.py`, `test_rotor_dynamics.py`, `test_rotor_bush_dynamics.py`, `test_bush6_contact.py`, `test_rotor_cylinder.py`

**기존 실패 4개는 이번 작업과 무관하다.** 2026-11-26에 이전 상수로도 똑같이 실패하는 것을 확인했다. 고치지 말고, 이번 작업 뒤에도 같은 4개만 실패하는지 확인한다.
- `test_rotor_dynamics.py::test_orbit_is_periodic`
- `test_rotor_bush_dynamics.py::test_bush_friction_is_positive_and_dwarfs_the_quasi_static_estimate`
- `test_rotor_bush_dynamics.py::test_seal_contact_is_engaged_and_physical`
- `test_rotor_bush_dynamics.py::test_the_gas_boundary_needs_the_contact_to_carry_it`

---

- `test_rotor_cylinder.py`(시일 단독 모델, 17개)는 시일 계수 변경으로 수치 기대값이 바뀔 수 있다. 실패하면 기대값이 3–4 % 범위 안에서 바뀐 것인지 확인하고, 그 경우에만 기대값을 고친다. 고친 테스트와 이전·이후 값을 보고한다.

---

## 6. 문서

| 파일 | 고칠 곳 |
|---|---|
| `PHYSICS.md` §4.8 | 표의 "roller CM offset from O_b"를 2.14 mm → **0.074 mm (CAD)**로 바꾸고 "simplified-section estimate 2.14 mm, not used"를 덧붙인다. 크랭크 질량중심 0.925 mm(모델 미사용, 주 베어링 하중용)를 한 문단 추가한다 |
| `PHYSICS.md` §4.14 `cm_coupling` 문단 | "the chamber-side cavity leaves the CM r_G/B = −2.14 mm …"를 "CAD: 0.074 mm (taken along −n̂); the simplified-section integral gives −2.14 mm"로 바꾼다. 2026-09 측정 결과("rotor untouched")는 그대로 두고, 그 측정이 2.14 mm 기준이었다는 점을 밝힌다 |
| `docs/notation.md` §6 | r = G − P 행의 "롤러 2.13 mm"를 "롤러 0.074 mm (CAD)"로 바꾼다 |
| `CHANGES.md` (Unreleased) | "Changed — rotor CM offset from CAD (2026-11-26)" 항목. 바뀐 상수, 2.4절 예상 효과, 7.1절 비교 결과 요약. 별도 항목 "Changed — per-pair contact moduli from materials (2026-11-26)": 4.3절 상수, 4.6절 예상 효과, 7.2절 결과 |
| `PHYSICS.md` G–T 절 (약 1648–1653행) | "E′ = 115 GPa"를 짝별 값(곡면 114.2, 평면 110.7 GPa)으로 바꾸고, 정의 1/E′ = (1−ν₁²)/E₁ + (1−ν₂²)/E₂를 적는다. 115 GPa는 `reference.py`용 강–강 기본값으로 남았다고 밝힌다 |
| `PHYSICS.md` §4.15 (시일, 약 2013행 Palmgren, 약 2070행 "steel E′ ≈ 226 GPa") | Palmgren 계수를 E′ 비로 고친 이유(4.3절)와 C_P = 3.96 × 10⁻⁵을 적는다. EHL의 E′를 223.7 GPa (SKD11–STS 440C)로 바꾼다 |
| `PHYSICS.md` §4.8 | 질량 표 아래에 재질별 E, ν 표(4.2절)를 붙인다. 질량과 탄성계수의 재질 근거를 한 곳에 둔다 |
| `docs/notation.md` 184행 | E′ 정의 "1/E′ = 2(1−ν²)/E"를 두 재질 식으로 바꾸고, 값(곡면 114.2, 평면 110.7 GPa)과 코드 이름(`E_PRIME_BUSH_ROLLER_PA`, `E_PRIME_BUSH_VANE_PA`)을 적는다. 시일 E′ 223.7 GPa(Hertz 정의) 행을 추가한다. C_P 행(200행)에 "R22 시일: `SEAL_PALMGREN_COEFF` = 3.96 × 10⁻⁵"을 추가한다 |
| `docs/BUSH_6DOF_CONTACT_MODEL_SPEC.md` 2.4절 | G–T 법칙 설명에 "E′: 곡면 114.2 GPa(SKH51–SKD11), 평면 110.7 GPa(SKH51–STS 440C)"를 적는다. 144행 `winkler`의 115 GPa는 민감도용이라 그대로 둔다 |
| `src/mochi/film9/dynamics.py` 주석 | 약 1258행 "Rotor: the chamber-side cavity leaves the CM ~2.1 mm away from the groove" → CAD 0.074 mm로 고친다 |

---

## 7. 전후 비교 (결과 보고)

### 7.1 롤러 질량중심

변경 전 값(롤러 오프셋 2.14 mm)과 변경 후 값(0.074 mm)으로 9 자유도 궤도를 돌려 비교한다. 다른 설정은 모두 같게 둔다.
- 조건: SEER A, 제품압력, 3600 rpm, δ = 0
- 막 격자: 162/242
- 설정: production

변경 전 결과는 `results/clearance_study`의 캐시가 아니라, 이번 질량 기본값(1절)과 짝별 E′(4절)에 롤러 오프셋만 2.14 mm로 둔 실행으로 만든다. 다른 변경 효과와 섞이지 않게 하기 위해서다. 이 실행은 비교용 임시 코드로 하고, 스위치로 남기지 않는다.

| 비교량 | 판단 기준 (미리 정함) |
|---|---|
| δφ_r (최대, RMS) | 변화 < 진폭의 3 % |
| 네 면 최소 간극 (흡입·토출 × 곡면·평면) | 변화 < 1 µm |
| 저널 편심 ε_j (최대) | 변화 < 0.02 |
| 시일 하중 N_c (평균, 최대), 시일 접촉 프레임 수 | 변화량을 그대로 보고 (기준 없음. 평균이 작아 상대 변화가 클 수 있음) |
| 부시 손실, 저널 손실 | 변화율 보고 |

- 기준을 넘는 양이 있으면 표시하고 원인(병진 결합 약 15 N의 경로)을 적는다.

### 7.2 접촉 짝별 탄성계수

7.1절과 같은 조건에서, 다른 값은 모두 새 기본값으로 두고 E′와 시일 계수만 이전 값(G–T 두 면 115 GPa, C_P 3.84 × 10⁻⁵, EHL 230.8 GPa)으로 둔 실행과 비교한다. 이전 값은 `asperity_params`, `flat_asperity_params`를 넘기고 시일 계수만 임시 코드로 바꿔 만든다. 이것도 스위치로 남기지 않는다.

| 비교량 | 판단 기준 (미리 정함) |
|---|---|
| 네 면 최소 간극 | 변화 < 0.1 µm (예상 10–13 nm) |
| 부시 평면·곡면 G–T 하중 (평균, 최대) | 변화율 보고 (예상 수 % 이내) |
| δφ_r (최대, RMS) | 변화 < 진폭의 1 % |
| 저널 편심 ε_j (최대) | 변화 < 0.01 |
| 시일 하중 N_c (평균, 최대), 최대 접근량 | 변화율 보고 (예상: 같은 접근량에서 하중 −3.4 %, 접근량은 그만큼 증가) |
| 시일 마찰 손실 (경계, 혼합 EHL) | 변화율 보고 (예상 1–3 %) |

- 접촉 모델(M1-A)도 기준 케이스 하나(제품압력, 3600 rpm)만 같은 방식으로 비교해 네 면 간극 변화를 보고한다.
- 기준을 넘는 양이 있으면 표시하고 원인을 적는다. 그래도 값은 되돌리지 않는다. 재질 값이 맞는 값이기 때문이다.

### 7.3 출력과 캐시

- 출력: `results/mass_cm_update/compare.csv`(7.1, 7.2 두 비교를 열로 구분), `results/mass_cm_update/report.md`(한국어, 결론을 맨 앞에)
- 결과 캐시는 물리 지문(`io.physics_fingerprint`)으로 관리된다. 이번 상수 변경으로 지문이 바뀌므로, 이후 모든 결과 생성 스크립트는 새 값으로 다시 계산한다. 캐시를 수동으로 지우지 않는다.
- 이 문서만 수행할 때는 이미 만들어진 결과 폴더(`results/clearance_study`, `results/bush6_contact` 등)를 다시 만들지 않는다. 다음에 그 결과가 필요할 때 새 값으로 계산된다.
- `GROOVE_ARC_GAS_FIX.md`와 함께 수행할 때는 그 문서의 재계산(이전 결과 보관 후 9 자유도 기준 결과와 접촉 모델 전체 재실행)이 질량, 질량중심, 짝별 E′를 모두 반영한다. 0절 8번처럼 코드 수정을 모두 끝낸 뒤 한 번만 돌린다.

