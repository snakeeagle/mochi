# 오일 변경 명세: 대표 ISO VG 32 polyol ester oil (중앙값 물성)

> 이 파일은 Claude Code에 넘겨 시뮬레이션/해석 코드의 윤활유 물성을 교체하기 위한 명세서다.
> 작성일: 2026-10-21. 대상 압축기: R22 rotary(swing) 압축기, high-side shell(고압 쉘) 구조.

---

## 0. Claude Code 작업 지시 (요약)

1. 저장소에서 윤활유 물성이 정의된 곳을 모두 찾는다. 예: 점도, 밀도, 점도–온도 관계, 오일 이름 상수, 설정 파일(yaml/json/ini), 하드코딩된 숫자(예: 40°C 동점도 32 근처의 값).
2. 기존 오일 정의는 **지우지 말고** 선택 가능한 옵션으로 남긴다. 새 오일을 `POE_VG32_MEDIAN`이라는 이름으로 추가하고 기본값(default)으로 바꾼다.
3. 물성은 단일 온도의 상수로 넣지 말고, 아래 3절의 **온도 함수**로 구현한다. 함수 입력은 섭씨 온도 [°C], 출력은 SI 단위다.
4. 4절의 검증표 값과 상대오차 0.5% 이내로 일치하는 단위 테스트를 추가한다.
5. 냉매 희석 보정(5절)은 **기본값 off**로 두고, 인터페이스만 만든다. 값이 확정되기 전까지는 임의로 켜지 않는다.
6. 변경한 파일 목록, 기존 오일 대비 70°C 및 80°C 점성 변화율을 작업 결과에 보고한다.

---

## 1. 운전점 (참고, 이 파일에서 바꾸는 값은 아님)

| 항목 | 값 | 비고 |
|---|---|---|
| 냉매 | R22 (chlorodifluoromethane, 클로로디플루오로메탄) | |
| 토출압력 | 1.67 MPa (절대압) | 포화토출온도 43.5°C |
| 흡입압력 | 0.68 MPa (절대압) | 포화흡입온도 10.0°C |
| 압력비 (pressure ratio) | 2.46 | 토출압 / 흡입압, 절대압 기준 |
| 권장 oil sump(섬프) 온도 | 70–80°C (잠정) | oil sump superheat(섬프 과열도) 약 25–35 K. 실측 후 확정 |

- **oil sump(오일 섬프)**: 밀폐형 압축기 쉘 바닥에 윤활유가 고여 있는 저장 공간. high-side shell 압축기에서는 토출압력 상태이므로 냉매가 녹아 들어간다.
- **oil sump superheat(섬프 과열도)**: 섬프 온도에서 포화토출온도를 뺀 값.

---

## 2. 대표 오일 정의: `POE_VG32_MEDIAN`

**polyol ester oil(폴리올 에스테르 오일)**: 네오펜틸 폴리올(neopentyl polyol)과 지방산을 에스테르화해 만든 합성 냉동기유. 실제 사용 예정 오일 "RB32G"는 기유가 polyol ester oil로 확인되었지만 공개 물성이 없다. 그래서 공개 자료가 있는 32 등급 polyol ester oil 10종의 **중앙값(median)**을 대표 물성으로 쓴다.

### 2.1 중앙값 결과

| 물성 | 값 | 단위 | 산출 |
|---|---|---|---|
| 40°C 동점도 (kinematic viscosity) | **31.8** | mm²/s (= cSt) | 10종 중앙값 |
| 100°C 동점도 | **5.65** | mm²/s | 10종 중앙값 |
| 15°C 밀도 | **0.9930** | g/cm³ | 9종 중앙값 (15°C로 환산) |
| 밀도 온도계수 | **−0.00073** | g/cm³/K | Castrol Icematic SW 32의 20°C, 80°C 밀도에서 산출 |
| viscosity index (점도지수, 참고) | 약 120 | – | 공개된 6종의 중앙값. 계산에는 쓰지 않음 |

- **kinematic viscosity(동점도)** ν = μ/ρ. 단위 m²/s, 1 cSt = 1 mm²/s = 1e-6 m²/s.
- **dynamic viscosity(점성)** μ. 단위 Pa·s, 1 mPa·s = 1e-3 Pa·s. 유막(oil film) 해석과 Sommerfeld number 계산에는 이 값을 쓴다.
- **viscosity index(점도지수)**: 온도가 변할 때 점도가 얼마나 덜 변하는지를 나타내는 지표. 클수록 고온에서 점도가 덜 떨어진다.

### 2.2 원자료 (제조사 대표값, typical value)

| # | 제품 (제조사) | 40°C 동점도 | 100°C 동점도 | 밀도 [g/cm³] (측정 온도) | 15°C 환산 밀도 | viscosity index | R22 사용 |
|---|---|---|---|---|---|---|---|
| 1 | Emkarate RL32-3MAF (Lubrizol) | 31.2 | 5.6 | 0.981 (20°C) | 0.9847 | 125 | 명시 없음 |
| 2 | Emkarate RL32H (Lubrizol) | 32.5 | 5.8 | 0.977 (20°C) | 0.9807 | 121 | 명시 없음 |
| 3 | Mobil EAL Arctic 32 (ExxonMobil) | 31.6 | 5.6 | 0.985 (15.6°C, 비중) | 0.9854 | 115 | 명시 없음 |
| 4 | Castrol Icematic SW 32 (Castrol) | 32 | 5.7 | 0.993 (20°C) | 0.9967 | 118 | 적합 기재 |
| 5 | Fuchs Reniso Triton SEZ 32 (Fuchs) | 32 | 6.1 | 1.004 (15°C) | 1.0040 | 141 | 적용 냉매에 포함 |
| 6 | Bitzer BSE32 (Bitzer) | 32 | 6.0 | 1.006 (15°C) | 1.0060 | 미공개 | 확인 안 됨 |
| 7 | Suniso SL 32 (Petro-Canada) | 32.0 | 5.6 | 0.993 (15°C) | 0.9930 | 미공개 | HFC 전용 |
| 8 | Shell Refrigeration Oil S4 FR-F 32 (Shell) | 31 | 6 | 1.018 (15°C) | 1.0180 | 미공개 | 확인 안 됨 |
| 9 | ENEOS 기존 room air conditioner용 32 등급 ("POE B") | 30.9 | 5.4 | 미공개 | – | 미공개 | R410A용 |
| 10 | ENEOS Ze-GLES RB32 (ENEOS) | 29.3 | 5.0 | 0.947 (15°C) | 0.9470 | 91 | **사용 금지 명시** |

- 15°C 환산 밀도 = 측정 밀도 + 0.00073 × (측정 온도 − 15).
- 10번 Ze-GLES RB32는 "RB32G"와 이름이 가장 가까운 제품이다. 동일 제품인지는 미확인이다.

---

## 3. 물성 모델 (구현할 식)

### 3.1 동점도: ASTM D341 Walther 식

ASTM D341은 미국재료시험협회(American Society for Testing and Materials)의 석유제품 점도–온도 외삽 규격이다.

```
log10( log10( ν + 0.7 ) ) = A − B · log10( T )
```

- ν: 동점도 [mm²/s]
- T: 절대온도 [K] = 섭씨온도 + 273.15
- A = **9.192204**, B = **3.611210** (40°C 31.8 cSt, 100°C 5.65 cSt를 지나도록 맞춘 상수)

역변환:

```
ν(T) = 10^( 10^( A − B·log10(T) ) ) − 0.7      [mm²/s]
```

- 유효 범위: 약 0–120°C. ASTM D341은 2 cSt 이상에서 정확도를 보장하므로 범위 밖 외삽은 경고를 낸다.

### 3.2 밀도: 선형식

```
ρ(t) = 0.9930 − 0.00073 · ( t − 15 )     [g/cm³],  t는 섭씨온도
ρ_SI = ρ · 1000                          [kg/m³]
```

### 3.3 점성 (dynamic viscosity)

```
μ(t) = ν(t) · ρ(t)          [mPa·s]   (ν는 mm²/s, ρ는 g/cm³일 때 곱하면 mPa·s)
μ_SI = μ · 1e-3              [Pa·s]
```

### 3.4 참고 구현 (Python)

```python
import math
import warnings

OIL_POE_VG32_MEDIAN = {
    "name": "POE_VG32_MEDIAN",
    "base_oil": "polyol ester",
    "nu40_cSt": 31.8,
    "nu100_cSt": 5.65,
    "walther_A": 9.192204,
    "walther_B": 3.611210,
    "rho15_g_cm3": 0.9930,
    "drho_dT_g_cm3_K": -0.00073,
    "valid_T_C": (0.0, 120.0),
}

def kinematic_viscosity_m2s(t_C, oil=OIL_POE_VG32_MEDIAN):
    lo, hi = oil["valid_T_C"]
    if not (lo <= t_C <= hi):
        warnings.warn(f"{oil['name']}: {t_C} C is outside the validated range {lo}-{hi} C")
    T = t_C + 273.15
    nu_cSt = 10 ** (10 ** (oil["walther_A"] - oil["walther_B"] * math.log10(T))) - 0.7
    return nu_cSt * 1e-6

def density_kg_m3(t_C, oil=OIL_POE_VG32_MEDIAN):
    return (oil["rho15_g_cm3"] + oil["drho_dT_g_cm3_K"] * (t_C - 15.0)) * 1000.0

def dynamic_viscosity_Pas(t_C, oil=OIL_POE_VG32_MEDIAN, refrigerant_dilution=None):
    mu = kinematic_viscosity_m2s(t_C, oil) * density_kg_m3(t_C, oil)
    if refrigerant_dilution is not None:
        # 5절 참조. 확정 데이터가 들어오기 전까지 사용 금지.
        raise NotImplementedError("Refrigerant dilution correction is not validated yet.")
    return mu
```

기존 코드가 다른 언어이거나 구조가 다르면 같은 식과 상수로 옮긴다. 상수 이름은 바꿔도 되지만 값은 바꾸지 않는다.

---

## 4. 검증표 (단위 테스트 기준값)

| 온도 [°C] | 동점도 [mm²/s] | 밀도 [g/cm³] | 점성 [mPa·s] |
|---|---|---|---|
| 20 | 82.24 | 0.9893 | 81.37 |
| 40 | 31.80 | 0.9748 | 31.00 |
| 50 | 21.67 | 0.9675 | 20.96 |
| 60 | 15.48 | 0.9601 | 14.86 |
| 70 | 11.50 | 0.9528 | 10.96 |
| 75 | 10.05 | 0.9492 | 9.54 |
| 80 | 8.84 | 0.9456 | 8.36 |
| 90 | 6.98 | 0.9383 | 6.55 |
| 100 | 5.65 | 0.9309 | 5.26 |

- 허용오차: 상대오차 0.5% 이내.
- 40°C와 100°C의 동점도는 입력값과 정확히 일치해야 한다(상대오차 0.1% 이내).

### 4.1 후보 간 분산 (민감도 해석용)

10종을 같은 Walther 식으로 계산했을 때의 범위:

| 온도 | 최솟값 (Ze-GLES RB32) | 중앙값 | 최댓값 (Fuchs Reniso Triton SEZ 32) |
|---|---|---|---|
| 70°C 동점도 [mm²/s] | 10.30 | 11.50 | 12.13 |
| 80°C 동점도 [mm²/s] | 7.87 | 8.84 | 9.41 |

민감도 해석이 필요하면 다음 두 오일을 하한과 상한 옵션으로 함께 등록한다.

| 이름 | 40°C 동점도 | 100°C 동점도 | 15°C 밀도 |
|---|---|---|---|
| `POE_VG32_LOW` (Ze-GLES RB32 기준) | 29.3 | 5.0 | 0.947 |
| `POE_VG32_HIGH` (Reniso Triton SEZ 32 기준) | 32 | 6.1 | 1.004 |

Walther 상수 A, B는 3.1절 방법으로 각 오일의 40°C와 100°C 값에서 다시 계산한다.

```
y1 = log10(log10(ν40 + 0.7)),  y2 = log10(log10(ν100 + 0.7))
B  = (y1 − y2) / (log10(373.15) − log10(313.15))
A  = y1 + B · log10(313.15)
```

---

## 5. 냉매 희석 (refrigerant dilution): 아직 적용하지 않음

- **refrigerant dilution(냉매 희석)**: 섬프의 오일에 냉매가 녹아 혼합물 점도가 순수 오일(neat oil)보다 낮아지는 현상. high-side shell 압축기의 섬프는 토출압력 1.67 MPa 상태이므로 이 효과가 크다.
- 위 3절 물성은 **냉매가 녹지 않은 순수 오일 기준**이다. 실제 부시(bush) 유막에 들어가는 오일은 이보다 점도가 낮다.
- 이상용액(Raoult 법칙) 가정으로 추정하면 70–80°C 섬프에서 R22가 약 10–16 wt% 녹는다. 혼합 규칙에 따라 혼합물 동점도가 약 1–5 mm²/s로 크게 흔들린다. 그래서 **신뢰할 수 있는 값이 아니다.**
- 구현 지침: `refrigerant_dilution` 인자 자리만 만들어 두고, 아래 데이터 중 하나가 확보되면 그 데이터로 보정 함수를 구현한다.
  1. 오일 제조사가 제공하는 R22와의 Daniel plot(다니엘 선도: 혼합물 점도를 온도와 압력의 함수로 나타낸 차트)
  2. 섬프 오일 샘플링으로 측정한 R22 용해 농도 [wt%]와 고압 점도계 측정값

---

## 6. 미해결 사항 (확인 후 이 파일 갱신)

| 항목 | 현재 상태 | 확인처 |
|---|---|---|
| RB32G의 40°C, 100°C 동점도와 밀도 | 미확인. 중앙값으로 대체 | 제조사 압축기 사양서와 오일 규격서 |
| RB32G와 ENEOS Ze-GLES RB32의 관계 | 이름 유사성만 확인 | ENEOS 윤활유 부문 |
| RB32G의 R22 적용 승인 여부 | **미확인. Ze-GLES RB32는 R22 사용 금지** | 제조사 규격서, ENEOS |
| R22 용해도와 혼합물 점도 | 데이터 없음 | 제조사 Daniel plot 또는 실측 |
| 섬프 운전 온도 | 70–80°C 잠정 | 기준 운전 실측 |

RB32G 실측 물성이 확보되면 `POE_VG32_MEDIAN` 대신 `POE_RB32G`를 추가하고 기본값을 교체한다. 2.1절과 3절의 상수와 4절 검증표도 함께 다시 계산한다.

---

## 7. 출처

- Nu-Calgon, Emkarate RL typical properties: https://nucalgon.com/media/3808/3-68_emkaraterl.pdf
- ExxonMobil, Mobil EAL Arctic Series product data sheet: https://www.mobil.com/en-co/Industrial/pds/gl-xx-Mobil-EAL-Arctic-Series
- Castrol, Icematic technical sheet: https://www.construmatica.com/archivos/28485/aceites_frigorificos/poliolesteres/ficha_tecnica/ficha_tecnica_general_de_icematic.pdf
- Fuchs, RENISO TRITON SEZ 32 technical data sheet: https://lenolmarine.com/downloads/TDS_RENISO%20TRITON%20SEZ%2032_EN_2022.pdf
- Bitzer, Overview of refrigeration compressor oils: https://www.bitzer.de/shared_media/html/st-500/en-GB/11260422511127763595.html
- Petro-Canada, Suniso brochure: https://petrocanadalubricants.com/-/media/suniso/pdf/suniso-brochure.ashx
- Shell Refrigeration Oil S4 FR-F 32: https://www.olieonline.co.uk/shell-refrigeration-oil-s4-fr-f-32
- ENEOS Technical Review Vol. 55 No. 1 (POE B): https://www.eneos.co.jp/company/rd/technical_review/pdf/vol55_no01_06.pdf
- ENEOS, Refrigeration oil catalog (Ze-GLES RB): https://www.eneos.co.jp:443/english/products/lubricants/pdf/ind-1005-2404e.pdf
