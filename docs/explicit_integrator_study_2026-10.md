# 양해법(explicit)으로 같은 운동방정식 풀기 — BDF 와의 비교 (2026-10-01)

> 이 문서의 생산 모델 결과는 **도면 치수 반영 전**의 형상으로 계산했다:
> $R_g = 8.0$ mm, $R_p = 7.970$ mm, $d_f = 3.990$ mm, $r_j = 14.2$ mm, $c_j = 15$ µm.
> 같은 날 도면 값으로 바꾼 내용은 `CHANGES.md` 에 있다. 적분기 비교의 결론(강성의 원인, BDF
> 오차의 원인)은 형상과 무관하지만, 수치는 옛 형상의 것이다.

## 0. 질문과 결론

**질문.** BDF(`ode15s` 계열)는 유한차분 자코비안과 뉴턴 보정 때문에 계산이 중간에 멈추는 일이
많다. 운동방정식이 주는 $\dot{\mathbf s} = \mathbf f(t, \mathbf s)$ 만 쓰는 방법(implicit Euler,
명시적 Runge–Kutta)을 고정 $\Delta t$ 로 돌리면:

1. 이 문제가 정말로 발산하는가?
2. BDF 보다 정확도가 정말로 부족한가?
3. 생산 모델은 1회전 동안 부시 운동이 BDF 와 얼마나 다른가?
4. 시험기(J08 리그)는 돌아가는가, 그리고 실험값과 어떻게 비교되는가?

**결론.**

| | 생산 모델 | 시험기 |
|---|---|---|
| 고전 RK4 (고정 $\Delta t$) | **실행 불가**: 안정 한계 $\Delta t \le 5.3\times10^{-11}$ s, 1회전에 $6\times10^{8}$ 스텝. 한계를 넘기면 발산하지 않고 **틀린 값에 조용히 안착** | $90°$ 시작에서 $105.2°$ 까지 BDF 와 0.03 µm 이내 일치, 그 뒤 오버플로 |
| RKC (고정 $\Delta t$, $\mathbf f$ 만 사용) | **1회전 완주** ($\Delta t = 2$ µs, 94분). $\Delta t$ 반감 시 변화 $\le 3\times10^{-4}$ µm — 수렴 | $90°$, $180°$, $270°$ 어느 시작점에서도 $1.6$–$15°$ 안에 같은 방식으로 정지 |
| BDF (rtol $10^{-5}$) 의 정확도 | **곡면 유막에서 부족**: $h_{c,\mathrm{IN}}$ 중앙값 5 %, 최대 22 %, $h_{c,\mathrm{OUT}}$ 최대 15 % 오차 (rtol $10^{-7}$ 이면 2 % 이하). 최소 유막과 평면 유막은 정확 | — |
| 발산 여부 | 발산하지 않음 — 주기해가 존재하고 두 방법이 같은 해를 준다 | **방정식 자체가 발산** — 흡입측 조각이 시트로 밀려 들어가고 막는 힘이 없다. 적분기 문제가 아니다 |
| 실험 비교 | — | 해가 있는 $90$–$105°$ 구간뿐: 모델 $h_u$, $h_l$ 이 측정보다 3.4–3.5 µm 얇다 |

가장 중요한 두 가지:

- **시험기의 BDF 해는 $106°$ 부근에서 이미 물리 영역을 벗어났다.** 흡입측 조각의 시트 간극이
  $108°$ 에 $-16$ µm, $200°$ 에 $-5$ mm 다. "$201.87°$ 정지"는 그 뒤 95° 동안 침투 상태를 적분한 끝이다.
- **생산 모델에서 BDF 가 비싼 이유는 정확도가 아니라 강성 때문이다.** 가장 빠른 모드
  ($\lvert\lambda\rvert \approx 5\times10^{10}$ 1/s)는 평면 유막 스퀴즈가 조각 자세를 감쇠시키는
  모드로, 약 20 ps 에 사라진다.

## 1. 방법

두 모델 모두 `integrate_*_orbit` 이 만든 18성분 우변 $\mathbf f(t, \mathbf s)$ 를 `solve_ivp` 에
넘기기 직전에 가로채서 그대로 썼다 (`archive/scripts/C_integrator/explicit_capture.py`). 따라서 BDF 와 양해법은
**완전히 같은 방정식**을 푼다.

- **RK4.** 고전 4단 Runge–Kutta, 고정 $\Delta t$. 음의 실축 위 안정 한계는
  $\Delta t\,\rho \le 2.78$ 이다 ($\rho = \max\lvert\lambda\rvert$).
- **RKC.** 2차 Runge–Kutta–Chebyshev (Sommeijer–Shampine–Verwer 1997), 고정 $\Delta t$.
  역시 $\mathbf f$ 호출만 쓰고 자코비안·선형해법이 없다. $s_\mathrm{RKC}$ 단을 쓰면 실축 안정 구간
  길이가 $\approx 0.653\,s_\mathrm{RKC}^2$ 로 단 수의 **제곱**으로 늘어난다. 그래서 고유값이 음의
  실축 근처에 몰린 강성 문제에서 RK4 보다 훨씬 큰 $\Delta t$ 를 쓸 수 있다.
  - 검증: $y' = -5\times10^{10}(y - \cos t) - \sin t$ 에서 $\Delta t\,\rho = 5\times10^{8}$
    까지 안정했다. $\Delta t$ 를 반으로 줄이면 오차가 정확히 1/4 로 줄었다 (2차).
- **Implicit Euler 는 돌리지 않았다.** $\mathbf f$ 만으로 풀려면 고정점 반복
  $\mathbf s_{n+1} \leftarrow \mathbf s_n + \Delta t\,\mathbf f(\mathbf s_{n+1})$ 을 써야 한다.
  이 반복은 $\Delta t\,\lVert J\rVert < 1$ 일 때만 수렴하므로 양해법과 같은 제약이 걸리고,
  정확도는 1차뿐이다. 뉴턴으로 풀면 자코비안이 다시 필요해지는데, 이는 피하려던 바로 그 비용이다.

생산 모델의 RK4·RKC 는 BDF 4회전 해의 **4회전째 시작 상태** ($\theta = 5.96°$)에서 출발해
1회전을 적분하고, 같은 구간의 BDF 와 0.25° 간격으로 비교했다.

## 2. 안정 한계 — 자코비안 스펙트럼 실측

### 2.1 생산 모델

BDF 해의 마지막 회전을 $5°$ 마다 잘라 $\rho$ 를 쟀다.

- $\theta = 6°$ 에서는 $\rho = 1.2\times10^{9}$ 1/s 다.
- $11°$ 이후로는 **모든 각도에서** $\rho = 4.5$–$5.2\times10^{10}$ 1/s 다.
- 상위 고유값은 모두 **실수·음수**이고, 고유벡터는 조각 자세 변화율에 몰려 있다:

| $\lvert\lambda\rvert$ (1/s) | 고유벡터 | 원인 |
|---|---|---|
| $5.1\times10^{10}$ | $\dot\varphi_\mathrm{IN}$ 0.88–0.99 | 평면 유막 접근속도 항 |
| $3.8\times10^{10}$ | $\dot\varphi_\mathrm{OUT}$ 1.00 | 평면 유막 접근속도 항 |
| $1.2\times10^{10}$ | $\dot\varphi_\mathrm{IN}$ 1.00 | 평면 유막 틸트속도 항 |
| $7.8\times10^{9}$ | $\dot\varphi_\mathrm{OUT}$ 1.00 | 평면 유막 틸트속도 항 |

원인은 해당 항을 하나씩 0 으로 놓고 다시 재서 확인했다.

- **접근속도 항을 끄면** 상위 두 개가 $7.5\times10^{9}$ 이하로 떨어진다.
- **틸트속도 항을 끄면** 셋째·넷째가 사라진다.
- **마찰 정규화 폭과는 무관하다.** $\dot\varphi_\mathrm{ref}$, $v_\mathrm{ref}$ 를 100배 바꿔도
  고유값이 네 자리까지 같았다.
- **곡면 유막의 전단 모멘트와 동반 속도도 원인이 아니다.**

즉 조각이 원통면 중심을 축으로 돌면 레버 $d_f$ 만큼 떨어진 패드가 유막으로 밀려 들어간다.
$h^{-3}$ 스퀴즈 감쇠가 아주 작은 조각 관성에 걸려 **20 ps 짜리 과감쇠 회전 모드**가 생긴다.
모델 안에서는 실제 스퀴즈 물리지만, 그 시간척도는 궤도와 무관하다 — 교과서적인 강성이다.

### 2.2 시험기

저장된 BDF 궤적(`rig_revolution_samples.npz`)을 따라 잰 값:

| $\theta$ | $\rho$ (1/s) | 흡입측 시트 간극 |
|---|---|---|
| $92°$–$100°$ | $2.0$–$2.1\times10^{8}$ | 15.9 → 8.6 µm |
| $105°$ | — | 2.2 µm |
| $108°$ | — | **$-16$ µm** (침투) |
| $115°$–$190°$ | $2.6\times10^{14}$ | $-57$ µm → $-4.3$ mm |

$108°$ 이후의 $2.6\times10^{14}$ 모드는 롤러 자세 변화율 $\delta\dot\varphi_r$ (고유벡터 0.993)에
있다. 바닥 $h_\mathrm{min} = 0.05$ µm 에 붙은 유막의 스퀴즈가 롤러를 잡고 있는 것으로, 이미
침투한 상태의 값이다. 리그의 $180°$ / $270°$ 처방 시작점은 $\rho = 6.1$ / $7.3\times10^{9}$ 이다.

## 3. 생산 모델 — 1회전 부시 운동 비교

### 3.1 비용

| | 스텝 | $\mathbf f$ 호출 | 1회전 벽시계 |
|---|---|---|---|
| BDF, rtol $10^{-5}$ | 6,208 (4회전 24,833) | $\approx 7.5\times10^{4}$ (자코비안 열 포함) | 54 s |
| BDF, rtol $10^{-7}$, atol $\times 10^{-2}$ | 106,753 (4회전 427,012) | $\approx 1.6\times10^{6}$ (자코비안 열 포함) | 1,160 s |
| RKC, $\Delta t = 2$ µs, $s_\mathrm{RKC} = 497$ | 17,280 | $\approx 8.6\times10^{6}$ | 5,666 s |
| RKC, $\Delta t = 1$ µs, $s_\mathrm{RKC} = 352$ | 34,560 | $\approx 1.2\times10^{7}$ | 8,003 s |
| RK4, $\Delta t = 4\times10^{-11}$ s (안정 한계 안) | $8.3\times10^{8}$ (환산) | $3.3\times10^{9}$ | ≈ 38 일 (환산) |

BDF 가 100배 빠르다. RKC 는 "양해법으로도 돈다"는 것과 기준해를 주는 것이 목적이고, 생산용 대안은 아니다.

### 3.2 RK4 는 한계를 넘기면 어떻게 되나

$\theta = 130°$ ($\rho = 5.06\times10^{10}$) 에서 두 $\Delta t$ 로 0.005° 를 적분했다.

- **$\Delta t = 4\times10^{-11}$ s** ($\Delta t\,\rho = 2.0$, 한계 안): $\dot\varphi_\mathrm{IN}$ 이
  $-1.13\times10^{-4}$ rad/s 로 BDF 와 같다.
- **$\Delta t = 8\times10^{-11}$ s** ($\Delta t\,\rho = 4.0$, 한계 밖): 7 스텝 동안 커지다가
  비선형성에 막혀 **$+1.52\times10^{-4}$ 에 안착**했다. 부호가 반대인 값이다.

NaN 도 오버플로도 나지 않는다. 한계를 넘긴 양해법은 "발산"으로 드러나지 않고
**그럴듯한 틀린 값**을 낼 수 있다는 뜻이다.

### 3.3 상태 차이 — 그리고 어느 쪽이 틀렸나

RKC 를 $\Delta t$ 와 $\Delta t/2$ 로 두 번 돌렸다. 두 RKC 의 차이가 RKC 자신의 오차다.

| 상태 | BDF 운동 폭 | $\lvert$BDF − RKC$\rvert_\max$ | $\lvert$RKC$_{\Delta t}$ − RKC$_{\Delta t/2}\rvert_\max$ |
|---|---|---|---|
| $e_{cx}$ | 8.63 µm | 0.034 µm | $2.9\times10^{-4}$ µm |
| $e_{cy}$ | 6.62 µm | 0.019 µm | $2.6\times10^{-4}$ µm |
| $\delta\varphi_r$ | 0.0316° | $7.8\times10^{-4}$° | $2.1\times10^{-6}$° |
| $x_{p,\mathrm{IN}}$ (유막 방향) | 0.042 µm | 0.0079 µm | $6.5\times10^{-5}$ µm |
| $y_{p,\mathrm{IN}}$ (베인 방향) | 8,995 µm | 0.70 µm | 0.0025 µm |
| $\varphi_\mathrm{IN}$ | $6.8\times10^{-4}$° | $1.5\times10^{-4}$° | $2.1\times10^{-6}$° |
| $x_{p,\mathrm{OUT}}$ | 0.171 µm | $1.2\times10^{-4}$ µm | $7.0\times10^{-5}$ µm |
| $y_{p,\mathrm{OUT}}$ | 8,954 µm | 0.56 µm | 0.067 µm |
| $\varphi_\mathrm{OUT}$ | $1.1\times10^{-3}$° | $2.0\times10^{-6}$° | $2.4\times10^{-6}$° |

거의 모든 상태에서 RKC 의 자기 오차가 BDF 와의 차이보다 **10–100배 작다**. 따라서 차이의
대부분은 **BDF (rtol $10^{-5}$) 의 오차**다. 예외는 $\varphi_\mathrm{OUT}$ 과 $x_{p,\mathrm{OUT}}$ 로,
두 적분기 차이가 이미 RKC 자기 오차 수준이다.

### 3.4 유막으로 보면

부시 운동에서 물리적으로 의미 있는 양은 유막 두께다. 기준은 RKC $\Delta t/2$ 이다.

| 유막 | 범위 (µm) | BDF 오차 최대 | 상대 최대 | 상대 중앙값 | 최소 유막 |
|---|---|---|---|---|---|
| $h_{c,\mathrm{IN}}$ | 0.52–3.94 | 0.190 µm ($155°$) | **22 %** ($165°$) | **5.2 %** | 0.523 (BDF 0.522) |
| $h_{f,\mathrm{IN}}$ | 0.96–1.05 | 0.011 µm | 1.1 % | 0.20 % | 0.969 (BDF 0.959) |
| $h_{c,\mathrm{OUT}}$ | 0.05–32.9 | 0.294 µm ($270°$) | **15 %** ($270°$) | 0.12 % | 0.050 (같음) |
| $h_{f,\mathrm{OUT}}$ | 0.89–1.16 | 0.0004 µm | < 0.01 % | 0.00 % | 0.887 (BDF 0.886) |

$h_{c,\mathrm{IN}}$ 은 $100°$–$300°$ 에서 BDF 가 계단 모양으로 0.1–0.2 µm 얇게 간다
(`results/integrator/prod_film_curved_in.png`).

**원인은 rtol 이 절대 좌표에 걸리는 것이다.** 조각 중심 $y_{p,k}$ 는 월드 좌표로 20.5–29.5 mm 다.
따라서 BDF 가 허용하는 위치 오차는 $\mathrm{rtol}\cdot\lvert y_{p,k}\rvert = 0.21$–$0.30$ µm 다.

- 측정한 $y_{p}$ 오차(0.56–0.70 µm)는 그 2–3 단위다.
- 곡면 간극은 $y_{p}$ 에 의존하므로 같은 크기(0.19–0.29 µm)의 오차를 받는다.
- 평면 유막은 $x_{p,k} \approx 11$ µm 에 의존해 허용오차가 $10^{-4}$ µm 이고, 그래서 정확하다.

`CHANGES.md` 에 이미 기록된 "rtol 이 28 mm 절대 좌표에 걸려 280 nm" 문제와 같다.

**BDF 쪽에서도 확인했다.** rtol 을 $10^{-7}$ 로, atol 을 100배 조여 다시 돌렸다. 그러자 BDF 가 RKC 기준해로 옮겨 왔다.

| 유막 | rtol $10^{-5}$ 상대 최대 / 중앙값 | rtol $10^{-7}$ 상대 최대 / 중앙값 |
|---|---|---|
| $h_{c,\mathrm{IN}}$ | 22 % / 5.2 % | 1.6 % / 0.50 % |
| $h_{c,\mathrm{OUT}}$ | 15 % / 0.12 % | 2.0 % / 0.06 % |
| $h_{f,\mathrm{IN}}$ | 1.1 % / 0.20 % | 0.17 % / 0.15 % |

남은 0.06 µm 에는 출발 상태의 차이도 들어 있다. RKC 는 rtol $10^{-5}$ BDF 의 4회전째 상태에서 출발했고, 조인 BDF 는 자기 4회전째 상태를 쓴다. 두 방법이 같은 해로 수렴하므로 **RKC 해가 기준해**이고, rtol $10^{-5}$ 의 곡면 유막 오차는 실재한다. BDF 로 그 정확도를 얻으려면 회전당 21배(54 s → 1,160 s)를 더 써야 한다.

지금까지 보고서가 인용한 **최소 유막은 BDF 와 기준해가 같다**. 곡면 유막 **파형**을 인용할 때는 rtol $10^{-5}$ 가 충분하지 않다.

## 4. 시험기 — 돌아가는가, 실험과 비교

### 4.1 세 시작점, 세 방법, 같은 결과

| 시작 | 방법 | 정지 각도 | 정지 직전 |
|---|---|---|---|
| $90°$ | BDF (기존) | $201.87°$ | $106°$ 부터 이미 침투 |
| $90°$ | RK4, $\Delta t = 10^{-8}$ s | $105.23°$ | 시트 간극 8.7 → 1.66 µm ($103.5$–$105.1°$), $\lvert\mathbf f\rvert$ $10^{4}$ → $1.9\times10^{7}$ |
| $90°$ | RKC, $\Delta t = 0.5$ µs | $105.51°$ | 같음 |
| $180°$ | RKC | $181.72°$ | 같은 양상 |
| $270°$ | RKC ($\rho$ 매 스텝 추정) | $271.59°$ | 시트 간극 39 → 2.0 µm ($270$–$271.5°$) 를 **매끄럽게** 닫은 뒤 $-0.35$ µm, $\rho$ $10^{8}$ → $3.5\times10^{9}$ 이상 |

- **$90°$ 시작에서 $103.25°$ 까지**: RK4 와 BDF 가 조각 위치 0.033 µm, 자세
  $1.3\times10^{-4}$° 이내로 같다 (`rig_bdf_vs_rk4.dat`).
- **$180°$ / $270°$ 에서 처음 돌린 RK4 의 $1.6°$ 정지는 무효다.** 시작 상태가
  $\rho = 6$–$7\times10^{9}$ 이어서 $\Delta t\,\rho \approx 60$ 으로 안정 한계를 넘었다. RKC 로 다시
  돌렸고, 같은 각도에서 같은 이유(시트 닫힘)로 멈췄다.

어느 시작점에서든 흡입측 조각이 몇 도 안에 시트로 밀려 들어가고, 그것을 막는 항이 없다.
G-T 돌기 접촉은 설계상 $h = 0$ 에서 유한(194 MPa)하므로 장벽이 아니다. **이것은 방정식의
성질이고, 어떤 적분기로도 1회전 해를 얻을 수 없다.** `docs/reference_bush_validation.md` §7.2
의 "평형 창 3.6–6 µm" 문제와 같은 뿌리다.

### 4.2 실험값과 비교 — 해가 있는 구간만

J08 Fig. 8 과 비교할 수 있는 구간은 $90°$–$105°$ 뿐이다.

| $\theta$ | 측정 $h_u$ / $h_l$ (µm) | BDF $h_u$ / $h_l$ | RK4 $h_u$ / $h_l$ |
|---|---|---|---|
| $92.5°$ | 8.09 / 5.53 | 4.66 / 2.66 | 4.66 / 2.66 |
| $97.5°$ | 8.27 / 6.17 | 4.79 / 2.67 | 4.79 / 2.67 |
| $102.5°$ | 8.48 / 6.11 | 4.70 / 2.69 | 4.70 / 2.69 |

- 두 적분기는 소수 둘째 자리까지 같다.
- 모델은 두 에지 모두 측정보다 **3.4–3.5 µm 얇다**. 상·하 차이는 측정 2.1–2.6 µm, 모델 2.0–2.1 µm 로 비슷하다.
- 측정은 이 구간 뒤로 $187°$ 의 14.5 µm 최대까지 계속 두꺼워진다. 모델은 같은 구간에서 시트로 닫힌다.

## 5. 파일

| 파일 | 내용 |
|---|---|
| `archive/scripts/C_integrator/explicit_capture.py` | 두 모델의 $\mathbf f(t,\mathbf s)$·시작 상태 가로채기, 유한차분 자코비안 |
| `archive/scripts/C_integrator/explicit_integrator_study.py` | 고정 $\Delta t$ RK4 / RKC 구동기 (체크포인트·재개, $\rho$ 고정 또는 `auto`) |
| `archive/scripts/C_integrator/make_integrator_figures.py` | 아래 그림과 `.dat` 전부 |
| `archive/scripts/C_integrator/compare_integrators.py` | 상태별 BDF−양해법 표와 `.dat` (모델 하나씩) |
| `results/data/integrator/prod_bdf_vs_rkc.dat` | 생산: 유막 4개 + 9개 상태, BDF / RKC / 차이, 0.25° 간격 |
| `results/data/integrator/prod_films_by_integrator.dat` | 생산: 유막 4개, 실행별 열 |
| `results/data/integrator/rig_bdf_vs_rk4.dat` | 시험기: 9개 상태, BDF / RK4 / 차이 ($90$–$103.25°$) |
| `results/data/integrator/rig_runs.dat` | 시험기: 실행별 시트 간극·$h_u$·$h_l$ (zone 하나 = 실행 하나) |
| `results/integrator/prod_film_curved_in.png`, `_out.png` | 곡면 유막, 실행별 |
| `results/integrator/prod_film_difference.png` | 유막 $\lvert$BDF − RKC$\rvert$ |
| `results/integrator/prod_piece_position_difference.png`, `_attitude_`, `prod_roller_difference.png` | 상태 차이 |
| `results/integrator/prod_piece_x_in.png`, `_out.png` | 조각 중심의 베인 가로 위치 $x_{p,k}$, 두 적분기 겹쳐 그리기 |
| `results/integrator/rig_seat_separation.png` | 시험기 시트 간극, 실행별 |
| `results/integrator/rig_film_upper.png`, `_lower.png` | $h_u$, $h_l$ 대 J08 측정 |

`.npz` 원자료(실행별 상태 이력)도 같은 폴더에 있다. 재현:

```bash
python archive/scripts/C_integrator/explicit_integrator_study.py prod --method rkc --rho 8e10 --dt 2e-6 \
    --start results/data/integrator/prod_bdf.npz --start-index 4320 --tag rkc_dt2e-6
python archive/scripts/C_integrator/explicit_integrator_study.py rig --method rkc --rho auto --dt 5e-7 \
    --start-theta-deg 270 --tag rkc_auto270
python archive/scripts/C_integrator/make_integrator_figures.py
```

## 6. 다음 단계 제안

1. **시험기**: 적분기가 아니라 흡입측 조각의 평형이 문제다 (`reference_bush_validation.md`
   §7.4 의 1번). 시트 접촉에 장벽(Hertz 같은 강체 접촉)이 없는 한 어떤 방법으로도 닫힘이 침투로 이어진다.
2. **생산**: BDF 를 유지하되 조각 위치를 기준 위치로부터의 **편차**로 적분하면 BDF 비용 그대로
   곡면 유막 오차를 없앨 수 있을 것이다. rtol 이 0.2–0.3 µm 이 아니라 µm 미만의 편차에 걸리기
   때문이다 — 예상이며 아직 돌려보지 않았다. 그 전까지 곡면 유막 **파형**을 인용할 때는 RKC
   기준해(`prod_films_by_integrator.dat`)와 대조한다.
3. **강성 자체를 줄이려면** 20 ps 자세 모드를 없애야 한다. 조각 자세를 준정적(관성 0)으로 두면
   그 모드가 사라진다. 다만 모델 변경이므로 별도 결정이 필요하다.
