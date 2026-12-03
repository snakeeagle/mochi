# 시간·공간 이산화와 힘 조립 — 실제로 무엇을 어떻게 계산하는가

`rotor_bush_dynamics.integrate_rotor_bush_orbit`가 쓰는 수치 방법을 코드 그대로 풀어 적었다.
파이썬 내장 모듈(SciPy/NumPy)에 맡긴 부분은 **무슨 알고리즘이 그 안에서 도는지**까지 적어,
손으로 짜야 한다면 무엇을 짜야 하는지 알 수 있게 했다. 기호는 `docs/notation.md`.

| 단계 | 방법 | 내장 모듈 | 그 안의 알고리즘 |
|---|---|---|---|
| 시간 전진 (18 상태) | 가변 차수(1–5)·가변 스텝 BDF/NDF, 음함수, 뉴턴 반복 | `scipy.integrate.solve_ivp(method="BDF")` | Shampine–Reichelt 준고정스텝 NDF, 후진차분 배열, 유한차분 자코비안, LU |
| 자코비안 $\partial\mathbf f/\partial\mathbf s$ | 전진 유한차분, 18×18 밀집 | `scipy.integrate._ivp.common.num_jac` | 열마다 적응 증분 $\Delta s_j$, $\mathbf f$ 18회 평가 |
| 뉴턴 선형계 $(I - cJ)\Delta = r$ | LU 분해 후 재사용 | `scipy.linalg.lu_factor / lu_solve` | LAPACK `getrf/getrs` |
| 출력 시각 값 | 후진차분 다항식 보간 (dense output) | `solve_ivp(t_eval=...)` | `BdfDenseOutput` |
| 부시 유막 압력 (곡면·평면) | 1-D Reynolds, 보존형 유한체적, 균일 격자, 삼대각 | `scipy.linalg.solve_banded((1,1))` | LAPACK `gtsv` (Thomas 알고리즘) |
| Poiseuille 가스 편향 | $h^{-3}$ 누적 사다리꼴 적분 | `np.cumsum` | — |
| 압력 → 힘·모멘트 | 사다리꼴 구적 | `np.trapezoid` | — |
| 압력 기울기 (전단) | 2차 중심차분 (끝은 편측) | `np.gradient` | — |
| G-T 접촉 압력 | 폐형 근사 $F_{5/2}\approx 4.4086\times10^{-5}(4-\Lambda)^{6.804}$ | — (numpy 벡터식) | — |
| 저널 유막, 시일 접촉 | 폐형 (Ocvirk, Palmgren-Hertz) — 공간 격자 없음 | — | — |
| 가스 하중·챔버압 | 180점 시간 격자, 선형 보간 | `np.interp` | — |
| 주기 평균 손실 | 180 샘플 산술평균 (주기 함수의 사각형 규칙) | `np.mean` | — |

---

## 1. 시간 이산화 — 가속도 9개로 18개 상태를 어떻게 전진시키는가

### 1.1 2차 운동방정식을 1차 상태방정식으로

운동방정식은 $M\ddot q = F(q, \dot q, t)$ 꼴이고 $q$는 9개(롤러 $e_{cx}, e_{cy}, \delta\varphi_r$; 조각 $x_p, y_p, \varphi_p$ × 2). 적분기에는 위치와 속도를 이어 붙인 18개 상태를 넘긴다:

$$\mathbf s = \begin{bmatrix} q \\ \dot q\end{bmatrix} \in \mathbb R^{18},\qquad
\dot{\mathbf s} = \mathbf f(t, \mathbf s) = \begin{bmatrix} \dot q \\ M^{-1}F(q,\dot q,\,\theta = \omega t)\end{bmatrix}$$

코드(`rotor_bush_dynamics.py:1476`):

```python
def rhs(t, state):
    theta = omega * t
    accels = evaluate(theta, state)      # 그림 2의 힘 평가 → 가속도 9개
    return list(state[9:]) + accels      # [속도 9개, 가속도 9개]
```

위 9개 성분은 상태에 들어 있는 속도를 그대로 돌려주고, 아래 9개가 힘 평가 결과다. $M$은 대각($m_r, m_r, I_r, m_p, m_p, I_p, \dots$)이라 `evaluate` 안에서 나눗셈으로 끝난다. 크랭크각은 DOF가 아니라 $\theta = \omega t$로 시간에 묶여 있다(각속도 일정 가정).

### 1.2 어떤 적분기인가 — SciPy `BDF`는 사실 NDF

`solve_ivp(rhs, (t_0, t_\mathrm{end}), \mathbf s_0, method="BDF", t_eval, rtol, atol)` 한 줄이 전부이지만, 그 안은 다음과 같다(SciPy 1.18 `_ivp/bdf.py`, Shampine & Reichelt *The MATLAB ODE Suite*의 `ode15s`와 같은 계열).

**후진차분 배열.** 해를 노드 값이 아니라 후진차분 $D^0 = \mathbf s_n,\ D^1 = \mathbf s_n - \mathbf s_{n-1},\ D^2 = D^1_n - D^1_{n-1}, \dots$ 로 보관한다(`D[0..order+2]`, 각각 18-벡터). 차수 $k$의 $k$차 보간 다항식이 이 배열 하나로 표현된다.

**한 스텝 ($t_n \to t_{n+1} = t_n + h$).**

1. *예측:* $\mathbf s^{(0)}_{n+1} = \sum_{j=0}^{k} D^j$ — 지난 $k+1$개 점을 지나는 다항식을 $h$만큼 외삽.
2. *보정(음함수):* 새 점에서 미분방정식을 만족시키는 $\mathbf s_{n+1}$을 뉴턴 반복으로 푼다. 풀어야 할 식은
   $$\frac{\alpha_k}{h}\Big(\mathbf s_{n+1} - \mathbf s^{(0)}_{n+1}\Big) + \frac{1}{h}\sum_{j=1}^{k}\gamma_j D^j\;=\;\mathbf f(t_{n+1}, \mathbf s_{n+1})$$
   ($\gamma_j = \sum_{i=1}^{j} 1/i$, $\alpha_k = (1-\kappa_k)\gamma_k$). 보정량 $\mathbf d = \mathbf s_{n+1} - \mathbf s^{(0)}_{n+1}$, $c = h/\alpha_k$, $\boldsymbol\psi = \sum_j \gamma_j D^j/\alpha_k$로 정리하면 $\mathbf d - c\,\mathbf f(t_{n+1}, \mathbf s^{(0)} + \mathbf d) + \boldsymbol\psi = 0$ 꼴이고, 뉴턴 한 번은
   $$(I - cJ)\,\Delta\mathbf d = c\,\mathbf f(t_{n+1}, \mathbf s^{(0)}+\mathbf d) - \boldsymbol\psi - \mathbf d$$
   최대 4회(`NEWTON_MAXITER = 4`). $J = \partial\mathbf f/\partial\mathbf s$는 코드가 안 주므로 `num_jac`이 **전진 유한차분**으로 만든다 — 열마다 $\mathbf f$를 한 번씩, 18회. $I - cJ$의 LU 분해는 $c$가 바뀌거나 뉴턴이 안 모일 때만 다시 한다. 뉴턴이 4회 안에 안 모이면 $J$를 새로 만들어 재시도, 그래도 안 되면 $h \leftarrow h/2$.
3. *오차 추정과 스텝 조절:* 보정량 $\mathbf d = \mathbf s_{n+1} - \mathbf s^{(0)}_{n+1}$가 곧 $(k+1)$차 후진차분 $D^{k+1}$의 추정이고, 국소 오차는 $\mathbf e = \mathrm{err}_k\,\mathbf d$, $\mathrm{err}_k = \kappa_k\gamma_k + 1/(k+1)$. 성분별 척도 $\mathrm{scale}_i = \mathrm{atol}_i + \mathrm{rtol}\,|s_i|$로 나눈 RMS 노름이 1을 넘으면 스텝을 버리고 $h \leftarrow h\cdot\max(0.2,\ 0.9\,\|\mathbf e\|^{-1/(k+1)})$로 재시도; 1 이하면 채택.
4. *차수 조절:* 같은 $h$로 $k+1$스텝을 연속 채택한 뒤에만, $k-1, k, k+1$차의 오차 추정을 비교해 다음 스텝을 가장 크게 허용하는 차수를 고른다. 차수는 1(후진 오일러)에서 시작해 최대 5(`MAX_ORDER = 5`).

**가변 스텝은 계수가 아니라 이력으로 처리된다 (quasi-constant step size).** 위 $\gamma_q, \alpha_q, \kappa_q, C_{\mathrm{err},q}$ 는 전부 **등간격** 계수다. $\Delta t$ 가 바뀔 때 가변 스텝 BDF 계수를 새로 만드는 것이 아니라, 차분 배열 $D$ 자체를 새 간격으로 재스케일한다(`change_D`, `bdf.py:28`):

$$R = R(q,\ \mathrm{factor}),\quad U = R(q,\ 1),\quad D_{0:q} \leftarrow (RU)^{\!\top} D_{0:q},\qquad M_{ij} = \frac{i - 1 - \mathrm{factor}\cdot j}{i}$$

같은 보간 다항식을 새 간격의 후진차분으로 다시 읽는 것이다. 따라서 예측자 $\mathbf{s}^{*}_{n+1} = \sum_{j=0}^{q} D^j$ 는 항상 **현재 $\Delta t$ 로 등간격인 가상 격자** 위에서 만들어지고, 실제 과거 스텝 간격은 $D$ 안에 흡수되어 있다 — 예측자 식에 가변 스텝 보정항이 따로 없는 이유다. 대가는 두 가지다: (i) 재스케일이 부동소수점 보간이므로 스텝을 자주 바꾸면 이력이 뭉개지고, (ii) `change_D` 가 스텝 거부·뉴턴 실패·오차 초과·차수 갱신 **네 경로 모두**에서 불리므로(`:354, :386, :402, :451`) 거부가 잦은 구간에서는 이력이 매 시도마다 다시 보간된다. 차수 상향에 "같은 $\Delta t$ 로 $q+1$ 스텝 연속 채택" 조건이 붙은 이유가 이것이다(`:426`). 이 조건이 실제로 얼마나 충족되는지는 §4.1에 측정해 두었다 — 두 모델 모두 사실상 차수 1–3에서 돈다.

**NDF.** $\kappa = (0, -0.1850, -1/9, -0.0823, -0.0415, 0)$가 0이 아니므로 순수 BDF가 아니라 Shampine의 *Numerical Differentiation Formulas*다 — 같은 차수에서 BDF보다 스텝을 조금(1–3차 26 %, 4차 12 %, 5차는 BDF5 그대로) 더 크게 밟도록 계수를 튼 변형이고, 안정 영역은 BDF보다 약간 좁지만 같은 급이다. 보고서에서 "BDF"라고 쓰되 각주로 NDF임을 적는 것이 정확하다.

**등간격 형태로 쓰면** ($\kappa = 0$일 때) 익숙한 후진차분식이 된다:

$$k=1:\ \mathbf s_{n+1} - \mathbf s_n = h\,\mathbf f_{n+1},\qquad
k=2:\ \tfrac32\mathbf s_{n+1} - 2\mathbf s_n + \tfrac12\mathbf s_{n-1} = h\,\mathbf f_{n+1}$$

위치와 속도가 **같은 식**으로 한꺼번에 갱신된다: 위치 성분에서는 $\mathbf f$의 해당 성분이 새 시각의 속도 $\dot q_{n+1}$이므로 "위치 = 새 속도로 후진 적분", 속도 성분에서는 $\mathbf f$가 새 시각의 가속도이므로 "속도 = 새 가속도로 후진 적분"이다. 새 시각의 가속도는 새 위치·속도의 함수라서 뉴턴 반복이 필요하고, 그 반복 안에서 `evaluate`(유막·접촉 포함)가 매번 다시 불린다.

### 1.3 이 모델에서 실제로 쓴 설정

| 항목 | 값 | 이유 |
|---|---|---|
| `rtol` | $10^{-5}$ | **근거 미기록** — 처음 잡은 기본값. 상태 크기에 비례하는 허용치라 큰 상태에서 지배한다: 절대 좌표인 조각 $y_p pprox 25$ mm에서는 스텝당 $2.5	imes10^{-7}$ m, 즉 IN 곡면 최소 두께(0.5 µm)의 절반이 허용 국소오차다. 실제 오차는 이보다 훨씬 작고 스퀴즈 유막이 조각을 되돌리지만 시험된 적은 없다(§4). 뉴턴 수렴 판정 $pprox\sqrt{\mathrm{rtol}} = 3	imes10^{-3}$도 여기서 온다 |
| `atol` 위치 9개 | $10^{-10}$ m·rad (저널 $e_{cx}, e_{cy}$는 $10^{-11}$) | 유막 두께 µm를 nm 정밀도로 |
| `atol` 속도 9개 | $10^{-6}$ m/s (`velocity_atol`) | 스퀴즈 막의 $\sim 3\times10^{-8}$ s 과감쇠 고유모드를 정확히 따라가라고 하면 $h$가 그 시간에 붙어 버림. 속도는 위치를 만드는 수단일 뿐이라 느슨하게 둠 |
| 초기 스텝 | `select_initial_step`: $h_0 \approx 0.01\,\|\mathbf s_0\|_\mathrm{scale}/\|\mathbf f_0\|_\mathrm{scale}$ 와 2차 추정의 최소 | — |
| $t_0$ | $\theta_0/\omega$, $\theta_0 \approx 1.96°$(시일-오버 이음매 직후 첫 격자각) | 가스 하중이 정의되는 첫 각 |
| 구간 | 4 회전 = 133 ms; 마지막 회전만 보관 | 초기 과도 제거 |
| 초기 조건 | 롤러 편차 0; 조각은 처방 홈 중심 + 홈 속도(스퀴즈 무하중); 평면은 $h = 1.5\sigma$ warm-start | 15 회전짜리 스퀴즈 과도를 건너뜀 |
| 실패 처리 | `solution.success == False` → `RuntimeError` | 수렴 실패를 조용히 넘기지 않음 |

**측정: 이 `atol` 은 사실상 작동하지 않는다** (2026-09-30, 참조기 리그 궤도 44 428 스텝). 척도가 $\mathrm{scale}_i = \mathrm{atol}_i + \mathrm{rtol}\,\lvert s_i\rvert$ 이므로 두 항의 교차점은 $\lvert s_i\rvert = \mathrm{atol}_i/\mathrm{rtol}$ — 위치 1 µm, 속도 0.1 이다. 성분별 중앙값으로 재면 **18개 중 16개가 rtol 지배**이고 $\mathrm{atol}$ 이 실제로 무는 것은 롤러 편심 속도 2개뿐이다($\lvert\dot e_{cx}\rvert \approx 2.4$ mm/s, $\lvert\dot e_{cy}\rvert \approx 1.0$ mm/s). 조각 중심이 절대 좌표(28 mm)이므로 그 성분의 척도는 $\mathrm{rtol}\cdot 0.028 = 280$ nm에 고정되며, 이는 유막 3.6 µm의 7.7 %다. 즉 이 모델의 실질 허용오차는 **rtol 하나**이고, 위 표가 적은 "유막 두께 µm를 nm 정밀도로"는 성립하지 않는다 — $\mathrm{atol}$ 을 조이거나 푸는 것이 결과를 바꾸지 않는다. 고치려면 조각 상태를 공칭 위치로부터의 편차로 두어야 한다(§4.1).

**출력 시각(`t_eval`, 180점/회전)은 스텝을 바꾸지 않는다.** BDF는 자기 스텝을 밟고, 요청 시각의 값은 현재 후진차분 다항식으로 보간(`BdfDenseOutput`)한다. `samples`를 바꾸는 것은 후처리 구적점 수만 바꾼다(`docs/friction_convergence.md` 서두). 시간 이산화 오차를 보려면 `rtol`, `velocity_atol`을 조여야 한다.

**스텝당 비용.** 채택된 한 스텝에 `evaluate`가 뉴턴 반복 수(1–4)만큼 + 자코비안을 새로 만든 스텝에서는 +18회. 4 회전에 수천 스텝이 들어가므로 유막 솔버가 수만 번 불린다 — 유막 함수에 `return_field=False`가 기본인 이유.

### 1.4 시간 격자가 따로 있는 것

- **가스 하중·챔버압**: `_prescribe_gas`가 시일-오버 반각을 뺀 $[\theta_h, 2\pi-\theta_h]$에 180점 균일 격자로 $\mathbf F_\mathrm{gas}, M_\mathrm{gas}, p_s, p_c$, 저널 동반 속도를 미리 계산하고, 적분 중에는 `np.interp`(구간 선형)로 읽는다. 이 격자는 적분 스텝과 무관하다.
- **챔버 체적**: `build_cycle_trace` 121점, 면적 적분 결과의 보간.
- **후처리**: 마지막 회전을 `cycle_sample_times`로 180개 **서로 다른 위상**에 샘플(양 끝 중복 없음)해 `evaluate(..., want_films=True)`를 다시 부르고, 손실은 `np.mean` — 주기 함수의 사각형 규칙이라 사다리꼴과 동치이며 180점에서 곡면 손실이 극한 대비 0.07 % 이내.

---

## 2. 공간 이산화 — 부시 유막의 차분

### 2.1 지배식과 좌표

두 부시 유막은 축방향 균일(long-bearing) 가정으로 유막 선을 따라 1-D Reynolds를 푼다:

$$\frac{d}{d\xi}\Big(h^3\frac{dp}{d\xi}\Big) = g(\xi)$$

| | 곡면 (`arc_film`) | 평면 (`slider_film`) |
|---|---|---|
| 좌표 $\xi$ | 홈 둘레각 $\beta$ (월드, 반시계 $+$) | 패드 좌표 $s$, 0 = 젖은 패드 중앙, $+$ 챔버 쪽 |
| 구간 | `open_film_interval`로 좁힌 랜드 ∩ 조각면 $[\beta_\mathrm s, \beta_\mathrm e]$ | $[-L_f/2, +L_f/2]$, $L_f$ = 젖은 길이 |
| 격자 | $N_\beta = 121$ 균일, $\Delta\beta = (\beta_\mathrm e - \beta_\mathrm s)/(N_\beta - 1)$ | $N_s = 81$ 균일, $\Delta s = L_f/(N_s - 1)$ |
| 유막 | $h_i = c_c - (e_x\cos\beta_i + e_y\sin\beta_i)$ | $h_i = (c_f - \delta) + s_i\gamma$, $\gamma = \mp\varphi_k$ (흡입부 $-$, 토출부 $+$) |
| 소스 $g_i$ | $12\mu r^2\big[\Omega\,\frac{h(\beta_i + \Delta\beta/2) - h(\beta_i - \Delta\beta/2)}{\Delta\beta} - (\dot e_x\cos\beta_i + \dot e_y\sin\beta_i)\big]$ | $12\mu\big[\tfrac{U}{2}\,\frac{h(s_i + \Delta s/2) - h(s_i - \Delta s/2)}{\Delta s} - \dot\delta + s_i\dot\gamma\big]$ |
| 끝 조건 | $p = p_\mathrm{start}, p_\mathrm{end}$ (채널 4.0 MPa / 챔버 쪽 끝 챔버압) | $p = p_\mathrm{rec}, p_\mathrm{chamber}$ |

곡면의 $r^2$은 호 길이 $x = r\beta$에서 온다(`arc_film` 모듈 docstring). 격자는 `np.linspace`로 매 호출 새로 만들고, 유막 $h_i$는 노드에서 해석식으로 평가한다 — 유막 자체는 이산화하지 않는다.

**영역 절단.** 곡면은 `open_film_interval`이 $h(\beta) \ge h_\mathrm{min}$인 구간만 남긴다: $|\mathbf e_h| > c_c - h_\mathrm{min}$이면 닫힘 호 $\beta_e \pm \arccos\!\big((c_c - h_\mathrm{min})/|\mathbf e_h|\big)$를 해석적으로 구해 잘라낸다(격자와 무관한 실수 끝점). 남은 구간에 $N_\beta$점을 다시 깐다. 그래서 OUT 조각처럼 챔버 쪽 끝이 닫힌 프레임에서는 유막 격자가 랜드보다 짧다.

### 2.2 보존형 유한체적 차분 (`line_reynolds.solve_line_pressure`)

균일 격자 $\xi_i$, $i = 0..N-1$에서 플럭스 $q = h^3\,dp/d\xi$를 **셀 면** $\xi_{i\pm1/2}$에서 평가한다. 면의 $h$는 이웃 노드의 산술평균:

$$h^3_{i+1/2} = \Big(\tfrac{h_i + h_{i+1}}{2}\Big)^3,\qquad
\frac{h^3_{i+1/2}(p_{i+1} - p_i) - h^3_{i-1/2}(p_i - p_{i-1})}{\Delta\xi^2} = g_i,\quad i = 1..N-2$$

즉 내부 노드마다

$$h^3_{i-1/2}\,p_{i-1} - \big(h^3_{i-1/2} + h^3_{i+1/2}\big)\,p_i + h^3_{i+1/2}\,p_{i+1} = \Delta\xi^2 g_i$$

**소스의 셀 적분** (2026-10-10, user). 셀 $[\xi_{i-1/2}, \xi_{i+1/2}]$에서 쐐기 항 $\bar u\,\partial h/\partial x$는 적분하면 **면 유막의 차** $\bar u\,(h_{i+1/2} - h_{i-1/2})$가 된다 — Couette 플럭스가 셀끼리 정확히 상쇄되어 이산 질량 수지가 맞는다. 면 유막은 노드 평균이 아니라 해석식 $h(\xi_i \pm \Delta\xi/2)$로 평가한다(바닥값 `min_film_m`도 같이 적용). 스퀴즈 항 $\partial h/\partial t$는 체적 소스라 노드 값 × $\Delta\xi$(중점 규칙). 이전에는 쐐기도 노드 해석 미분이었고, 차이는 $\sin(\Delta\beta/2)/(\Delta\beta/2) \approx 1 - \Delta\beta^2/24$ — 곡면 121점에서 합력 $10^{-5}$ 이하; 평면은 $h$가 1차식이라 바닥값이 물지 않는 한 동일. 단처럼 $h$가 꺾이는 막에서는 면 차분만 정의된다.

양 끝은 Dirichlet $p_0 = p_{N-1} = 0$ (동차 문제; 가스압은 §2.3에서 더한다). 삼대각 계를 `scipy.linalg.solve_banded((1, 1), ab, rhs)`로 푼다 — 대역 저장(위대각/대각/아래대각 3행)으로 LAPACK `gtsv`, 즉 Thomas 알고리즘(전진 소거 + 후진 대입, $O(N)$). 2차 정확도이고 $p$가 2차식이면 정확. 손으로 짠다면: 세 배열 `lower, diag, upper` 만들고 Thomas 알고리즘 20줄.

### 2.3 가스 편향의 중첩과 캐비테이션

Reynolds는 $p$에 선형이라 총압을 두 부분으로 나눈다:

$$p = p_\mathrm{hydro} + p_\mathrm{gas},\qquad
\frac{d}{d\xi}\Big(h^3\frac{dp_\mathrm{gas}}{d\xi}\Big) = 0\ \Rightarrow\
p_\mathrm{gas}(\xi) = p_\mathrm{start} + (p_\mathrm{end} - p_\mathrm{start})\frac{C(\xi)}{C(L)},\quad C(\xi) = \int_0^{\xi} h^{-3}\,d\xi'$$

$C$는 노드 $h^{-3}$의 사다리꼴 누적합(`np.cumsum(0.5(h^{-3}_i + h^{-3}_{i+1})\Delta\xi)`). 이 동차해가 끝 압력을 정확히 맞추므로 $p_\mathrm{hydro}$는 $p = 0$ 끝 조건으로 풀면 된다(`cavitation=False`).

캐비테이션은 **총압에** 점별 클램프: `np.maximum(p, p_cav)`, $p_\mathrm{cav} = 0$ MPa 절대. Gumbel(half-Sommerfeld)이며 질량 보존형(Elrod/JFO)이 아니다 — 재형성 경계에서 플럭스 연속을 강제하지 않는다. `docs/bush_film_revision_2026-08.md` §2에 왜 총압에 걸어야 하는지 기록.

### 2.4 접촉 압력 — 같은 노드, 폐형식

Greenwood–Tripp은 미분방정식이 아니라 국소 관계 $p_\mathrm{asp}(h)$라 "차분"이 없다. 유막과 **같은 격자**($N_\beta$, $N_s$)에서 진짜 간극 $h_i$(floor 없음, 음수 허용)를 넣어

$$p_{\mathrm{asp},i} = K E'\sqrt{\sigma/\beta_a}\;F_{5/2}(h_i/\sigma),\qquad F_{5/2}(\Lambda) \approx 4.4086\times10^{-5}\,\max(4-\Lambda, 0)^{6.804}$$

로 벡터 평가하고 상한 `_MAX_ASPERITY_PRESSURE_PA`로 자른다. 단, 곡면 접촉은 유막처럼 좁힌 구간이 아니라 **랜드 전체** $[\beta_\mathrm{ls}, \beta_\mathrm{le}]$에 $N_\beta$점을 깐다(닫힌 곳이 곧 접촉이므로). 문서 2026-09 §5: $F_{5/2}$가 매우 뾰족해서 접촉 패치(~0.7°)에 노드가 1–2개만 들어가는 $N_\beta = 121$은 침투량을 32 % 과소 평가 — 분리값 인용 시 $N_\beta \ge 481$.

### 2.5 공간 격자가 없는 힘

- **크랭크핀 저널**: Ocvirk 단축 베어링 폐형 `short_bearing_force(ε, Ω − ψ̇, ε̇)` — 축방향 포물선 압력의 해석 적분. 편심비는 `min(ε, 0.995)`로 클램프.
- **롤러–실린더 시일**: Palmgren 선접촉 $\delta = c\,Q^{0.9}/L^{0.8}$의 역함수 $Q = (\delta L^{0.8}/c)^{1/0.9}$, 침투 $\delta = |O_b| - e$를 `0.5(δ + √(δ² + ε_s²))`로 매끈하게 한 뒤 대입.
- **가스 스트립**: 균일 압력이라 적분이 끝점 공식으로 닫힘(§3.4).
- **롤러 가스 하중**: `true_gas_load`가 실제 윤곽 위 압력을 적분하지만 이는 전처리 격자에서 한 번뿐.

---

## 3. 압력장을 조각의 외력으로 넣는 법

### 3.1 곡면 유막 (`arc_film_force` 반환값 → `evaluate`)

압력은 홈 벽에서 조각 표면을 **반경 안쪽**으로 민다. 면적 요소 $dA = rH\,d\beta$, 노드 값을 사다리꼴로 적분:

$$F_{c,x} = -rH\int p\cos\beta\,d\beta,\qquad F_{c,y} = -rH\int p\sin\beta\,d\beta
\quad\to\quad \texttt{-radius*length*np.trapezoid(p*cos\_b, dx=d\_beta)}$$

반경 압력은 $O_p$를 지나므로 $O_p$에 대한 모멘트는 0. 전단은 조각이 **정지벽**(홈이 스윙하며 지나감)이므로

$$\tau(\beta) = \frac{\mu\,U_\mathrm{rel}}{h} - \frac{h}{2}\frac{dp}{dx},\quad U_\mathrm{rel} = (\dot\varphi - \dot\varphi_k)\,r,\quad \frac{dp}{dx} = \frac{1}{r}\,\texttt{np.gradient(p, dβ)}$$

$$M_{\mathrm{sh}} = r^2H\int\tau\,d\beta,\qquad
F_{\mathrm{sh},x} = -rH\int\tau\sin\beta\,d\beta,\quad F_{\mathrm{sh},y} = +rH\int\tau\cos\beta\,d\beta$$

(접선 $(-\sin\beta, \cos\beta)$ 방향.) 손실은 같은 구적으로 $\dot W_\mathrm{Couette} = \mu U_\mathrm{rel}^2 rH\int d\beta/h$, $\dot W_\mathrm{Pois} = H\int h^3(dp/dx)^2/(12\mu)\,dx$.

`curved_shear_moment=True`(생산)일 때 $F_\mathrm{sh}$, $M_\mathrm{sh}$가 조각 식에 들어가고, 롤러에는 $-F_\mathrm{sh}$와 $-M_\mathrm{sh}$가 반작용으로 들어간다.

### 3.2 평면 유막 (`flat_slider_film` → `evaluate`)

$$N_f = H\int p\,ds,\qquad M_f = H\int p\,s\,ds \quad(\texttt{np.trapezoid})$$

$N_f$는 조각-로컬("베인에서 밀어냄")이라 월드로 돌릴 때 $\hat u_k = (\cos, \sin)\beta_{c,k}$를 곱한다 — $\beta_{c}$가 IN은 $0+\varphi_k$, OUT은 $\pi+\varphi_k$라서 거울이 자동으로 들어간다:

```python
f_flat_x = slider.normal_force_n * cos(arc_center)
f_flat_y = slider.normal_force_n * sin(arc_center)
```

패드 좌표 원점이 **젖은** 패드 중앙이라(BDC 근처 베인 팁 라운드에 걸리는 부분은 건조), $O_p$로 옮길 때 모멘트 전달 $-w_\mathrm{off}\,\mathrm{side}_k\,N_f$ ($w_\mathrm{off}$ = 건조 길이/2)를 더한다. 접근량 자체도 `approach − wet_offset·φ_k`로 젖은 중앙 값으로 넘긴다.

전단(조각이 **이동벽**): $F_\mathrm{sh} = -H\big(\mu U\int ds/h + \int \tfrac h2\,dp/ds\,ds\big)$, 월드 $y$ 방향(활주 반대). `_flat_tangential_on_piece`가 $\mathrm{side}_k$를 곱해 두 조각 모두 $+y$ 접선으로 맞추고, 레버 $d_f$로 $O_p$ 모멘트를 만든다.

### 3.3 접촉과 경계마찰

- 곡면: `_curved_asperity_contact`가 §3.1과 같은 구적으로 $\mathbf F_{\mathrm{asp},c} = -rH\int p_\mathrm{asp}(\cos\beta, \sin\beta)\,d\beta$, 그리고 분포 하중 $L = rH\int p_\mathrm{asp}\,d\beta$ (마찰용; 방향이 서로 상쇄돼 $|\mathbf F| \le L$).
- 평면: `_flat_asperity_contact`가 $F_{\mathrm{asp},f} = H\int p_\mathrm{asp}\,ds$, $M_{\mathrm{asp}} = H\int p_\mathrm{asp}\,s\,ds$; 방향은 유막과 같이 $\hat u_k$.
- 경계마찰: $\mu_b \times$(분포 하중), 방향은 활주 반대. Coulomb의 불연속을 피하려고 $\mathrm{sgn}(v) \approx v/\sqrt{v^2 + v_\mathrm{ref}^2}$ ($v_\mathrm{ref}$ = 1 mm/s, 스핀은 0.01 rad/s)로 정칙화 — 이게 없으면 활주 반전(회전당 2회)에서 BDF가 멈춘다. 곡면 경계마찰의 합력은 접촉 법선 합력을 90° 돌린 것 `(drag·μ_b·asp_c_y, −drag·μ_b·asp_c_x)`, 모멘트는 `drag·μ_b·L·r`.

### 3.4 가스 스트립 — 이산화 없이 닫힌 표면

유막이 없는 조각 표면 다섯 구간(원통면 양 끝 스트립, 필렛 2, 평면 건조 끝)은 각각 균일 압력이다. 반시계로 도는 윤곽에서 바깥 법선 $\mathbf n\,ds = (dy, -dx)$이므로 구간 $A\to B$ 위 균일 $p$의 합력·모멘트는 **끝점만으로** 정확히 닫힌다:

$$\mathbf F = -pH\,(y_B - y_A,\ -(x_B - x_A)),\qquad M_{O} = \tfrac{pH}{2}\big(|B-O|^2 - |A-O|^2\big)$$

(`uniform_pressure_segment`). 필렛의 R0.5 곡선을 이산화할 필요가 없고, 표면 전체가 한 압력이면 정확히 0이 되어 "닫힌 표면" 검사가 된다.

### 3.5 조립과 반작용

조각 $k$ (`rotor_bush_dynamics.py:1225`):

$$m_p\ddot O_{p,k} = \underbrace{\mathbf F_{c}}_{\text{§3.1}} + \underbrace{\mathbf F_{\mathrm{asp},c}}_{\text{§3.3}} + \underbrace{N_f\hat u + F_{\mathrm{asp},f}\hat u}_{\text{§3.2, 3.3}} + \underbrace{\mathbf F_{\mathrm{gas},p}}_{\text{§3.4}} + \underbrace{\mathbf F_\mathrm{fric}}_{\text{평면 전단 + 곡면 전단 + 경계마찰}}$$

$$I_p\ddot\varphi_k = M_f + (-w_\mathrm{off}\,\mathrm{side}_k N_f) + M_\mathrm{asp} + M_{\mathrm{gas},p} + M_\mathrm{fric}$$

곡면 랜드가 조각에 준 힘 전부($\mathbf F_c + \mathbf F_{\mathrm{asp},c} + \mathbf F_\mathrm{sh} + \mathbf F_\mathrm{bnd}$)의 부호를 바꿔 롤러 병진식에 더하고, 홈 중심 레버로 모멘트 $[(O_h - O_b)\times(-\mathbf F)]_z - M_\mathrm{sh} - M_\mathrm{bnd}$를 롤러 자세식에 더한다. 평면 쪽 힘은 베인(실린더에 고정)이 받으므로 롤러로 가지 않는다. 이 합이 §1.1의 가속도 9개가 되어 적분기로 돌아간다.

### 3.6 일관성 규칙 (구현이 지키는 것)

1. 유막과 접촉은 **같은 노드에서 같은 $h_i$**를 본다(`n_beta`, `n_s` 공유; 유막만 floor).
2. 힘·모멘트·손실은 **같은 사다리꼴 구적**에서 나온다 — 힘 법칙과 에너지가 갈라지지 않도록.
3. 모든 압력은 **절대압**이고, 조각 표면은 **닫혀** 있다(§3.4) — 균일 압력이 순힘 0을 주는지가 테스트다.
4. 마찰은 힘으로도, $O_p$ 모멘트로도 들어가며, 롤러 반작용까지 같은 값이다.

---

## 4. 이미 있는 검증과 남은 것

- 각 1-D 유막 솔버는 폐형 기준해(곡면 ↔ long-bearing Sommerfeld, 평면 ↔ 고정 경사 슬라이더, 저널 ↔ Ocvirk)와 $\le 10^{-4}$로 일치 (PHYSICS §4.14 (v), `results/bush_film/reynolds_*.png`).
- 공간 격자 수렴: `docs/friction_convergence.md`(마찰 채널, $N_\beta$, $N_s$), `docs/bush_contact_necessity_2026-09.md` §5(분리값, Richardson 차수 1.31).
- **시간 이산화 수렴은 아직 없다.** `samples` 스윕은 출력 구적 검사였다. 할 일: `rtol` $10^{-5}\to10^{-6}\to10^{-7}$, `velocity_atol` $10^{-6}\to10^{-7}$ 스윕에서 최소 유막·손실·$\mathbf e_h$ 변화. 스텝 분포는 §4.1에 측정해 두었다.

### 4.1 스텝 분포와 자코비안 — 2026-09-30 측정

`solve_ivp` 는 스텝 수를 돌려주지 않으므로 두 모델 모두 `BDF` 를 직접 `step()` 으로 돌려 셌다
(생산: `RotaryGeometry.default()` + `measurement.PRODUCTION`, 1회전; 리그: `reference_bush_dynamics`
체크포인트 실행). 리그는 $\theta = 90°$ 에서 출발해 $\theta = 201.87°$ 에서
`Required step size is less than spacing between numbers` 로 멈췄으므로 완주 비교가 아니다.

| | 생산 (360° 완주) | 리그 (111.87°에서 정지) |
|---|---|---|
| 스텝 | 6 706 | 44 428 |
| $n_\mathrm{fev}$ | 29 711 | 273 259 |
| $n_\mathrm{jev}$ | 2 252 | 26 436 |
| $n_\mathrm{lu}$ | 7 018 | 108 027 |
| 벽시계 | 48 s | 627 s |
| 중앙 $\Delta t$ | $9.55\times10^{-7}$ s | $1.55\times10^{-8}$ s |
| 중앙 deg/스텝 | $1.03\times10^{-2}$ | $1.56\times10^{-4}$ |
| $\Delta t_\mathrm{max}/\Delta t_\mathrm{min}$ | $5.3\times10^{8}$ | $1.0\times10^{11}$ |

**$n_\mathrm{fev}$ 는 자코비안 열을 포함하지 않는다.** `num_jac` 은 `fun_vectorized` 를 거치고
그것은 카운터를 올리지 않는 `_fun` 을 부른다(`base.py:150-154`). 실제 우변 호출 총량은
$n_\mathrm{fev} + 18\,n_\mathrm{jev}$ 이므로 생산 70 247회, 리그 749 107회다.

**스텝당 비용이 진단적이다.** 생산 $n_\mathrm{lu}/\text{스텝} = 1.05$ 는 quasi-뉴턴이 의도대로
작동한다는 뜻이다 — 스텝마다 LU 한 번, 뉴턴 재시도 거의 없음. 리그의 **2.43** 은 거의 매 스텝
"수렴 실패 → 자코비안 재계산 → 재분해 → 재시도" 경로(`bdf.py:376-388`)를 밟는다는 뜻이다.
$n_\mathrm{jev}/\text{스텝}$ 은 0.336 대 0.595 — 교과서적 BDF라면 수십 스텝에 한 번이므로
생산도 이상적이지 않다.

**실제 차수는 5가 아니라 1–3이다.** §1.2의 `n_equal_steps` $\ge q+1$ 조건을 얼마나 채우는지
재면:

| | $\Delta t$ 불변 비율 | 등간격 연속 구간 평균 | 최대 | 길이 $\ge 6$ |
|---|---|---|---|---|
| 리그 | 51.4 % | 2.06 | 6 | **0.1 %** |
| 생산 | 60.7 % | 2.54 | 6 | **1.5 %** |

최대 런이 정확히 6인 것은 차수를 올리는 즉시 카운터가 0으로 초기화되기 때문이다(`:452`).
따라서 **차수 5의 쐐기 $\alpha_\mathrm{A} = 51.84°$ 는 이 모델들에 거의 적용되지 않는다** —
실제 작동 구간은 차수 1–2(A-안정, $\alpha_\mathrm{A} = 90°$)와 차수 3($86.03°$)이다.
보고서·발표자료에서 "5점 외삽", "차수 5까지"라고 쓴 부분은 이 측정에 맞춰 고칠 것.

**어려운 구간의 위치가 다르다.** 생산은 실링오버 이음매 주변 60°(스윕 $0$–$30$, $330$–$360$)에
전체 스텝의 52 %가 몰리고 나머지 300°는 스텝당 $0.03$–$0.23$도로 순항한다. 리그에는 순항 구간이
없다 — 가장 헐거운 $120$–$170°$ 조차 스텝당 $4\times10^{-4}$도로 생산의 순항보다 100배 조밀하고,
$\theta = 180$–$185°$(하사점)에서 10배, $200$–$202°$ 에서 100배 더 조여진 뒤 회복하지 못했다
(마지막 2도에 4 078 스텝).

**자코비안 비용과 병렬화 상한.** 생산 우변 1회가 **0.60 ms**, $18\times18$ LU 1회가 $8.4$ µs이므로
1회전 48 s의 구성은 $n_\mathrm{fev}$ 17.7 s + 자코비안 24.1 s + LU 0.06 s = 41.9 s (측정의 87 %)다.
자코비안이 우변 작업의 **57.7 %** 이므로, 18열을 완벽히 병렬화해도 Amdahl 상한은 **2.20배**
(8워커 2.02배, 4워커 1.76배)다. 리그와 생산의 스텝 밀도 차이가 21배이므로 **병렬화는 이 문제의
지렛대가 아니다.** MPI는 더욱 맞지 않는다 — 자코비안 한 번의 총 작업량이 11 ms이고 주고받는
데이터가 18-벡터(144 B)라 분산할 메모리가 없다. C++로 옮긴다면 MPI가 아니라 열에 대한 OpenMP다.

**해석적 자코비안은 가능하며, 그것이 1순위다.** 세 부분을 나눠 보면:

| 부분 | 미분 | 근거 |
|---|---|---|
| FVM 선형계 | **정확** | $A(h)\mathbf p = \mathbf b$ 에 음함수 미분, $\partial \mathbf p/\partial s_i = A^{-1}(\partial\mathbf b/\partial s_i - (\partial A/\partial s_i)\mathbf p)$. $A$ 는 삼중대각이고 이미 분해되어 있어 감도 하나가 후진대입 한 번 |
| Gümbel 클램프 | **거의 모든 곳에서 정확** | `np.maximum(p, 0)` 은 풀린 장의 점별 후처리(질량보존 캐비테이션이 아님)이므로 미분이 대각 0/1 마스크. FD는 증분이 캐비테이션 경계를 넘으면 두 영역의 혼합을 돌려주므로 **해석적 미분이 더 정확하다** |
| Greenwood–Tripp | **정확, $C^6$** | $\partial p_\mathrm{asp}/\partial h = -(6.804/\sigma)\,(\cdots)\,[\max(4 - h/\sigma, 0)]^{5.804}$. 지수 $6.804 > 1$ 이라 $\Lambda = 4$ 절단점에서 6차 도함수까지 0으로 연결 — 꺾임이 없다 |
| $h_\mathrm{min}$ 바닥 | **아님** | $\max(h, h_\mathrm{min})$ 은 경직 클립(`slider_film.py:159`, `arc_film.py:177`) |
| 소성 캡 | 아님 | $\min(p_\mathrm{asp}, 5$ GPa$)$, 평소 안 걸림 |
| 도메인 끝점 | 조건부 | `open_film_interval` / `rotor_land_interval` 이 상태에 의존하면 Leibniz 항 필요. 리그는 해당 없음 |

$h_\mathrm{min}$ 바닥을 **삭제할 수는 없다.** Reynolds 계수가 $h^3$ 이므로 $h < 0$ 에서 부호가
뒤집혀 $A$ 가 정부호성을 잃고 $h = 0$ 에서 특이해진다. 접촉 모델이 있어도 마찬가지다 —
$p_\mathrm{asp}(0) = 194$ MPa로 **유한**하고 `asperity_contact` 는 $\Lambda < 0$(깊은 접촉)까지
정의되도록 설계되어 있으므로 G-T는 $h = 0$ 에 장벽을 세우지 않는다. 그리고 `min_film_m = 0` 이면
두 유막 모듈이 `ValueError` 를 던지므로(`arc_film.py:180`, `slider_film.py:161`) 우변을 평가할 수조차
없다. 다만 **G-T가 클립되지 않은 $h$ 를 본다**는 점(두 모듈의 주석과 리그 호출부 `:409`, `:453`)에서
클립의 해악은 제한적이다 — 없어지는 것은 유체동압 성분의 감도뿐이고, 그 지점에서는 G-T가 지배한다.
남은 개선은 `:560` 의 Hertz 패턴처럼 매끄러운 $\max$ 로 바꾸는 것이고, 우선순위는 낮다.
