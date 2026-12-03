# 접촉 모델 두 가지 — Greenwood–Tripp과 Hertz 선접촉

이 모델에는 성격이 다른 접촉이 두 개 들어간다. 어느 쌍에 어느 것을 쓰는지, 식이 무엇인지,
그리고 **수치적으로 어떻게 다르게 행동하는지**를 한자리에 정리한다. 기호는
`docs/notation.md` §5를 따른다.

## 1. 어느 쌍에 무엇을 쓰는가

| 접촉 쌍 | 모델 | 구현 |
|---|---|---|
| 부시 조각 평면 ↔ 베인(날) | Greenwood–Tripp | `_flat_asperity_contact` (`rotor_bush_dynamics`) |
| 부시 조각 곡면 ↔ 로터 홈 실링랜드 | Greenwood–Tripp | `_curved_asperity_contact` |
| 로터 ↔ 실린더 보어 | **Hertz 선접촉 (Palmgren)** | `hertz_line_contact_force_n` (`rotor_cylinder`) |

나누는 기준은 **접촉의 종류**다. 부시 쪽 두 쌍은 유막이 얇아지면서 돌기가 하중을 나눠 받기
시작하는 *혼합윤활* 상태이므로 거칠기 통계가 지배한다. 로터–실린더는 두 매끄러운 원통이
선을 따라 눌리는 *탄성 접촉*이므로 거칠기가 아니라 형상 탄성이 지배한다.

참조기(J08/T02) 모델 `reference_bush_dynamics`도 같은 배치를 따른다 — 부시 두 쌍은
Greenwood–Tripp, 롤러–실린더는 Hertz.

---

## 2. Greenwood–Tripp — 돌기 접촉

두 거친 평면이 가까워질 때, 정점 높이가 Gauss 분포를 따른다는 가정에서 나오는 통계적
접촉압이다.

$$p_\mathrm{asp}(h) = K\,E'\sqrt{\frac{\sigma}{\beta_a}}\;F_{5/2}\!\left(\frac{h}{\sigma}\right),
\qquad K = \frac{16\sqrt{2}}{15}\,\pi\,(\eta\,\beta_a\,\sigma)^2$$

| 기호 | 뜻 | 값 |
|---|---|---|
| $\sigma$ | 합성 돌기 거칠기 (RMS) | 0.53 µm |
| $\beta_a$ | 돌기 정점 반지름 | 10 µm |
| $\eta$ | 돌기 면밀도 | $10^{10}$ /m² |
| $\eta\beta_a\sigma$ | 거칠기 군 | ≈ 0.053 |
| $E'$ | 환산 탄성계수, $1/E' = 2(1-\nu^2)/E$ | 115 GPa (강–강) |
| $\Lambda = h/\sigma$ | 유막 파라미터 | — |

$F_{5/2}$는 닫힌 형태가 없고, 코드는 T02 식 (17)과 **같은** 피팅을 쓴다:

$$F_{5/2}\!\left(\frac{h}{\sigma}\right) \simeq 4.4086\times10^{-5}\left(4 - \frac{h}{\sigma}\right)^{6.804},
\qquad \frac{h}{\sigma} < 4$$

$\Lambda \ge 4$이면 정확히 0이다. 압력은 $5$ GPa에서 상한으로 잘린다.

**하중 분담이 자동 조절되는 이유**가 지수 6.804다. 유막이 얇아질수록 돌기압이 폭발적으로
솟아 남은 하중을 가져가고, 두꺼워지면 순식간에 사라진다. 임의의 페널티 상수가 필요 없다.

분포된 압력을 면적에 적분해 힘과 모멘트를 얻는다. 평면 패드는 요철 압력을 패드를 따라
적분하므로 **접근량뿐 아니라 자세(틸트)에도 저항**한다:

$$F_{\mathrm{asp},f,k} = H\!\int p_\mathrm{asp}\big(h_f(s)\big)\,\mathrm{d}s,
\qquad M_{\mathrm{asp},k} = H\!\int p_\mathrm{asp}\big(h_f(s)\big)\,s\,\mathrm{d}s$$

곡면은 랜드를 따라 반경 방향으로 적분한다. 반경 압력은 조각 중심 $O_p$를 지나므로
$O_p$에 대한 모멘트는 만들지 않는다:

$$\mathbf{F}_{\mathrm{asp},c,k} = -R_p H\!\int p_\mathrm{asp}\big(h_c(\beta)\big)
\begin{pmatrix}\cos\beta\\ \sin\beta\end{pmatrix}\mathrm{d}\beta$$

---

## 3. Hertz 선접촉 — Palmgren 역산

두 원통이 선을 따라 눌릴 때의 탄성 접근량은 Palmgren의 경험식으로 주어진다
(mm·N 단위계):

$$\delta_s\,[\mathrm{mm}] = C_P\,\frac{Q\,[\mathrm{N}]^{0.9}}{L\,[\mathrm{mm}]^{0.8}},
\qquad C_P = 3.84\times10^{-5}$$

코드는 상태(침투량)에서 하중을 얻어야 하므로 이것을 뒤집어 쓴다:

$$\boxed{\;Q = \left(\frac{\delta_s\,L^{0.8}}{C_P}\right)^{1/0.9}\;}\qquad (\delta_s > 0),
\qquad Q = 0 \;\;(\delta_s \le 0)$$

지수가 **3/2가 아니라 $1/0.9 \approx 1.111$** 이라는 점이 핵심이다. 점 접촉의 고전
Hertz는 $Q \propto \delta^{3/2}$지만, 선 접촉은 하중이 커지면 접촉폭도 함께 자라기 때문에
거의 선형이다. 그래서 강성이 하중에 훨씬 덜 민감하다.

$100$ N에서 침투량은 약 $0.22$ µm다.

### 침투량

로터 중심이 실린더 중심에서 $|O_b|$만큼 떨어져 있고, 설계상 반경 간극이 크랭크 반경과
같으므로($R_\mathrm{cyl} - R_r = e$, 롤링피스톤 조건):

$$\delta_s = |O_b| - e$$

즉 저널 간극이 허용하는 중심 이동이 곧 침투량이다. 참조기에서도 같다 —
$R_c - R_o = 22.0 - 16.8 = 5.2$ mm가 정확히 throw $e$다.

### 접촉 개시의 정규화

$\max(\delta_s, 0)$은 원점에서 미분이 끊긴다. 적분기가 여기서 멈추므로 매끄럽게 둥글린다:

$$\delta_s^{\;\mathrm{soft}} = \tfrac{1}{2}\left(\delta_s + \sqrt{\delta_s^2 + \epsilon_s^2}\right),
\qquad \epsilon_s = 30\ \mathrm{nm}$$

$\delta_s \gg \epsilon_s$이면 $\delta_s$로, $\delta_s \ll -\epsilon_s$이면 0으로 수렴하고
원점 부근 30 nm 폭에서만 둥글다. 마찰 방향에 쓰는
$v/\sqrt{v^2 + v_\mathrm{ref}^2}$와 같은 계열의 장치다.

### 힘과 모멘트

$$\mathbf{F}_\mathrm{seal} = -N_c\,\hat u - \mu N_c\,\mathrm{sgn}(v)\,\hat t,
\qquad M_\mathrm{seal} = -R_r\,\mu N_c\,\mathrm{sgn}(v)$$

$\hat u$는 실린더 중심에서 로터 중심으로 향하는 반경 단위벡터, $\hat t$는 그에 수직.
$\mu = 0.10$ (강–강 경계마찰). 시일 법선은 평균 $N_c \approx 296$ N, 최대 1455 N이다
(PHYSICS.md §4.15).

미끄럼 속도는 로터가 **돌지 않고 흔들리기** 때문에 생긴다 — 베인에 묶여 회전당 알짜 회전이
0이므로 구를 수 없고 실제로 문지른다:

$$v_\mathrm{slide}(\theta) = -e\,\omega + \omega\,\frac{\mathrm{d}\varphi_\mathrm{ref}}{\mathrm{d}\theta}\,R_r$$

궤도항 $-e\omega = -0.85$ m/s(상수)에 스윙 변조 $\pm1.15$ m/s가 얹힌다. 사이클 평균
$|v_\mathrm{slide}| = 0.95$ m/s, 최대 2.0 m/s.

---

## 4. 수치적 성격의 대비

같은 "접촉"이지만 적분기에 주는 부담이 전혀 다르다.

| | Greenwood–Tripp | Hertz 선접촉 |
|---|---|---|
| 하중–변위 지수 | $(4 - \Lambda)^{6.804}$ — **6.8** | $\delta_s^{1.111}$ — 거의 선형 |
| 개시 | $\Lambda = 4$에서 0, 그 아래로 급격 | $\delta_s = 0$에서 꺾임 |
| 개시 정규화 | **없음** (지수가 스스로 부드럽게 함) | **30 nm smooth max** 필수 |
| 상한 | 5 GPa에서 잘림 → 포화 시 사실상 강체 | 없음, 필요 없음 |
| 적합한 상황 | 유막과 하중을 나눠 갖는 혼합윤활 | 유막 없이 눌리는 탄성 접촉 |

**Greenwood–Tripp의 위험은 포화다.** 침투가 깊어져 압력 상한에 걸리면 강성이 무한대가
된다. 평면 패드 전체가 상한에 걸리면
$5\times10^9 \times 8\ \mathrm{mm} \times 25\ \mathrm{mm} \approx 10^6$ N이고, 6.5 g짜리
조각에 $1.5\times10^8$ m/s²가 걸린다. 정상 운전에서는 도달하지 않지만, 과도 구간에서
한 번 밀려 들어가면 적분이 그 자리에서 멈춘다.

**Hertz의 위험은 개시의 꺾임뿐**이고, 그것은 30 nm 정규화로 해결된다. 지수가 1.111이라
포화도 없다.

---

## 5. 출처

- Greenwood, J. A. and Tripp, J. H., *The Contact of Two Nominally Flat Rough Surfaces*,
  Proc. IMechE **185** (1970–71) 625–633.
- Patir, N. and Cheng, H. S., Proc. 5th Leeds–Lyon Symposium on Tribology (1978) 15–21
  — T02가 식 (17)의 근사에 인용한 경로.
- Tanaka, Nakahara, Kyogoku, Toyama (2002), Purdue ICEC Paper 1534, 식 (17) — 같은
  피팅(계수 $4.4086\times10^{-5}$, 지수 6.804)을 이 sliding pair에 적용한 참조 해석.
- Palmgren 선접촉 근사: `PHYSICS.md` §4.15, `docs/discretization.md` §롤러–실린더 시일.
