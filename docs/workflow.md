# mochi 연산 워크플로우

결합 9-DOF 스윙 부시 모델(`rotor_bush_dynamics.integrate_rotor_bush_orbit`)이 크랭크각
$\theta$ 하나를 받아 롤러·두 부시 조각의 가속도 아홉 개를 내놓기까지, 어떤 순서로 무엇을
계산하는지. 전처리는 한 번, 힘 평가는 BDF 적분기가 스텝을 밟을 때마다 반복, 후처리는
마지막 한 바퀴에 대해서만. 기호는 `docs/notation.md`.

## 1. 전체 파이프라인

![전체 파이프라인](figures/workflow_pipeline.png)

*그림 1. 챔버 압력과 롤러 가스 하중은 처방 운동학 위에서 한 번 계산해 격자로 두고, 적분 중에는
보간만 한다. 9-DOF 상태(롤러 편심 $\mathbf{e}_c$ 2, 자세 $\delta\varphi_r$ 1, 조각 위치·자세
$O_{p,k}, \varphi_k$ 3×2)와 그 속도, 합쳐 18개가 한 ODE로 함께 전진하며, 힘 평가(그림 2)가
스텝마다 불린다. 힘 평가가 돌려주는 가속도는 $t_n$이 아니라 $t_{n+1}$의 시험 상태에서 계산된 것이고, BDF는 그 값이 새 상태와 정합할 때까지 같은 시각에서 뉴턴 반복으로 다시 부른다 — 음함수 전진이지 명시적 스텝이 아니다(`docs/discretization.md` §1.2).* (SVG 원본: `figures/workflow_pipeline.svg`)

| 단계 | 하는 일 | 코드 |
|---|---|---|
| ① 처방 운동학 | $\theta \to O_c,\ O_{h,\mathrm{ref}},\ \varphi_\mathrm{ref}$, 베인; 홈 중심은 베인 중선 위; 롤러 실제 윤곽 | `kinematics.prescribed_state`, `rotor_profile` |
| ② 챔버 체적 | 실제 윤곽·부시·단차 베인으로 면적 적분, 121 각도 → $V_s(\theta), V_c(\theta)$ | `chambers.build_cycle_trace` |
| ③ 챔버 압력 → 가스 하중 | 포트 타이밍 5상(재팽창·흡입·압축 $n = 1.07$·토출 3.24 MPa·재압축) → $\mathbf{F}_\mathrm{gas}, M_\mathrm{gas}$; 180점 격자 | `port_timed_pressures`, `true_gas_load` |
| ④ 9-DOF 연성 궤도 적분 | BDF, 18 상태, 4 회전, 마지막 회전만 보관; 스텝마다 그림 2 | `integrate_rotor_bush_orbit` |
| ⑤ 재평가·집계·내보내기 | 마지막 회전 180 샘플에서 유막을 다시 풀어 최소 두께·진짜 분리·채널별 마찰 손실·힘 채널 → `.npz` 캐시, Tecplot `.dat`, `results/`, GUI | `RotorBushOrbit`, `mochi.film9.io` |

고정 입력(적분 중 불변): `RotaryGeometry.default()`, `SwingBush`, 흡입 0.82 / 토출 3.24 /
크랭크 쪽 압력 4.0 MPa, 30 Hz, 질량·관성(`mass_properties`), 거칠기 $\sigma$(`asperity_contact`),
`PRODUCTION` 설정($N_\beta = 121$, $N_s = 81$, seal on).

## 2. 힘 평가 한 번의 순서 — 어떤 부품부터

적분기가 `evaluate(θ, state)`를 부르면 아래 순서로 계산한다. 부품을 하나씩 따로 푸는 것이
아니라, 롤러의 현재 자세를 먼저 확정하고 그 위에서 두 조각의 유막·접촉을 풀어 조각 가속도를
얻은 뒤, 조각이 롤러에 되돌려 주는 반작용을 모아 롤러 가속도를 닫는다.

![힘 평가 한 번](figures/workflow_rhs_evaluation.png)

*그림 2. `rotor_bush_dynamics.evaluate()` 한 번의 순서. 조각 두 개는 IN → OUT 차례로 같은 블록을
거치고, 곡면 쪽 힘의 반작용(붉은 점선)이 롤러 식으로 넘어간 뒤에야 롤러 가속도가 닫힌다. 유막
상자(파랑)는 모두 1-D Reynolds, 접촉 상자(붉음)는 부시에 Greenwood-Tripp, 시일에 Hertz + Coulomb.*
(SVG 원본: `figures/workflow_rhs_evaluation.svg`)

1. **롤러 자세·홈 중심** — $\varphi = \varphi_\mathrm{ref} + \delta\varphi_r$, $O_b = O_c + \mathbf{e}_c$, $O_h = O_b + \ell_g\hat n$ ($\ell_g = 25$ mm), 홈 속도.
2. **가스 하중 보간** — $\mathbf{F}_\mathrm{gas}, M_\mathrm{gas}$(롤러), $p_s, p_c$(베인 양쪽), 저널 동반 속도; 크랭크 쪽 $p_\mathrm{rec} = 4.0$ MPa 고정.
3. **크랭크핀 저널 유막** — Ocvirk 단축 베어링 폐형 $(\varepsilon,\ \Omega - \dot\psi,\ \dot\varepsilon)$ → $\mathbf{F}_j$; 편심 마찰 토크 $M_{\mathrm{fric},j}$. (`ocvirk_bearing.short_bearing_force`)
4. **조각 $k$ = IN, 그다음 OUT — 각 조각마다** ($\mathbf{e}_h = O_p - O_h$ 회전 프레임; 접근 $\delta_k = \mathrm{shift} - \mathrm{side}_k\,x_{p,k}$, 활주 $\dot y_{p,k}$ 월드 프레임)
   - 4a **곡면 유막 — 1-D Reynolds.** 랜드 $= $ `rotor_land_interval`$(\varphi)$ ∩ 조각면 106°; `open_film_interval`로 닫힌 구간은 영역에서 제외; 양 끝 가스압 채널 4.0 MPa / 챔버 쪽 끝 챔버압; 캐비테이션 floor 0 MPa(절대); 스퀴즈 포함 → $\mathbf{F}_{c,k}$, 전단력·모멘트. (`arc_film_force`)
   - 4b **곡면 접촉 — Greenwood-Tripp.** 진짜 간극 $h_c(\beta) = c_c - (e_x\cos\beta + e_y\sin\beta)$를 랜드 전체(닫힌 구간 포함)에서 적분, $p_\mathrm{asp} = KE'\sqrt{\sigma/\beta_a}\,F_{5/2}(h/\sigma)$; 법선은 반경 방향, 경계마찰 $\mu_b = 0.10$ → $\mathbf{F}_{\mathrm{asp},c,k}$. (`_curved_asperity_contact`)
   - 4c **평면 유막 — 1-D Reynolds 슬라이더.** $h_f(s) = (c_f - \delta_k) \mp s\,\varphi_k$ (흡입부 $-$, 토출부 $+$), 젖은 길이 = 베인 직선 플랭크; 양 끝 크랭크 쪽 압력 4.0 MPa → 자기 챔버압; Couette + Poiseuille + 스퀴즈, 같은 floor; 법선은 베인에서 밀어냄 $\hat u_k = (\cos, \sin)\beta_{c,k}$ → $N_{f,k}, M_{f,k}$. (`flat_slider_film`)
   - 4d **평면 접촉 + 마찰.** G-T on 평면(같은 $\sigma, E'$) → 법선 + 자세 복원 모멘트; 평면 마찰 = Couette 전단 + $\mu_b F_{\mathrm{asp},f}$(활주 반대); 곡면 마찰 = 랜드 Couette 전단 + $\mu_b F_{\mathrm{asp},c}$(스윙 반대); 마찰은 힘이자 $O_p$ 모멘트(레버 $d_f$, $R_p$). (`_flat_tangential_on_piece`, `shear_force`)
   - 4e **가스 스트립 5개.** 유막이 없는 표면 — 원통면 양 끝 스트립, 필렛 2개, 평면 건조 끝 — 각각 마주한 개구의 압력(크랭크 쪽/챔버) → $\mathbf{F}_{\mathrm{gas},p,k}$; 표면이 닫혀 균일압이면 순힘 0. (`uniform_pressure_segment`)
   - 4f **조각 운동방정식.** $m_p\ddot O_{p,k} = \mathbf{F}_{c,k} + \mathbf{F}_{\mathrm{asp},c,k} + N_{f,k}\hat u_k + F_{\mathrm{asp},f,k}\hat u_k + \mathbf{F}_{\mathrm{gas},p,k} + \mathbf{F}_{\mathrm{fric},k}$, $I_p\ddot\varphi_k = M_{f,k} + M_{\mathrm{asp},k} + M_{\mathrm{gas},p,k} + M_{\mathrm{fric},k}$; $m_p = 6.34$ g, $I_p \approx 2.7\times10^{-7}$ kg·m² → 가속도 3개.
   - **롤러로 되돌아가는 반작용.** $-(\mathbf{F}_{c,k} + \mathbf{F}_{\mathrm{asp},c,k} + \text{곡면 전단} + \text{곡면 경계마찰})$을 $O_h$에; 그 모멘트 $(O_h - O_b)\times(-\mathbf{F})$와 전단 모멘트를 롤러 자세식에 누적.
5. **실린더–롤러 시일 접촉** — 침투 $|O_b| - e$를 Hertz 선접촉으로 법선 $N_c$(실린더 높이 21 mm), Coulomb $\mu = 0.10$ → $\mathbf{F}_\mathrm{seal}$, $M_\mathrm{seal} = -R_r\mu N_c$. (`hertz_line_contact_force_n`)
6. **롤러 운동방정식** —

$$m_r\,\ddot{\mathbf{e}}_c = \mathbf{F}_\mathrm{gas} + \mathbf{F}_j + \sum_k(-\mathbf{F}_{c,k}^{\,\mathrm{tot}}) + \mathbf{F}_\mathrm{seal} + m_r\omega^2 O_c,\qquad
I_r\,\delta\ddot\varphi_r = M_\mathrm{gas} + M_{\mathrm{fric},j} + \sum_k\big[(O_h - O_b)\times(-\mathbf{F}_{c,k}^{\,\mathrm{tot}})\big]_z - \sum_k M_{\mathrm{sh},k} + M_\mathrm{seal} - I_r\ddot\varphi_\mathrm{ref}$$

7. **출력** — 가속도 9개 → BDF 다음 스텝. rtol $10^{-5}$; 위치 atol $10^{-10}$(저널 $10^{-11}$), 속도 atol $10^{-6}$(스퀴즈 막의 $\sim 3\times10^{-8}$ s 고유시간을 넘어서기 위해 느슨하게). 샘플 시각(180/회전)에서는 `want_films`로 유막 진단도 함께 기록.

## 3. 어떤 부품의 거동부터 보는가

1. **기준 운동은 롤러부터.** 모든 DOF는 처방 운동학(§3)에 대한 *편차*다. 크랭크각 $\theta$가 롤러 중심 $O_c$·홈 중심 $O_{h,\mathrm{ref}}$·자세 $\varphi_\mathrm{ref}$를 정하고, 조각의 기준 위치는 그 홈 중심에서 $\pm 20\ \mu\mathrm{m}$ shift로 따라온다. 편차를 전부 0으로 두면 §4.11의 $10\ \mu\mathrm{m}$ 유막이 그대로 나온다.
2. **한 스텝 안에서는 롤러 자세 → 저널 → 부시 → 시일 → 롤러 가속도.** 조각의 유막은 홈 중심과 랜드 위치(롤러 자세에 실림)를 먼저 알아야 풀 수 있고, 롤러 가속도는 조각이 돌려주는 반작용을 알아야 닫힌다. 이 의존 방향이 순서를 정한다. 다만 적분 자체는 9 DOF를 한 ODE로 동시에 전진시키므로 "부시를 먼저 수렴시킨 뒤 롤러"식의 순차 해석은 없다.
3. **정상 상태는 반복으로.** 4 회전을 돌리고 마지막 회전만 남긴다(초기 과도 제거). 조각은 홈 속도로 출발해 스퀴즈 막이 무하중에서 시작한다.
4. **개발·검증 순서(사다리)도 같았다.** §4.13 롤러 2-DOF(저널만) → §4.14 9-DOF 부시 결합 → §4.15 시일 접촉을 그 안에 편입 → 2026-08 가스 경계·G-T 접촉을 무조건 적용. 각 단계는 앞 단계로 환원되는지 확인한다.

## 4. 모델 목록과 근거

| 부위 | 모델 | 모듈 | 근거 |
|---|---|---|---|
| 챔버 압력 | 포트 타이밍 5상, 폴리트로픽 $pV^n = \mathrm{const}$, $n = 1.07$ (R410A), 토출 밸브 상승 조건으로 $\theta_\mathrm{vo}$ 결정, 재압축 창은 상한 | `chambers.port_timed_pressures` | PHYSICS §3.2, §3.4 |
| 롤러 가스 하중 | 실제 윤곽(챔버 쪽·홈 포함) 위 압력 적분 → $\mathbf{F}_\mathrm{gas}, M_\mathrm{gas}$ ($O_b$ 기준, 최대 $\approx 22$ N·m) | `true_gas_force.true_gas_load` | §4.5 |
| 크랭크핀 저널 | Ocvirk 단축 베어링 폐형(쐐기 + 스퀴즈, $\varepsilon \le 0.995$ 클램프), 편심 마찰 토크 | `ocvirk_bearing`, `journal_bearing` | §4.9–4.10, §4.7 |
| 부시 곡면막 | 1-D Reynolds(축방향 균일) $h_c(\beta) = c_c - (e_x\cos\beta + e_y\sin\beta)$, 랜드 한정, 가스 끝 압력, 절대 0 MPa floor, 닫힌 구간은 영역 절단 | `line_reynolds → arc_film` | §4.11–4.12, `docs/bush_film_revision_2026-08.md` |
| 부시 평면막 | 1-D Reynolds 경사 슬라이더 $h_f(s) = (c_f - \delta) \mp s\,\varphi_k$ (흡입부 $-$, 토출부 $+$), 젖은 길이 = 베인 직선 플랭크(BDC 근처 11.47 mm) | `line_reynolds → slider_film` | §4.11 |
| 부시 접촉 | Greenwood-Tripp 돌기 접촉(곡면·평면 공통 $\sigma, \eta, \beta_a, E'$), 경계마찰 $\mu_b = 0.10$ | `asperity_contact` | `docs/bush_contact_necessity_2026-09.md` |
| 롤러–실린더 시일 | Hertz 선접촉(법선, 항상 바깥쪽 원심력 $m_r\omega^2 e$가 구동) + Coulomb $\mu = 0.10$(마찰·토크) | `rotor_cylinder` | §4.15 |
| 적분 | scipy `solve_ivp` BDF, 18 상태, 4 회전, 180 샘플/회전 | `rotor_bush_dynamics` | §4.14 Numerics |
| 검증 기준해 | 곡면 ↔ long-bearing Sommerfeld, 평면 ↔ 고정 경사 슬라이더 해석해, 저널 ↔ Ocvirk (각 $\le 10^{-4}$) | `long_bearing`, `reynolds_1d` | §4.14 (v) |

## 5. 흔히 쓰는 용어와 실제 구현의 차이

- **저널은 Long bearing이 아니라 Ocvirk(단축)입니다.** 크랭크핀 저널 유막은 `ocvirk_bearing.short_bearing_force`의 단축 베어링 폐형(§4.9)으로 풀고, 스퀴즈 항까지 닫힌 식입니다. `long_bearing.py`는 부시 *곡면* 1-D Reynolds 솔버를 검증하는 Sommerfeld 기준해로만 쓰입니다(§4.14 (v), `results/bush_film/reynolds_curved_vs_long_bearing.png`).
- **Greenwood-Tripp은 충돌 모델이 아니라 돌기 접촉 모델입니다.** 두 거친 면의 돌기 높이 분포($\sigma, \eta, \beta_a$)에서 접촉 압력을 $p_\mathrm{asp} = KE'\sqrt{\sigma/\beta_a}\,F_{5/2}(h/\sigma)$로 주는 준정적 혼합윤활 모델입니다. 유막과 하중을 *나눠* 지며, 분리 $h$가 0 이하가 되어도 정의되어 침투량으로 하중을 냅니다. 부시에는 이것이, 시일에는 Hertz가 쓰인 이유는 접촉 문서 §2.3(이 하중에서 $\Lambda = h/\sigma \approx 1.8$부터 돌기가 받기 시작)입니다.
- **Hertz는 법선, 마찰은 Coulomb.** 실린더–롤러 시일은 침투량 $|O_b| - e$ → Hertz 선접촉 강성으로 법선 $N_c$(평균 $\approx 296$ N, 최대 1455 N)를 얻고, 그 위에 $\mu = 0.10$ Coulomb 마찰을 활주 방향 반대로 얹습니다: $\mathbf{F}_\mathrm{seal} = -N_c\hat u - \mu N_c\,\mathrm{sgn}(v)\,\hat t$. "Hertz 선 마찰"이 아니라 "Hertz 법선 + Coulomb 마찰"입니다.
- **챔버 압력은 적분 안에서 풀지 않습니다.** 포트 타이밍 규칙으로 크랭크각의 함수로 미리 정해 두고(누설·밸브 동역학 무시, 재압축 창은 상한), 롤러 가스 하중과 함께 격자로 보간합니다. 유막의 가스 경계압도 같은 표에서 옵니다. 그래서 부시 거동이 챔버 압력에 되먹임하지는 않습니다.
