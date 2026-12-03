# 기호 정의표 (Notation)

mochi 결합 9-DOF 모델(`rotor_bush_dynamics`)과 그 보고서에서 쓰는 기호를 한 곳에 모았다.
수식은 LaTeX(`$...$`)로 적는다 — 보고서·덱·그림 라벨에서 `O_h`, `ecc_x` 같은 밑줄 표기를
쓰지 않고 이 표의 기호를 쓴다(글꼴 규칙은 `docs/plotting_conventions.md` §5).
근거 절은 `PHYSICS.md`, 코드 이름은 `src/mochi/` 기준.

**기호 개정 (2026-10-12, 사용자).** 롤러 홀 중심 $O_g \to O_h$, 크랭크 핀 중심 $O_j \to O_c$, 롤러 보어 편심 $\mathbf{e}_j \to \mathbf{e}_c$, 곡면 편심 $\mathbf{e}_c \to \mathbf{e}_h$ (편심의 아래첨자 = 기준점: $\mathbf{e}_c = O_b - O_c$, $\mathbf{e}_h = O_p - O_h$). 코드 변수·결과 필드·`.dat` 열 이름(`groove`, `pin`, `e_jx`, `ecc_x` 등)은 바꾸지 않았다. 덱(.pptx)과 덱 생성 스크립트는 아직 옛 기호를 쓴다.

좌표: 실린더 고정 월드 프레임, $x$ 는 베인 가로(IN 쪽 $+$), $y$ 는 베인 방향(챔버 쪽 $+$),
원점은 실린더 중심. 각도는 rad, 반시계 $+$. 압력은 **절대압**.
코드 정의: `mochi.common.frames` (좌표·간극·미끄럼 속도는 여기서만 정의; PHYSICS §8.2).

## 1. 기하

| 기호 | 뜻 | 값 / 단위 | 코드 | 근거 |
|---|---|---|---|---|
| $R_\mathrm{cyl}$ | 실린더 보어 반지름 | 38.5 mm | `cylinder_radius_m` | §3 |
| $R_r$ | 롤러 외경 반지름 | 34.0 mm | `rotor_radius_m` | §3 |
| $e$ | 크랭크 편심(throw) $= R_\mathrm{cyl}-R_r$ | 4.5 mm | `eccentricity_m` | §3 |
| $R_g$ | 롤러 홀(원형 홈) 반지름 (도면 Ø16.001, 2026-10-01) | 8.0005 mm | `cutout_radius_m` | §3.3 |
| $\ell_g$ | 롤러 보어 중심 → 홈 중심 레버 | 25 mm | `cutout_offset_m` | §3.3, §4.14 |
| $R_p$ | 부시 조각 외경 반지름 (도면 Ø15.944, 2026-10-01) | 7.972 mm | `piece_outer_radius_m` | §3.3 |
| $d_f$ | 조각 중심 → 평면 거리 (flat offset) $= R_p - 3.980$ (조각 두께) | 3.992 mm | `flat_offset_m` | §3.3 |
| $t_p = R_p - d_f$ | 부시 조각 두께 ("부시 폭") | 3.980 mm | — | §3.3 |
| $H_b = H - 2\times 0.0085$ | 부시 높이 (축 방향) | 20.983 mm | `AXIAL_CLEARANCE_M` | §3.3 |
| $r_\mathrm{fil}$ | 조각 모서리 필렛 반지름 | 0.5 mm | `fillet_radius_m` | §3.3 |
| $\mathrm{shift}$ | 조각 기준 위치의 자기 쪽 오프셋 | 20 µm | `piece_shift_m` | §3.3, §4.11 |
| $w_v$ | 베인 두께 (half: $w_v/2 = 3.999$ mm), 실측 2026-10-04 | 7.998 mm | `vane_width_m` | §3 |
| $y_\mathrm{tip}$ | 베인 팁 높이 (크랭크 축 쪽 자유단) $= e + 9.0$ | 13.5 mm | `vane_tip_m` | §3.3 |
| $H$ | 실린더 축 높이 | 21 mm | `cylinder_height_m` | §3 |
| $\alpha_h$ | 조각 원통면 반각 (fillet 사이) | 53.05° | `half_arc_rad()` | §4.11 |
| $L_f$ | 평면 직선부 전체 길이 | 11.942 mm | `full_flat_contact_length_m` | §4.11 |
| $L_f(\theta)$ | 젖은 평면 길이 (베인 직선 플랭크 위) | 11.47–11.94 mm | `flat_contact_length_m` | §4.11 |
| $c_c$ | 곡면 공칭 반경 간극 $= R_g - R_p$ | 28.5 µm | `curved_gap` | §4.14 |
| $c_f$ | 평면 간극 (부시 평면 중앙, 순간값) $= d_f \pm x_k - w_v/2$ ($B_S$ $+x_s$, $B_D$ $-x_d$); 기준 위치 $\lvert x_k
vert$ = 20 µm 에서 13 µm. 코드의 공칭값 `flat_gap` 에서 접근량을 뺀 값 (`flat_gap - approach`) — 덱은 v2.0 부터 이 순간값만 $c_f$ 로 쓰고 $\delta_k$ 는 쓰지 않는다 (DRAFT_REVIEW_v4) | µm | `flat_gap - approach` | §4.11 |
| $c_j$ | 크랭크핀 저널 반경 간극 (도면, 2026-10-01) | 11 µm | `JOURNAL_CLEARANCE_M` | §4.9 |
| $R_j$ | 크랭크핀 저널 반지름 (도면 Ø28.236, 2026-10-01); 길이 $L_j = 21$ mm | 14.118 mm | `JOURNAL_RADIUS_M` | §4.9 |
| $\beta_\mathrm{mouth}$ | 홈 챔버 쪽 개구 반각 | 48.5° | `GROOVE_MOUTH_HALF_RAD` | 개정 2026-08 |
| $\beta_\mathrm{ch}$ | 홈 크랭크 쪽 채널 개구 반각 | 45.0° | `GROOVE_CHANNEL_HALF_RAD` | 개정 2026-08 |
| $\beta_\mathrm{land}$ | 실링 랜드 각폭 $= \pi - \beta_\mathrm{mouth} - \beta_\mathrm{ch}$ | 86.5° | `GROOVE_LAND_RAD` | 개정 2026-08 |

## 2. 운동학·자유도

| 기호 | 뜻 | 단위 | 코드 | 근거 |
|---|---|---|---|---|
| $\theta$ | 크랭크각, 상사점 0, 시계방향 $+$ (롤러 $x = e\sin\theta,\ y = e\cos\theta$) | rad | `crank_angle_rad` | §3 |
| $\omega$ | 크랭크 각속도 $= 2\pi f$, $f = 30$ Hz | rad/s | `angular_speed_rad_s` | §3 |
| $O$ | 크랭크축 = 실린더 중심 (월드 원점) | m | — | §3 |
| $O_c$ | 크랭크 핀 중심 (구 $O_j$) $= e(\sin\theta, \cos\theta)$ | m | `pin` | §4.13 |
| $O_b$ | 롤러 보어 중심 $= O_c + \mathbf{e}_c$ | m | `bore` | §4.13 |
| $C$ | 롤러–실린더 접촉점 (시일; $O$ 에서 $O_c$ 방향의 보어 위) | m | — | §4.15 |
| $\mathbf{e}_c = O_b - O_c = (e_{cx}, e_{cy})$ | 롤러 보어 편심 (구 $\mathbf{e}_j$; 보어 − 크랭크 핀), DOF 1–2 | m | `ejx, ejy` | §4.13 |
| $\varepsilon_j = \lvert\mathbf{e}_c\rvert / c_j$ | 저널 편심비 (클램프 0.995) | – | `eps_j` | §4.9 |
| $\varphi_\mathrm{ref}$ | 처방 롤러 자세: 보어→홈 중심 방향각 | rad | `rotor_orientation_rad` | §3 |
| $\psi_\mathrm{ref}$ | 참조기 처방 스윙각 ($\theta$ 만의 함수); 리그 블레이드 자세 $= \psi_\mathrm{ref} + \delta\varphi_r$ | rad | `reference_attitude` | 검증 문서 §7 |
| $\mathbf{r}_\mathrm{pivot}$ | 참조기 부시 시트 중심 (실린더 고정, 28 mm) | m | `pivot` | 검증 문서 §7 |
| $\delta\varphi_r$ | 롤러 자세 편차, DOF 3; $\varphi = \varphi_\mathrm{ref} + \delta\varphi_r$ | rad | `rdev`, `dphi_r` | §4.14 |
| $\hat n, \hat\tau$ | 롤러 프레임 $(\cos\varphi, \sin\varphi)$, $(-\sin\varphi, \cos\varphi)$ | – | `n_hat, tau_hat` | §4.14 |
| $O_h$ | 롤러 홀 중심 (구 $O_g$) $= O_b + \ell_g\hat n$ (처방에서는 베인 중선 위) | m | `groove` | §3, §4.14 |
| $O_{p,k}$ | 조각 $k$ 중심 (원통면 중심), DOF 4–5, 7–8 | m | `inx, iny / outx, outy` | §4.14 |
| $O_s$, $O_d$ | 발표자료 표기: 흡입측 $O_s = O_{p,IN}$, 토출측 $O_d = O_{p,OUT}$; 위치 $(x_s, y_s)$, $(x_d, y_d)$, 자세 $\varphi_s$, $\varphi_d$, 각속도 $\omega_s$, $\omega_d$ (각 중심 둘레). 몸체 약어 $B$ (부시 피스; $B_S$ 흡입측, $B_D$ 토출측), $C$ 로터, $F$ 베인, $H$ 하우징 | m, rad | 같음 | 덱 2026-10-04 |
| $\varphi_k$ | 조각 $k$ 자세 (베인 기준), DOF 6, 9 | rad | `inphi / outphi` | §4.14 |
| $k \in \{\mathrm{IN}, \mathrm{OUT}\}$ | 조각: IN $= +x$ 흡입 쪽, OUT $= -x$ 압축 쪽 | – | `side = +1 / −1` | §4.11 |
| $\mathrm{side}_k$ | $+1$ (IN), $-1$ (OUT); 거울 $x\to -x$ | – | `side` | §4.11 |
| $\beta_{c,k}$ | 조각 원통면 중심 방향 $= (0 \text{ or } \pi) + \varphi_k$ | rad | `arc_center` | §4.14 |
| $\mathbf{e}_h = O_p - O_h = (e_x, e_y)$ | 곡면 편심 (구 $\mathbf{e}_c$; 월드), 랜드 기준 방향 $\beta_e = \operatorname{atan2}(e_y, e_x)$ | m | `ecc_x, ecc_y` | §4.14 |
| $\delta_k$ | 평면 접근량 $= \mathrm{shift} - \mathrm{side}_k\, x_{p,k}$ (0이면 기준) — 코드 전용; 덱에서는 $c_f$ 에 흡수 (위) | m | `approach` | §4.14 |
| $\boldsymbol\delta_{BC}$, $\boldsymbol\delta_{BF}$ | 가시화 시험의 몸체 쌍 상대 자세: 부시–로터(홈) $\to$ 곡면 간극, 부시–베인 $\to$ 평면 간극. 두 간극은 서로 다른 상대 운동으로 정해진다 ($O_h$ 가 베인 중선 위, $e_x = 0$ 인 특수 경우에만 평면 $= \delta_0 - 7$ µm, 곡면 최소 $= c_c - \delta_0$ 로 한 변수에 묶임) | m, rad | — | SPEC Part B §5.7, 덱 v1.7 |
| $\dot y_{p,k}$ | 평면 활주 속도 (월드 $y$) | m/s | `vy_k`, `slide_speed` | §4.14 |
| $(x_{p,k}, y_{p,k})$ | 조각 $k$ 중심 $O_{p,k}$ 의 월드 좌표 (상태 4–5, 7–8) | m | `state[3:5]`, `state[6:8]` | §4.14 |
| $\Omega_c = \tfrac12(\dot\varphi + \dot\varphi_k)$ | 곡면 동반(entrainment) 각속도 (회전하지 않는 $O_h$ 좌표). 부시별 $\Omega_{c,s}$, $\Omega_{c,d}$ | rad/s | `entrainment_c` | §4.14 |
| $\bar u_f = -\tfrac12\dot y_{p,k}$ | 평면 평균 유속 (부시 좌표: 베인이 $-\dot y_{p,k}$ 로 지나감). 부시별 $\bar u_{f,s}$, $\bar u_{f,d}$ (2026-10-12) | m/s | `pad_moves=True` | §4.11 |
| $\dot\varphi - \dot\varphi_k$ | 곡면 상대 전단 각속도 (롤러 스윙) | rad/s | `shear_c` | §4.14 |
| $\beta$ | 홈 둘레 각 (월드, $O_h$ 기준, 반시계 $+$) | rad | `beta` | §4.11 |
| $\beta_\mathrm{mp}$ | 내보내기 축: 조각면 중심 기준, $+$ 챔버 쪽 $= \mathrm{side}_k(\beta - \beta_{c,k})$ | deg | `beta_mouthpos_deg` | data README |
| $s$ | 평면 좌표: 0 = 평면 직선부 전체($L_f$) 중앙, $+$ 챔버 쪽. 젖은 패드는 $s \in [w_\mathrm{wet} - L_f(\theta)/2,\ w_\mathrm{wet} + L_f(\theta)/2]$. solver·접촉·그림 모두 이 기준 (2026-12-03 전에는 solver 가 젖은 패드 중심 기준) | m | `position_m`, `s_mm`, `wetted_pad` | §4.11, §8.2 |

## 2b. 좌표 모듈과 하중 장부 (`mochi.common.frames`; PHYSICS §8.2, 2026-12-03)

| 기호 | 뜻 | 값/단위 | 코드 | 출처 |
|---|---|---|---|---|
| $O_v$, $\varphi_v$ | 베인 기준점(중선 원점)과 자세. 해석에서는 항상 $O_v = O$, $\varphi_v = 0$ (고정); 불변성 시험(T5)만 움직임 | m, rad | `KinematicState.vane` | §8.2 |
| $\mathbf v_v(P)$, $\dot\varphi_v$ | 베인 위 점 $P$ 의 속도와 베인 스핀 (해석에서는 0) | m/s, rad/s | `point_velocity(vane, P)` | §8.2 |
| $\mathbf e_1, \mathbf e_2$ | 베인 축: $\mathbf e_1 = (\cos\varphi_v, \sin\varphi_v)$ (베인 가로), $\mathbf e_2 = \hat{\mathbf z}\times\mathbf e_1$ (베인 방향) | – | `to_frame`, `vector_to_frame` | §8.2 |
| $\tilde x_k$ | 베인 축으로 잰 조각 중심의 가로 위치 $= \mathbf e_1\cdot(O_p - O_v)$ (고정 베인이면 $x_k$) | m | `across_vane` | §8.2 |
| $U_k$ | 유막 9 자유도 평면 막의 미끄럼 속도 $= \mathbf e_2\cdot(\dot O_p - \mathbf v_v(O_p))$ (고정 베인이면 $\dot y_k$; $\dot\varphi_k d_f$ 항 없음) | m/s | `flat_slide_along_vane` | §8.2 |
| $\gamma_{f,k}$ | 평면 패드 기울기 $= -\mathrm{side}_k(\varphi_k - \varphi_v)$ (패드 국소, 거울 처리됨) | rad | `flat_tilt` | §8.2, §4.11 |
| $w_\mathrm{wet}$ | 젖은 패드 중심의 평면 중심 대비 이동 $= \tfrac12\max(L_f - L_f(\theta), 0)$ (solver 의 `pad_centre`) | m | `wet_offset` | §8.2 |
| $\mathbf u, \mathbf v$ | 평면 축: 바깥 법선 $\mathbf u = (\cos, \sin)\beta_{c,k}$ (베인에서 멀어지는 쪽), $\mathbf v = \hat{\mathbf z}\times\mathbf u$; 베인 따라 챔버 쪽은 $\mathrm{side}_k\mathbf v$. 실링 법선 $\mathbf u$ (§4.15) 와 구별 | – | `face_axes` | §8.2 |
| $\mathbf F_\mathrm{partner}, M_\mathrm{partner}$ | 장부 항의 반작용 $= -\mathbf F$, $-(M + (\mathbf r_\mathrm{on} - \mathbf r_\mathrm{partner})\times\mathbf F)$ (Poiseuille 전단은 같은 방향, 곡면 반력은 $O_h$ 에 작용) | N, N m | `frames.reaction` | §8.2 |
| $\mathbf r_\mathrm{on}, \mathbf r_\mathrm{partner}$ | 하중을 받는 몸체·반작용 몸체의 기준점 ($O_b$, $O_p$, $O_c$, $O_v$, $O$) | m | `LoadTerm` | §8.2 |

## 3. 챔버·가스

| 기호 | 뜻 | 값 / 단위 | 코드 | 근거 |
|---|---|---|---|---|
| $V_s(\theta), V_c(\theta)$ | 흡입/압축 챔버 체적 (실제 윤곽) | m³ | `build_cycle_trace` | §3.4 |
| $\theta_\mathrm{s}$ | 흡입 포트 개방각 (베인 중심선에서 크랭크 방향; PHYSICS.md 의 $\varphi$) | 10.4° | `suction_seal_angle_deg` | §3.4 |
| $\theta_\mathrm{c}$ | 압축 시작각 = 흡입 포트 닫힘 (PHYSICS.md 의 $\beta$) | 27.7° | `compression_start_angle_deg` | §3.4 |
| $\Delta\theta_\mathrm{d}$ | 토출 포트 각폭 (PHYSICS.md 의 $\gamma$) | 7.2° | `discharge_port_span_deg` | §3.4 |
| $\theta_\mathrm{r}$ | 재압축각 = 토출 포트 닫힘에서 상사점까지 (PHYSICS.md 의 $\delta$) | 13.2° | `recompression_angle_deg` | §3.4 |
| $\alpha_\mathrm{so}$ | 실링오버 반각 $= \arcsin(w_v/2R_\mathrm{cyl})$ (접촉점이 베인 밑에 숨는 구간 $[-\alpha_\mathrm{so}, \alpha_\mathrm{so}]$) | 5.96° | `seal_over_half_angle_rad` | §3.1 |
| $p_\mathrm{open} = (1+f_v)p_\mathrm{dis}$ | 토출 밸브 개방 압력 ($f_v$ = 0.05) | 3.40 MPa | `valve_rise_fraction` | §3.2 |
| $p_0$ | 재압축 끝 잔류 압력 = 다음 재팽창 시작 압력 (누설 무시 상한) | ≈ 10 MPa | `residual_pa` | §3.4 |
| $A_s(\theta), A_c(\theta)$ | 원형 롤러 근사 챔버 단면적; $F(\psi)$ 는 베인 중심선에서 접촉점까지 쓸린 초승달 면적 | m² | `chamber_areas` | §3.1 |
| $h_\mathrm{ax}(x,y)$ | 실제 윤곽 체적 적분의 축 방향 높이 ($H$, 베인 아래 0, 레지 사이 16.2 mm) | m | `true_chamber_volumes` | §3.4 |
| $p_\mathrm{suc}$ | 흡입 포트 압력 (R22 시험기 6.3 kgf/cm²A; R410A 기존 0.82 MPa) | 0.618 MPa | `SUCTION_PORT_PRESSURE_PA` | §3.2 |
| $p_\mathrm{dis}$ | 토출 포트 압력 (R22 시험기 15.2 kgf/cm²A; R410A 기존 3.24 MPa) | 1.491 MPa | `DISCHARGE_PORT_PRESSURE_PA` | §3.2 |
| $p_\mathrm{rec}$ | 크랭크 쪽(크랭크실) 압력 — 조각이 잠긴 기준압 | 1.569 MPa = 16 kgf/cm²A (절대압) (R22 시험기; R410A 기존 4.0 MPa) | `RECESS_PRESSURE_PA` | §4.14 |
| $n$ | 폴리트로픽 지수 $pV^n = \mathrm{const}$ (R22 시험기; R410A 기존 1.07) | 1.10 | `DEFAULT_POLYTROPIC_EXPONENT` | §3.2 |
| $p_s(\theta), p_c(\theta)$ | 베인 양쪽(흡입/압축실) 순간 압력, 5상 규칙 | Pa | `port_timed_pressures` | §3.4 |
| $\theta_\mathrm{vo}$ | 토출 밸브 개방각 (압력 조건으로 결정) | rad | — | §3.4 |
| $\mathbf{F}_\mathrm{gas}, M_\mathrm{gas}$ | 롤러 가스 힘·모멘트 ($O_b$ 기준). 홈 원호 처리가 모델마다 다르다 (`land_mode`) | N, N·m | `true_gas_load` | §4.5 |
| $\Gamma_w$ | 홈 원호의 젖은 랜드 (회전자 랜드 ∩ 조각 곡면, 처방 자세). 9 자유도: 막 반력, 접촉 모델: 선형 크랭크 쪽 → 챔버 | 84.5–86.5° ×2 | `GrooveArcRegions.wet_in/wet_out` | §4.5 (2026-11-26) |
| $\Gamma_{ch}$ | 홈 원호의 채널 쪽 (두 랜드의 채널 쪽 끝 사이, 홈 바닥), 크랭크 쪽 압력 | 90–92° | `GrooveArcRegions.channel` | §4.5 |
| $\Gamma_m$ | 홈 원호의 챔버 쪽 (랜드의 챔버 쪽 끝 ~ 챔버 쪽), 그 조각의 챔버압 | 0.5–0.8° ×2 | `GrooveArcRegions.mouth_in/mouth_out` | §4.5 |
| $\mathbf{F}_{\mathrm{gas},p,k}$ | 조각 표면 가스 스트립 5개의 합력 | N | `gas_fx, gas_fy` | 개정 2026-08 |
| $\Delta p$ | 크랭크 쪽 − 챔버 압력차 (유막 Poiseuille 편향의 원인) | Pa | — | 문서 2026-09 |

## 3b. 롤러 홈 오일 공간 (`scripts/oil_pocket_pumping.py`, 2026-11-03)

| 기호 | 뜻 | 값 / 단위 | 코드 | 근거 |
|---|---|---|---|---|
| $V_o(\theta)$ | 롤러 홈 오일 공간 부피: 홈 안, 부시 밖, 홈 중심 아래 + 베인 전체 두께 아래 부시 슬롯 (크랭크 쪽 압력 오일) | m³ | `pocket_volume` | 사용자 2026-11-03 |
| $Q_o = -\omega\,\mathrm{d}V_o/\mathrm{d}\theta$ | 베인 플런저가 오일 공간에서 밀어내는 유량 (+ = 밖으로) | m³/s | `q` | — |
| $\Delta p_o$ | 오일 공간 압력 − 크랭크 쪽 압력 (준정적) | Pa | `dp` | — |
| $A_o(\theta)$ | 오일 공간 출구 최소 단면적 = 크랭크 쪽 채널 (11.31 × (2.9 + 3.4) mm) − 베인 레지 ($b_v$ × 2.4 mm × 2): 레지 밑 틈 0.5 / 1.0 mm + 레지 옆 크랭크 쪽 채널 전체 깊이 ≈ 32.9 mm²; 롤러 기울기로 29.5–33 mm², 하사점 부근은 레지가 코어를 벗어나 (팁–홈 원 사이 창) 최대 45.3 mm² | m² | `outlet` (`CHANNEL_W`, `GAP_H`, `RECESS_H`) | 사용자 2026-11-08, 형상 |
| $L_o(\theta)$ | 출구 등가 길이 $=(L_o/A_o)\,A_o$: 채널 폭 열마다 홈 원 바닥 → 롤러 보어 가장자리 (레지 밑 틈 / 크랭크 쪽 채널 직렬), 열 병렬; 1.9–4.4 mm | m | `outlet` | 형상 (사용자 2026-11-08) |
| $\zeta$ | 출입구 손실 계수 (입구 0.5 + 출구 1.0) | – | `ZETA` | 가정 |
| $\rho_o$, $\mu_o$ | 오일 밀도, 점도 (POE VG32, 75 °C) | kg/m³, Pa·s | `density_kg_m3`, `LUBRICANT_VISCOSITY_PA_S` | `mochi.common.oil` |
| $K_o$ | 오일 체적탄성계수 (1.5 GPa; 냉매 기포 시 0.2 GPa) | Pa | `K_OIL` | 가정 |
| $f_H$ | 오일 공간 헬름홀츠 주파수 $\sqrt{K_o A_o/(\rho_o L_o V_o)}/2\pi$ (회전 중 최소값) | Hz | `helmholtz_hz` | — |

## 4. 유막

| 기호 | 뜻 | 값 / 단위 | 코드 | 근거 |
|---|---|---|---|---|
| $\mu$ | 윤활유 점성 (dynamic viscosity): ISO VG 32 polyol ester oil 중앙값, 섬프 75 °C 잠정, 냉매 희석 미반영 (기존 POE VG68 0.010 Pa·s) | 9.54 mPa·s | `LUBRICANT_VISCOSITY_PA_S` (`mochi.common.oil`) | §3.6 |
| $h_c(\beta)$ | 곡면 진짜 간극 $= c_c - (e_x\cos\beta + e_y\sin\beta)$ (음수 = 침투) | m | `h_gap`, `curved_separation` | §4.14, 문서 2026-09 |
| $h_f(s)$ | 평면 간극 $= c_f \mp s\,\varphi_k$ (흡입부 $-$, 토출부 $+$; $s$ 는 두 조각 모두 world $+y$, $\varphi_k$ 반시계 +. $c_f$ 순간값; 코드 표기로는 $(c_f^{\mathrm{nom}} - \delta_k) + s\,\gamma_k$, $\gamma_k = -\mathrm{side}\,\varphi_k$, 2026-10-10) | m | `film`, `h_gap` | §4.11 |
| $h_\mathrm{film}$ | 솔버가 푼 유막 (닫힌 구간 제외, $\ge h_\mathrm{min}$) | m | `film_m`, `inc/inf/outc/outf` | 개정 2026-08 §6.10 |
| $h_\mathrm{min}$ | 유막 영역 종료 문턱 (`_MIN_FILM_M`) | 0.05 µm | `_MIN_FILM_M` | 개정 2026-08 |
| $h_u, h_l$ | 참조기 부시 상·하 에지 유막 (J08 측정량; `.dat` 열 `h_upper`/`h_lower`) | µm | `upper, lower` | 검증 문서 §2 |
| $[\beta_\mathrm{s}, \beta_\mathrm{e}]$ | 랜드 ∩ 조각면 중 유막이 열린 구간 | rad | `beta_start, beta_end` | `open_film_interval` |
| $[\beta_\mathrm{ls}, \beta_\mathrm{le}]$ | 실링 랜드 (롤러 자세에 실려 ±10.37° 스윙) | rad | `rotor_land_interval` | 개정 2026-08 |
| $p_\mathrm{cav}$ | 캐비테이션 floor (절대압) | 0 MPa | `BUSH_CAVITATION_PRESSURE_PA` | 개정 2026-08 |
| $\mathbf{F}_{c,k}$ | 곡면 유막 힘 (조각에, 반경 방향 + Poiseuille 편향) | N | `fc_x, fc_y`, `arc_film_force` | §4.11 |
| $N_{f,k}$ | 평면 유막 법선력 (베인에서 조각을 밀어냄, $\hat u_k$ 방향) | N | `slider.normal_force_n` | §4.11 |
| $M_{f,k}$ | 평면 유막 모멘트 ($O_p$ 기준) | N·m | `slider.moment_nm` | §4.11 |
| $\hat u_k = (\cos, \sin)\beta_{c,k}$ | 평면 바깥 법선 (IN $+\hat x$, OUT $-\hat x$) | – | — | §4.14 |
| $\mathbf{F}_j$ | 크랭크핀 저널 유막 힘 (Ocvirk 단축) | N | `f_jx, f_jy` | §4.9 |
| $\varepsilon, \dot\varepsilon$ | 저널 편심비 ($= \varepsilon_j$), 그 변화율 (squeeze) | –, 1/s | `short_bearing_force` | §4.9 |
| $\psi_j$ | 저널 attitude angle: 하중 방향에서 중심선(line of centres, 핀 중심 → 보어 중심)까지의 각. 정상 Ocvirk π-film 에서 $\tan\psi_j = \pi\sqrt{1-\varepsilon^2}/(4\varepsilon)$. 몸체 자세각 $\varphi$, $\varphi_k$ 와 다른 양 — "자세각"이라 부르지 않는다 | rad | `OcvirkForce.attitude_angle_rad` | §4.9 |
| $\chi_j = \operatorname{atan2}(e_{cy}, e_{cx})$, $\dot\chi_j$ | 저널 중심선의 월드 방향각과 그 회전 속도(whirl). Ocvirk 쐐기 속도는 $\Omega - \dot\chi_j$. 코드·PHYSICS.md 주석의 `psi_dot`, `attitude_rate` 는 이 $\dot\chi_j$ 이며 $\psi_j$ 의 시간 미분이 아니다 | rad, rad/s | `attitude_rate` (`_film_force_on_rotor`) | §4.9 |
| $M_{\mathrm{fric},j}$ | 저널 편심 마찰 토크 | N·m | `eccentric_friction_torque_nm` | §4.7 |
| $S$ | Sommerfeld 수 $(\mu\Omega/2\pi)/P\,(r/c)^2$ | – | — | 문서 2026-09 §2.2 |

## 4b. 유량 기준 관성 지도 (`scripts/inertia_map_q.py`, 2026-11-05)

| 기호 | 의미 | 값·단위 | 코드 이름 | 출처 |
|---|---|---|---|---|
| $\delta$ | 판 깊이. 앞 문서와 덱의 $\Delta_p$ 와 같음 | µm | `dig_um`, `delta_um` | `docs/INERTIA_MAP_FLOW_SPEC.md` |
| $\Delta p_\mathrm{film}$ | 막 양끝 압력차 (크랭크 쪽 − 챔버 쪽) | Pa | `dp_film` | 명세 §3.2 |
| $B$ | 부시 축방향 길이. 해석 코드의 막 높이 (실린더 높이 $H$ − 양쪽 축 간극). 이 지도에서만 쓰며, 덱의 몸체 약어 $B$ 와 다름 | 20.983 mm | `height`, `height_m` | 명세 §3.1 |
| $L_\mathrm{ref}$ | 그 프레임에서 푼 막의 길이 (곡면은 막 호 길이) | m | `l_ref` | 명세 §3.1 |
| $Re_q$ | 유량 기준 간극 Reynolds number $= \lvert q\rvert/\nu$ (막 평균 속도와 $h$ 기준 관성력 대 점성력) | – | `re_q` | 명세 §3.2 |
| $Re^*_q$ | 유량 기준 reduced Reynolds number $= Re_q\,h/L_\mathrm{ref}$ (압력 유동의 대류 관성 대 점성력) | – | `re_star_q` | 명세 §3.2 |
| $Re^*_U$ | 미끄럼 기준 reduced Reynolds number $= \lvert U\rvert h^2/(\nu L_\mathrm{ref})$ (전단 유동의 대류 관성 대 점성력) | – | `re_star_u` | 명세 §3.2 |
| $Re_{\dot h}$ | squeeze Reynolds number $= \lvert\dot h\rvert h/\nu$ (압착 유동의 순간 관성 대 점성력) | – | `re_hdot` | 명세 §3.2 |
| $Re_s$ | 진동형 squeeze Reynolds number $= \omega_c h^2/\nu$ (크랭크 주기 시간 관성 대 점성력) | – | `re_s` | 명세 §3.2 |
| $\varepsilon_h$ | 막 기울기 $= \lvert\partial h/\partial s\rvert$ | – | `slope` | 명세 §3.2 |
| $h_\mathrm{th}$ | 막 흐름 경로의 목 두께 (캐비테이션 점 제외). 명세의 $h_\mathrm{min}$; 이 표의 $h_\mathrm{min}$ (`_MIN_FILM_M`) 과 다름 | m | `h_throat`, CSV `h_min_um` | 명세 §3.2 |
| $\dot m_\mathrm{max}$ | 오리피스 상한 $= C_d h_\mathrm{th} B\sqrt{2\rho\lvert\Delta p_\mathrm{film}\rvert}$ | kg/s | `m_max` | 명세 §3.2 |
| $\Lambda$ | 오리피스 상한 비 $= \lvert\dot m_\mathrm{end}\rvert/\dot m_\mathrm{max}$ ($C_d = 1$). 윤활 막 파라미터 $\Lambda$ 와 무관 | – | `lambda` | 명세 §3.2 |

## 4c. 오일 공간 압축성 판정과 막 질량 오차 (`scripts/oil_pocket_compress.py`, `scripts/film_mass_error.py`, 2026-11-10)

| 기호 | 의미 | 값·단위 | 코드 이름 | 출처 |
|---|---|---|---|---|
| $Q_L$ | 곡면 막 크랭크 쪽 끝 누설 (흡입 $Q_{L,S}$ + 토출 $Q_{L,D}$), 오일 공간에서 나가는 쪽 + | m³/s | `in_curved_recess`, `out_curved_recess` ÷ $\rho_o$ | 명세 2절 |
| $p_\mathrm{sat}$ | 섬프 포화압 (= 토출압): 제품압력 2.349 MPa, SEER A 1.676 MPa | Pa | `p_sat` | 명세 2절 |
| $\beta_l$ | 오일 액체 체적탄성계수 | 1.5 GPa | `BETA_L` | 명세 2절 |
| $\kappa$ | Wood 식의 기체 폴리트로픽 지수 | 1.1 | `KAPPA` | 명세 3.3절 |
| $\alpha$, $\alpha_0$ | 오일 공간 기체 체적분율, `frozen` 모델의 $p_r$에서의 값 (2 %) | – | `alpha`, `ALPHA0` | 명세 3.3절 |
| $G_\mathrm{lam}$ | 출구 유로 층류 전도도 ($1/G_\mathrm{lam}$ = 층류 저항) | m³/(s·Pa) | `r_lam` (= $1/G_\mathrm{lam}$) | `oil_pocket_pumping.py` |
| $f_{95}$ | 구동 신호 $-\mathrm{d}V_o/\mathrm{d}t - Q_L$의 스펙트럼 에너지 95 %를 담는 주파수 | Hz | `f95` | 명세 3.4절 |
| $K_\mathrm{crit}$, $\alpha_\mathrm{crit}$ | $f_{H,\min} = 3 f_{95}$가 되는 체적탄성계수와 그에 해당하는 $p_r$에서의 기체 분율 | Pa, – | `K_crit`, `alpha_crit` | 명세 3.4절 |
| $R_c$ | 결합 비 $\lvert\Delta p_o\rvert/\lvert\Delta p_\mathrm{film}\rvert$ (누설 펄스 동안, 참고 지표) | – | `Rc` | 명세 3.5절 |
| $Q_\mathrm{end}$ | 막 끝 질량 유량 (부시 좌표, 챔버 쪽 +) | mg/s | `{막}_{recess,chamber}` | `fluctuation_diag._film_ends` |
| $E$ | 막 질량 오차 = 유입 − 유출 − $\mathrm{d}V/\mathrm{d}t$ (해석기 유한체적 면 유량, 저장된 정의) | mg/s | `{막}_mass_error`, `E_face` | 계획서 4.1 |
| $E_\mathrm{disc}$, $E_G$ | $E$의 셈 불일치 부분 (클램프 없는 해에 같은 식) 과 Gümbel 부분 $E - E_\mathrm{disc}$ | mg/s | `E_face_unclamped`, `E_face - E_face_unclamped` | `results/film_mass_error/report.md` |

## 5. 접촉·마찰

| 기호 | 뜻 | 값 / 단위 | 코드 | 근거 |
|---|---|---|---|---|
| $\sigma$ | 합성 돌기 거칠기 (RMS) | 0.53 µm | `roughness_m` | `asperity_contact` |
| $\beta_a$ | 돌기 정점 반지름 (표에서만 $\beta_a$; 코드·G-T 원문은 $\beta$) | 10 µm | `DEFAULT_SUMMIT_RADIUS_M` | `asperity_contact` |
| $\eta$ | 돌기 면밀도 | $10^{10}$ /m² | `DEFAULT_SUMMIT_DENSITY_PER_M2` | `asperity_contact` |
| $\eta\beta_a\sigma$ | Greenwood-Tripp 거칠기 군 | ≈ 0.053 | — | `asperity_contact` |
| $E'$ | G–T 환산 탄성계수, $1/E' = (1-\nu_1^2)/E_1 + (1-\nu_2^2)/E_2$. 곡면 114.2 GPa (SKH51–SKD11), 평면 110.7 GPa (SKH51–STS 440C); 115 GPa는 `reference.py`용 강–강 기본값 | Pa | `E_PRIME_BUSH_ROLLER_PA`, `E_PRIME_BUSH_VANE_PA` | §4.13 (2026-11-26) |
| $E'_\mathrm{seal}$ | 시일 Hertz 환산 탄성계수 $E' = 2/[(1-\nu_1^2)/E_1 + (1-\nu_2^2)/E_2]$ (SKD11–STS 440C) | 223.7 GPa | `E_PRIME_SEAL_PA` | §4.15 |
| $K = \tfrac{16\sqrt2}{15}\pi(\eta\beta_a\sigma)^2$ | G-T 계수 | ≈ 1.33e−2 | — | 문서 2026-09 §2.3 |
| $p_\mathrm{asp}(h) = K E'\sqrt{\sigma/\beta_a}\,F_{5/2}(h/\sigma)$ | 돌기 접촉 압력 | Pa | `greenwood_tripp_pressure` | `asperity_contact` |
| $F_{5/2}(\cdot)$ | G-T 표준 적분 (Gauss 분포) | – | — | `asperity_contact` |
| $\Lambda = h/\sigma$ | 유막 파라미터 (이 하중에서 $\Lambda\approx1.8$부터 돌기가 받음) | – | `lambda_` | 문서 2026-09 §2.3 |
| $\mathbf{F}_{\mathrm{asp},c,k}$ | 곡면 돌기 접촉 합력 (랜드 전체, 반경 방향) | N | `asp_c_x, asp_c_y`, `asp_c_load` | 개정 2026-08 |
| $F_{\mathrm{asp},f,k}, M_{\mathrm{asp},k}$ | 평면 돌기 접촉 법선·모멘트 | N, N·m | `asp_force, asp_moment` | 개정 2026-08 |
| $\mu_b$ | 경계마찰 계수 (돌기 하중에 곱함, 평면·곡면 공통) | 0.10 | `FLAT_BOUNDARY_COEFF` | 개정 2026-08 |
| $\mathbf{F}_{\mathrm{fric},k}$ | 조각 마찰 합: 평면 Couette + $\mu_b F_{\mathrm{asp},f}$, 곡면 Couette 전단 + $\mu_b F_{\mathrm{asp},c}$ | N | `fric_fx, fric_fy` | `_flat_tangential_on_piece` |
| $v_\mathrm{ref}, \Omega_\mathrm{ref}$ | Coulomb 정칙화 기준 (활주 1 mm/s, 스핀 0.01 rad/s) | m/s, rad/s | `_FRICTION_*_REF` | `rotor_bush_dynamics` |
| $N_c$ | 롤러–실린더 시일 법선 (= 덱의 $F_\mathrm{seal}$). 9 자유도: Hertz 선접촉; 접촉 모델(G-T 6/7 자유도): 0 (부정정, 원심력은 크랭크 핀), 상한 민감도 $m_r\omega^2 e$ | N | `seal_load`, `Bush6Config.seal_normal_n` | §4.15, 2026-11-26 |
| $\mu$ (시일) | 시일 Coulomb 마찰 계수 | 0.10 | `ROTOR_CYLINDER_FRICTION_COEFF` | §4.15 |
| $\hat u = O_b/\lvert O_b\rvert$ | 시일 법선 (롤러 중심에서 바깥) | – | `u_sx, u_sy` | §4.15 |
| $\mathbf{F}_\mathrm{seal} = -N_c\hat u - \mu N_c\,\mathrm{sgn}(v)\hat t$, $M_\mathrm{seal} = -R_r\mu N_c\,\mathrm{sgn}(v)$ | 시일 힘·모멘트 | N, N·m | `seal_fx, seal_fy, seal_moment` | §4.15 |
| $\delta_s = \lvert O_b\rvert - e$ | 실링(롤러–실린더) 침투량 (평면 접근량 $\delta_k$와 구별) | m | `overlap` | §4.15, 접촉 문서 §3 |
| $Q = (\delta_s L^{0.8}/C_P)^{1/0.9}$ | Palmgren 선접촉 하중 (= $N_c$) | N | `hertz_line_contact_force_n` | 접촉 문서 §3 |
| $C_P$ | Palmgren 선접촉 계수 (mm·N 단위계). 베어링강 기본 $3.84\times10^{-5}$; R22 시일은 $E'$ 비로 고친 값 | $3.96\times10^{-5}$ | `SEAL_PALMGREN_COEFF` (기본: `PALMGREN_LINE_CONTACT_COEFF`) | §4.15 |
| $\epsilon_s$ | 시일 접촉 개시 정칙화 폭 | 30 nm | `contact_smoothing_m` | 접촉 문서 §3 |

## 5b. 막 없는 접촉 모델 (`scripts/bush6_contact.py`, 2026-11-22)

유막 없이 조각을 강체 + 점 접촉으로 푸는 모델(`src/mochi/gt7/bush_contact6.py`, `docs/BUSH_6DOF_CONTACT_MODEL_SPEC.md`). 간극 $h_c(\beta)$, $h_f(s)$는 4절의 참 간극 그대로다.

| 기호 | 뜻 | 값 / 단위 | 코드 | 근거 |
|---|---|---|---|---|
| M0, M1, M2 | 롤러 모델: M0 위치·자세 처방, M1 위치 처방 + $\delta\varphi_r$ 모멘트 평형, M2 $\mathbf{e}_c(\theta)$·$\delta\varphi_r(\theta)$를 9 자유도 결과에서 재생 | – | `Bush6Config.roller` | 명세 1.2, 4 |
| (A), (B) | 준정적 접촉 평형 / 동역학 적분 | – | `solve_static_orbit`, `integrate_dynamic` | 명세 3 |
| $O_{p,\mathrm{ref},k} = O_c + \ell_g\hat n(\varphi_\mathrm{ref}) + \mathrm{side}_k\,\mathrm{shift}\,\hat x$ | 조각 기준 위치 (처방 운동, $\varphi_{k,\mathrm{ref}} = 0$); 편차의 원점 | m | `piece_reference` | 명세 2.1 |
| $N_i$ | 접촉 절점 $i$의 법선력 $= p_i\,\Delta A_i$ | N | `FaceResult.normal_n` | 명세 2.4 |
| $\Delta A_i$ | 절점 면적 $= H\,\Delta s_i$ (사다리꼴 가중, 양끝 절반) | m² | `w_c`, `w_f` | 명세 2.4 |
| $f_{t,i}$ | 절점 마찰력 (정칙화 Coulomb, $-\mu_b N_i v_\mathrm{rel}/\sqrt{v_\mathrm{rel}^2+v_\mathrm{ref}^2}$) | N | `FaceResult.friction_n` | 명세 2.4 |
| $\chi$ | Hunt–Crossley 접촉 감쇠 계수, $p = p_\mathrm{law}(h)\max(1-\chi\dot h, 0)$ | 300 s/m | `chi_s_per_m` | 명세 2.4, V4 |
| $c_e$ | 반발계수 (충돌 전후 법선 속도 비, 1 = 완전 탄성); G–T 단일 절점에서 $\chi = 300$ s/m → 0.833 | – | — | V4 |
| $v_\mathrm{imp}$ | 충돌 직전 법선 접근 속도; Hunt–Crossley 근사 $\chi = 3(1-c_e)/(2v_\mathrm{imp})$에 쓰임 | m/s | — | 명세 2.4 |
| $v^-$ | 기준 충돌 속도 | 1 mm/s | — | 명세 2.4 |
| $\ell_w$ | Winkler 층 두께, $p = E'\max(-h, 0)/\ell_w$ (민감도) | 1, 4 mm | `winkler_length_m` | 명세 2.4 |
| $\mu_j$ | 저널 등가 마찰 계수, $M_j = -\mu_j R_j\lvert\mathbf F_j\rvert\,\mathrm{sgn}(\dot\varphi+\omega)$ | 0.01 | `mu_j` | 명세 2.6 |
| $\mu_s$ | 시일 마찰 계수 (이 모델의 시일 법선은 $N_c = m_r\omega^2 e$로 닫음) | 0.10 | `mu_s` | 명세 2.6 |
| $\xi$ | 압력 중심 $\in[-1, 1]$, $+$ = 챔버 쪽 (평면 $s_\mathrm{cp}/(L/2)$, 곡면 합력 방향을 랜드 안에서 정규화). 유막 파라미터 $\Lambda$와 무관 | – | `xi_*` | 명세 6.1 |
| `off` / `recess` / `face` / `mouth` | 면별 접촉 배치: 법선 합 $< 1$ N / $\xi < -0.6$ / $\lvert\xi\rvert\le 0.6$ / $\xi > 0.6$ | – | `class_*` | 명세 6.1 |
| $\mathbf F_B$, $M_B$ | 부시(곡면 절점 반력)가 롤러에 주는 힘과 $O_b$ 기준 모멘트 | N, N·m | `FBx, FBy, MB` | 명세 2.6 |
| $M_{B,\mathrm{req}}$ | M0: 처방 롤러 운동에 필요한 부시 모멘트 $= I_r\ddot\varphi_\mathrm{ref} + m_r(\mathbf r_{G/B}\times\mathbf a_{O_b})_z - M_\mathrm{gas} - M_\mathrm{seal} - M_j$ | N·m | `MB_req` | 명세 7.1 |
| $R_M$ | M2: 재생한 롤러 운동의 모멘트 평형 잔차 $= I_r\ddot\varphi + m_r(\mathbf r_{G/B}\times\mathbf a_{O_b})_z - \Sigma M$ | N·m | `RM_resid` | 명세 7.1 |
| $\mathbf F_j$ | 저널 반력 (롤러 병진 평형에서): $m_r\mathbf a_{G,r} - \mathbf F_\mathrm{gas} - \mathbf F_\mathrm{seal} - \mathbf F_B$ | N | `Fjx, Fjy` | 명세 2.6 |
| $s_c = R_p\beta_\mathrm{mp}$ | 곡면 간극 그림의 호 길이 좌표 ($+$ 챔버 쪽) | mm | `s_curved_mm` | 명세 7.5 |
| $s$ (평면 그림) | 평면 직선부 중앙 기준, $+$ 챔버 쪽, $\pm L_f/2 = \pm5.971$ mm; 젖지 않은 끝은 비움 | mm | `s_flat_mm` | 명세 7.5 |
| $E_\mathrm{abs}$, $E_\mathrm{var}$ | 실험 간극과의 RMS 차: 절대 / 각 자료의 한 바퀴 중앙값을 뺀 변화 성분 | µm | `exp_compare.csv` | 명세 6.4 |
| $r_\mathrm{min}$, $\Delta s^*$ | $h_\mathrm{min}(\theta)$ 상관계수 / 최소 간극 위치의 RMS 차 | –, mm | `exp_compare.csv` | 명세 6.4 |

## 6. 질량·관성·운동방정식

| 기호 | 뜻 | 값 / 단위 | 코드 | 근거 |
|---|---|---|---|---|
| $m_r$ | 롤러 질량 (SKD11) | 0.2697 kg (CAD 0.275 kg × 7700/7850) | `ROTOR_MASS_KG` | §4.8 |
| $I_r$ | 롤러 관성 ($O_b$ 기준, SKD11) | 2.070e−4 kg·m² (CAD 2.11e−4 × 7700/7850) | `rotor_inertia_kg_m2` | §4.8 |
| $m_p$ | 조각 질량 (SKH51) | 6.567 g (CAD 6.341 g × 8130/7850) | `piece_mass_kg` | §4.8 |
| $I_p$ | 조각 관성 ($O_p$ 기준, 평행축) | ≈ 2.8e−7 kg·m² | `_piece_inertia_about_centre` | §4.14 |
| $P$, $G$ | 운동방정식 기준점 (롤러 $O_b$, 조각 $O_{p,k}$) 과 그 물체의 질량중심 | m | — | `rigid_body_accelerations` |
| $\mathbf{r} = G - P$ | 질량중심 오프셋 (롤러 0.074 mm (CAD), 조각 5.63 mm); 병진–회전을 3×3 질량 행렬로 결합 | m | `cm_offset_x, cm_offset_y` | `rigid_body_accelerations` |
| $\mathbf{a}_P$ | 기준점의 절대 가속도 (롤러는 $\ddot{\mathbf{e}}_c = \mathbf{a}_{O_b} + \omega^2 O_c$ 로 편차에 환산) | m/s² | `a_bx, a_by` | §4.13 |
| $m_r\omega^2 O_c$ | 회전 기준계 보정 (원심) | N | — | §4.13 |
| $-I_r\ddot\varphi_\mathrm{ref}$ | 기준 자세 관성 보정 | N·m | `phi_ddot_ref` | §4.14 |

$$m_r\,\ddot{\mathbf{e}}_c = \mathbf{F}_\mathrm{gas} + \mathbf{F}_j + \sum_k(-\mathbf{F}_{c,k}^{\,\mathrm{tot}}) + \mathbf{F}_\mathrm{seal} + m_r\omega^2 O_c$$

$$I_r\,\delta\ddot\varphi_r = M_\mathrm{gas} + M_{\mathrm{fric},j} + \sum_k\big[(O_h - O_b)\times(-\mathbf{F}_{c,k}^{\,\mathrm{tot}})\big]_z - \sum_k M_{\mathrm{sh},k} + M_\mathrm{seal} - I_r\ddot\varphi_\mathrm{ref}$$

$$m_p\,\ddot O_{p,k} = \mathbf{F}_{c,k} + \mathbf{F}_{\mathrm{asp},c,k} + N_{f,k}\hat u_k + F_{\mathrm{asp},f,k}\hat u_k + \mathbf{F}_{\mathrm{gas},p,k} + \mathbf{F}_{\mathrm{fric},k},\qquad
I_p\,\ddot\varphi_k = M_{f,k} + M_{\mathrm{asp},k} + M_{\mathrm{gas},p,k} + M_{\mathrm{fric},k}$$

여기서 $\mathbf{F}_{c,k}^{\,\mathrm{tot}} = \mathbf{F}_{c,k} + \mathbf{F}_{\mathrm{asp},c,k} + (\text{곡면 전단}) + (\text{곡면 경계마찰})$ 는 곡면 랜드가 조각에 주는 모든 힘이고, 그 반작용이 롤러 홈에 걸린다. $M_{\mathrm{sh},k}$ 는 곡면 전단 모멘트.

## 7. 수치·내보내기

| 기호 | 뜻 | 값 | 코드 |
|---|---|---|---|
| $N_\mathrm{rev}$ | 적분 회전 수 (마지막만 보관) | 4 | `revolutions` |
| $N_\theta$ | 회전당 출력 샘플 | 180 (2° 간격, 위상 1.96°) | `samples` |
| $N_\beta, N_s$ | 곡면/평면 유막 격자점 | 121 / 81 (분리값 인용 시 $N_\beta\ge481$) | `n_beta, n_s` |
| rtol, atol | BDF 허용오차 (위치 1e−10, 저널 1e−11, 속도 1e−6) | — | `rtol, atol, velocity_atol` |
| $\mathbf{s}$ | 상태벡터 (18성분: 위치·자세 9 + 그 변화율 9) | — | `state`, `y` |
| $\Delta t$ | 적분 스텝 크기 (유막 $h$ 와 충돌하므로 보고서에서는 $\Delta t$) | s | `h`, `h_abs` |
| $k$ (적분기 장에서만) | BDF/NDF 차수 1–5. 다른 장의 조각 첨자 $k$ 와 겹치므로 적분기 슬라이드·절 안에서만 쓴다 (DRAFT_REVIEW_v2, 2026-10-04; 이전 문서의 $q$ 차수 표기를 대체) | – | `order` |
| $q$ | 뉴턴 반복 번호 0–3 (최대 4회, `NEWTON_MAXITER`) | – | `k` (in `solve_bdf_system`) |
| $\nabla^j\mathbf{s}_n$ | $j$ 차 후진차분 ($\nabla^0\mathbf{s}_n = \mathbf{s}_n$) | — | `D[j]` |
| $\mathbf{s}^{*}_{n+1}$ | 예측값 $= \sum_{j=0}^{k}\nabla^j\mathbf{s}_n$ (외삽, $\mathbf{f}$ 평가 없음) | — | `y_predict` |
| $\mathbf{d}$ | 뉴턴 누적 보정량 $= \mathbf{s}_{n+1} - \mathbf{s}^{*}_{n+1}$ | — | `d` |
| $\gamma_k, \kappa_k, \alpha_k$ | NDF 계수 ($\gamma_k = \sum_{i\le k} 1/i$, $\alpha_k = (1-\kappa_k)\gamma_k$) | – | `gamma, kappa, alpha` |
| $c = \Delta t/\alpha_k$, $\boldsymbol\psi = \sum_{j=1}^{k}\gamma_j\nabla^j\mathbf{s}_n/\alpha_k$ | 뉴턴 계의 스텝 상수와 과거 이력 상수항: $(I - cJ)\Delta\mathbf{s} = c\mathbf{f} - \boldsymbol\psi - \mathbf{d}$ | – | `c, psi` |
| $C_k = \kappa_k\gamma_k + \tfrac{1}{k+1}$ | 국소오차 상수 (순수 BDF는 $\tfrac{1}{k+1}$); 오차 $C_k\mathbf{d}$ | – | `error_const` |
| $\mathbf{w}$ | 오차 척도 atol $+$ rtol$\,\lvert\mathbf{s}\rvert$ (RMS 노름의 분모) | — | `scale` |
| $\rho_N$, $\tau_N$ | 뉴턴 수렴률 $\lVert\Delta\mathbf{s}^{(q)}\rVert/\lVert\Delta\mathbf{s}^{(q-1)}\rVert$, 수렴 문턱 $\max(10\epsilon/\mathrm{rtol}, \min(0.03, \sqrt{\mathrm{rtol}}))$ ($= 3.2\times10^{-3}$) | – | `rate`, `newton_tol` |
| $\sigma_s$ | 스텝 안전계수 $0.9(2\cdot4+1)/(2\cdot4+n_\mathrm{iter})$ | – | `safety` |
| $\lambda$ | 자코비안 $\partial\mathbf{f}/\partial\mathbf{s}$ 의 고유값; $\operatorname{Re}\lambda$ 증감률, $1/\lvert\operatorname{Re}\lambda\rvert$ 시간상수 | 1/s | — |
| $S$ | stiffness ratio $\max\lvert\operatorname{Re}\lambda\rvert / \min\lvert\operatorname{Re}\lambda\rvert$ ($\operatorname{Re}\lambda<0$ 인 모드): 가장 빠른 모드와 가장 느린 모드의 시간 척도 비 (Byrne & Hindmarsh 1975 §1). 1800 rpm 궤도 위 한 상태에서 $\approx 3\times10^{8}$ (`archive/scripts/C_integrator/bdf_stiffness_compressor.py`) | – | — |
| $a_j$ | 일반형 BDF 계수 $\sum_{j=0}^{k} a_j\mathbf{s}_{n+1-j} = \Delta t\,\mathbf{f}(t_{n+1},\mathbf{s}_{n+1})$ (Byrne & Hindmarsh 식 2.3 의 $\alpha_{n,i}$; NDF 계수 $\alpha_k$ 와 구분). $k=1$: $a_0=1, a_1=-1$ | – | — |
| $\mathbf{G}$, $E$ | 보정식 잔차 (B&H 식 2.22, 뉴턴 $(I-cJ)\Delta\mathbf{s}=-\mathbf{G}$) 와 정규화 국소오차 ($E\le1$ 이면 채택) | – | — |
| $\rho$ | 자코비안 스펙트럼 반경 $\max\lvert\lambda\rvert$; 양해법 안정 한계를 정함 (RK4: $\Delta t\,\rho \le 2.78$) | 1/s | `rho` |
| $s_{n+1}/s_n$ | 한 스텝 증폭: 자코비안 고유모드 하나가 $\Delta t$ 한 스텝에 몇 배가 되는가. 정확해 $e^{\lambda\Delta t}$, explicit Euler $1+\lambda\Delta t$, BDF1 $1/(1-\lambda\Delta t)$ (덱 p.19, `archive/scripts/C_integrator/bdf_one_step_amplification.py`) | – | — |
| $s_\mathrm{RKC}$ | RKC(Runge–Kutta–Chebyshev) 단 수; 실축 안정 구간 길이 $\approx 0.653\,s_\mathrm{RKC}^2$ | – | `rkc_stages` |
| $\alpha_\mathrm{A}$ | A($\alpha$) 안정 쐐기 반각 (차수 1–2 90°, 3 86.03°, 4 73.35°, 5 51.84°) | deg | — |
| $n_\mathrm{fev}, n_\mathrm{jev}, n_\mathrm{lu}$ | 우변·자코비안·LU 호출 수 ($n_\mathrm{fev}$ 는 자코비안 열을 **포함하지 않음**) | – | `nfev, njev, nlu` |
| $\dot W$ | 채널별 마찰 손실 (Couette / Poiseuille / 경계) | W | `*_friction_power_w` |
| `physics` | 물리 소스 지문 (.npz/.dat 스탬프) | 12 hex | `physics_fingerprint` |
| `wetted` | 내보내기 열: 1 = 유막 구간, 0 = 가스/닫힘 | – | `cavitation_*.dat` |
| `h_film_um` / `h_gap_um` | 솔버 유막 / 진짜 간극 (µm; 랜드 밖 0) | µm | `cavitation_*.dat` |
| `beta_mouthpos_deg` | 조각면 중심 기준, $+$ 챔버 쪽 (IN·OUT 동일하게 읽힘) | deg | `cavitation_curved_*.dat` |
| `beta_ccw_land_deg` | 랜드 중심 기준 월드 반시계 (레거시; IN/OUT 끝이 뒤바뀜) | deg | `cavitation_curved_*.dat` |
| `s_mm` | 평면 좌표, $-L_f/2$ 크랭크 쪽 … $+L_f/2$ 챔버 쪽 | mm | `cavitation_flat_*.dat` |

## 7a. 입력 레지스트리·실행 기록 (`inputs/`, `mochi.common.inputs`, `mochi.common.preflight`; PHYSICS §8.1, 2026-12-03)

| 기호 | 뜻 | 값/단위 | 코드 | 출처 |
|---|---|---|---|---|
| $p_\mathrm{atm}$ | 게이지 압력을 절대 압력으로 바꿀 때 더하는 대기압 | 101 325 Pa (= 1.0332 kgf/cm²) | `inputs.ATM_KGF_PER_CM2` (kgf/cm²) | 규약 |
| $k$ | kgf/cm² → Pa 환산 | 98 066.5 Pa/(kgf/cm²) | `inputs.KGF_PER_CM2_PA` | 정의값 |
| $C_{P,0}$ | 압력 계수 원값(파생 전, `contact.toml`) | – | `contact.*` | inputs/contact.toml |
| $E_0,\ \nu_0$ | 재질 영률·푸아송비(접촉 탄성계수 $E'$ 의 원료) | Pa, – | `materials.*` | inputs/materials.toml |
| $m_\mathrm{CAD}, I_\mathrm{CAD}$ | CAD 질량·관성(CAD 밀도 기준) | kg, kg m² | `parts.*` | inputs/parts.toml |
| $\rho_\mathrm{CAD}$ | CAD 에 넣은 밀도; 실제 밀도 $\rho$ 와의 비 $\rho/\rho_\mathrm{CAD}$ 로 질량·관성 보정 | kg/m³ | `parts.*.cad_density` → `materials.CAD_DEFAULT.density_kg_m3` (7850) | inputs/parts.toml, materials.toml |
| $\rho_{15}$ | 15 °C 오일 밀도($\rho(T)$ 의 기준) | g/cm³ | `lubricant.*.rho15_g_cm3` | inputs/lubricant.toml |
| $A, B$ | Walther 점도식 상수 ($\log\log(\nu+0.7) = A - B\log T$) | – | `lubricant.*.walther_a`, `walther_b` | inputs/lubricant.toml |
| $x_\mathrm{used}$ | 진입점이 실제로 쓰는 입력값(preflight 비교의 왼쪽) | 키마다 | `preflight.film9_used`, `gt7_used` | — |
| $x_\mathrm{expected}$ | 레지스트리 값 + 선언한 덮어쓰기(비교의 오른쪽); $\lvert x_\mathrm{used}-x_\mathrm{expected}\rvert \le 10^{-9}\max(\lvert x_\mathrm{used}\rvert,\lvert x_\mathrm{expected}\rvert)$ | 키마다 | `preflight.film9_expected`, `gt7_expected` | 명세 §6 |
| $H_\mathrm{src}$ | 물리 소스 지문(별칭 `_SAME_PHYSICS_AS` 적용 뒤) | 12 hex | `physics_fingerprint` | — |
| $H_\mathrm{in}$ | 입력 물리 지문(materials, parts, geometry, lubricant, contact, numerics + 기본 케이스 값) | 12 hex | `Inputs.physics_digest` | — |

## 7b. 영상 후처리 (bench/pipeline, field_kit; 덱 p.30, 부록 E (5))

| 기호 | 뜻 | 단위 | 코드 |
|---|---|---|---|
| $I$, $T$ | 현재 영상 패치, 예측 자세로 옮긴 기준 패치 (둘 다 고역 통과) | DN | `cur`, `ref` |
| $w(\mathbf{x})$ | Hann 창 | – | `hann` |
| $\boldsymbol{\Delta}$, $\hat{\boldsymbol{\Delta}}$ | 패치 어긋남, 상관이 최대인 어긋남 (100 배 업샘플 DFT) | px | `shift_between` |
| ZNCC | zero-mean normalized cross-correlation $C(\hat{\boldsymbol\Delta})/\sqrt{\sum(I-\mu_I)^2\sum(T-\mu_T)^2}$; 0.55 미만 패치 제외 | – | `zncc`, `ZNCC_MIN` |
| $\mathbf{p}_i$, $\mathbf{q}_i$ | 몸체 좌표의 패치 위치, 현재 영상에서 잰 위치; 강체 맞춤은 채택 패치에 같은 가중치 | mm | `points`, `obs` |
| $s_0$, $s$ | 잠정 스케일 (부시 폭 3.980 mm), 최종 스케일 $s_0\,e/R_\mathrm{orb}$ | mm/px | `scale_provisional`, `scale_final` |
| $R_\mathrm{orb}$ | 측정한 롤러 중심 궤적의 원 맞춤 반지름 | mm | `orbit_scale` |
| $\hat\theta$ | 영상에서 구한 크랭크각: 실루엣 초기값 → 롤러 중심 방향각 ("frame") 또는 등속 직선 맞춤 ("constant") | deg | `bench/pipeline/crank.py` |

## 8. 표기 규칙

- 변수 첨자는 이탤릭($e_x$, $\varphi_k$), 설명 첨자는 정체($\mathbf{F}_\mathrm{gas}$, $\varphi_\mathrm{ref}$).
- 벡터는 굵게($\mathbf{e}_h$), 그 성분은 이탤릭($e_x, e_y$). 점은 위치, 굵지 않게($O_h, O_p$).
- 힘은 항상 "무엇에 작용하는가"를 붙인다: $\mathbf{F}_{c,k}$ 는 **조각에**, 그 반작용 $-\mathbf{F}_{c,k}$ 는 **롤러에**.
- $\beta$ 는 홈 둘레각, $\beta_a$ 는 돌기 정점 반지름 — 두 문헌 기호가 충돌하므로 보고서에서는 후자를 $\beta_a$ 로 쓴다(코드는 `beta`).
- 각도 단위: 내부 rad, 보고서·그림은 deg 표기 후 단위 명기.
- 방향 낱말 (사용자, 2026-12-03): 홈이 조각의 챔버로 열린 끝은 **챔버 쪽 / 챔버 방향**, 크랭크 공간으로 열린 끝은 **크랭크 쪽 / 크랭크 방향**으로 쓴다. 공간·형상 이름도 같다(크랭크 쪽 압력, 크랭크 쪽 채널, 챔버 쪽 개구). 마우스·리세스는 새 글에 쓰지 않는다. 코드 이름·내보내기 열 이름(`recess_pressure_pa`, `beta_mouthpos_deg`, `mouth_in`)과 기호 $\beta_\mathrm{mouth}$, $p_\mathrm{rec}$ 는 그대로 둔다. 토출 리세스(실린더 절결부)는 다른 형상이라 이름을 유지한다.
- "자세각"은 몸체 자세($\varphi$, $\varphi_\mathrm{ref}$, $\delta\varphi_r$, $\varphi_k$)에만 쓴다. 저널 베어링의 하중–중심선 각은 "attitude angle $\psi_j$", 중심선 회전은 "whirl $\dot\chi_j$"로 쓴다 (2026-10-09, 사용자).


## 9. 참조기 (Tanaka 시험기, 다이킨형 스윙 압축기; `mochi.film9.reference`)

우리 기계와 거울 구조(블레이드가 롤러와 일체, 부시가 실린더 시트에서 요동)라 기호를 따로 둔다. 좌표: 실린더 중심 원점, $+x$ 는 실린더 중심 → 부시 피벗, $\theta$ 는 롤러 중심의 방향각(반시계 $+$, $\theta = 0$ 상사점). 덱 `docs/decks/daikin_swing_model.pptx` 그림은 이 프레임을 $90^\circ$ 돌려 피벗을 위에 둔다.

| 기호 | 뜻 | 값 / 단위 | 코드 | 근거 |
|---|---|---|---|---|
| $R_c$ | 실린더 반지름 | 22.0 mm | `cylinder_radius_m` | T02 Table 3 |
| $R_o$ | 롤러(피스톤) 외경 반지름 | 16.8 mm | `roller_radius_m` | T02 Table 3 |
| $e = R_c - R_o$ | 편심 | 5.2 mm | `eccentricity_m` | T02 Table 3 |
| $R_b$ | 부시 반지름 | 6.0 mm | `bush_radius_m` | T02 Table 3, J08 Fig.2 |
| $w_b$ | 블레이드 폭 (T02 의 기호는 $a$; 피벗 거리와 겹쳐 바꿈) | 4.0 mm | `blade_thickness_m` | T02 Table 3 |
| $L_p$ | 축 방향 길이 | 25.0 mm | `axial_length_m` | T02 Table 3, J08 Fig.2 |
| $a$ | 실린더 중심 → 부시 피벗 거리 ($= R_c + R_b$, 추정) | 28.0 mm | `bush_pivot_distance_m` | 추정 |
| $h_s$ | 부시 조각(원 활꼴) 높이 | 4.0 mm | `_H` | J08 Fig.2 |
| $L_\mathrm{pad}$ | 부시 평면(패드) 길이: 도면 10 mm, 피팅 8 mm | mm | `pad_length_m` | J08 Fig.2 / 피팅 |
| $\rho(\theta)$ | 롤러 중심 → 부시 피벗 거리 | mm | `roller_to_bush_m` | — |
| $\psi_\mathrm{ref}(\theta)$ | 블레이드·부시 스윙각 (§2 행과 같은 양) | rad | `swing_angle_rad` | — |
| $\ell(\theta) = \rho - R_b - R_o$ | 가스에 노출된 블레이드 길이 | mm | `blade_exposure_m` | — |
| $U = \dot\rho$ | 블레이드가 부시 슬롯을 미끄러지는 속도 | m/s | `slide_speed_m_s` | — |
| $p_s, p_d$ | 흡입·토출 압력 (J08 표준 0.4 / 1.6 MPa) | Pa | `suction_pressure_pa` | J08 |
| $p_c(\theta)$ | 압축실 압력 (폴리트로픽, $p_d$ 에서 상한) | Pa | `compression_pressure_pa` | — |
| $n$ | 폴리트로픽 지수 (추정) | 1.18 | `polytropic_index` | 추정 |
| $A_\mathrm{cr}(\phi_1, \phi_2)$ | 방위각 구간의 초승달 단면적 | m² | `chamber_area_m2` | — |
| $F_\mathrm{bl}, M_\mathrm{bl}$ | 블레이드 가스력과 피벗에 대한 모멘트 | N, N·m | `blade_gas_load` | — |
| $\mathbf{F}_\mathrm{ro}$ | 롤러 외경에 걸리는 가스력 | N | `roller_gas_load` | — |
| $c_f, c_s, c_j$ | 평면·시트·저널 간극 (피팅 20 / 40 / 20 µm) | m | `HarnessConfig` | 피팅 |
| $x_b, \gamma$ | 하네스의 부시 접근량과 기울기 (평면 유막 자유도) | m, rad | `run` 상태 | — |

## 점 색 (덱·그림 공통, DRAFT_REVIEW_v4, 2026-10-06)

| 점 | 색 | 원 윤곽 |
|---|---|---|
| $O$ | 속 빈 점 (흰 채움, 검정 테두리) | 실린더 보어 (검정 점선) |
| $O_c$ | 초록 #2E9E44 | 크랭크 핀 |
| $O_b$ | 검정 #000000 (2026-10-06, 자홍이 $O_d$ 와 비슷해 변경) | 롤러 외곽 (검정 실선) |
| $O_h$ | 노랑 #F2C500 | 홈 원호 (실링 랜드) |
| $O_s$ | 파랑 #1F5BD8 | 흡입측 부시 곡면 |
| $O_d$ | 주황빨강 #E8400C | 토출측 부시 곡면 |

흡입 = 파랑 계열, 토출 = 빨강 계열 (챔버 그림과 같은 의미의 색).
