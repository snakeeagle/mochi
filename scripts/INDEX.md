# scripts 목록

`scripts/` 의 모든 스크립트. 새 스크립트는 여기에 한 줄 추가한다. 끝난 일회성 스크립트는 `archive/scripts/<묶음>/` 로 옮기고 그 README 에 이유를 적는다 (`archive/scripts/README.md`).
상태: `active` = 지금 쓰는 것, `check` = 쓰지만 점검이 필요한 것 (이유를 적음).

용어: 유막 9 자유도 = `src/mochi/film9/` 의 막(film) 모델, G-T(Greenwood–Tripp 접촉) 6/7/9 자유도 = `src/mochi/gt7/` 의 막 없는 접촉 모델. 운전 조건은 SEER A(Seasonal Energy Efficiency Ratio 시험 조건 A)와 PC2(Pressure condition 2), 값은 `inputs/cases/seer_a.toml`, `pc2.toml` 에 있고 `run_clearance_study.CONDITIONS` 가 그것을 읽는다. 판 깊이(dig depth)는 $\delta$ (`docs/notation.md`). `.dat` 는 Tecplot 데이터 파일.

## 운전 케이스·궤도 실행 (유막 9 자유도)

| 스크립트 | 목적 | 주 입력 | 주 출력 | 상태 |
|---|---|---|---|---|
| `run_clearance_study.py` | R22 rig 케이스(SEER A, PC2, 속도별)와 3600 rpm 판 깊이 $\delta$ = 10–100 µm 스윕 궤도 실행 | 운전 조건(`CONDITIONS`), 도면 부시 | `results/clearance_study/cases/<case>/` `orbit.npz`·`meta.json`·`.dat` | active |
| `analyse_clearance_study.py` | 케이스·$\delta$ 스윕 요약 표와 크랭크각 trace, 주제별 그림 | `results/clearance_study/cases/` 캐시 | `results/clearance_study/data/`(`summary_cases.dat`·`.csv`), `figures/<topic>/` | active |
| `check_clearance_periodicity.py` | 판 깊이를 준 부시 케이스를 회전 수를 늘려 다시 돌려 주기성 점검 | 케이스 이름, 4 회전 캐시 `orbit.npz` | `results/clearance_study/periodicity/` `.npz`·`.json` | active |
| `predict_speed_sweep.py` | 시험 전 예측: 속도 하나당 production 궤도 1회 | 속도(rpm), `mochi.film9.io.PRODUCTION` | `results/cache/speed_sweep/orbit_<rpm>rpm.npz`, `results/data/speed_sweep/` | active |
| `run_production_orbit.py` | production 궤도 1회를 지문(fingerprint) 붙여 저장 (전후 비교용) | 현재 형상·물리 | 인자로 준 `.npz` 경로 | active |
| `viscosity_sweep_report.py` | 1800 rpm 궤도의 오일 점성(viscosity) 민감도 표·그림 | `results/cache/viscosity_sweep/orbit_mu<m>.npz` (`run_production_orbit.py`) | `results/viscosity_sweep/`, `results/data/viscosity_sweep/` | active |

## G-T 접촉 모델 (G-T 7 자유도, `bush_contact6`)

| 스크립트 | 목적 | 주 입력 | 주 출력 | 상태 |
|---|---|---|---|---|
| `bush6_contact.py` | 막 없는 6 자유도 부시 접촉 모델의 케이스 실행과 검증 진입점 | 케이스(SEER A, PC2 × M0/M1/M2) | `results/bush6_contact/<cond>/<case>/` `orbit.csv`·`.dat`·`meta.json`·`state.npz` | active |
| `bush6_validate.py` | 검증 V1–V8 (`bush6_contact.py validate` 로 호출) | 모델, kit 번들 궤도 `field_kit/lib/results/cache/speed_sweep/orbit_3600rpm.npz`(데이터 파일) | `results/bush6_contact/validation.json` | active |
| `bush6_reference_9dof.py` | $\delta$ = 0 유막 9 자유도 궤도를 film probe 로 다시 돌려 기준장 생성 | `results/clearance_study/cases/` 캐시, 케이스 설정 | `results/bush6_contact/<cond>/9dof/reference.npz` | active |
| `bush6_compare.py` | G-T 7 자유도 vs 유막 9 자유도 vs PC2 실험 비교 표·간극장·그림 | `bush6_contact.py` 결과, `9dof/reference.npz`, kit 측정 폴더 | `results/bush6_contact/` `compare_9dof.csv`·`summary.json`·`gap_field.npz`·`figures/` | active |
| `bush6_fields.py` | 기존 결과에서 네 막 두께를 0.5° 간격으로 뽑아 rig GIF 용 장 생성 | `results/bush6_contact[_<rpm>rpm]/` 결과 | `<out>/<cond>/gt7_fields.npz` | active |
| `bush6_gap_gif.py` | 간극 GIF(G-T 7 정적 vs 유막 9 자유도)와 인쇄용 스틸 | `<cond>/gap_field.npz` (`bush6_compare.py`), 위상 구간 실험 | `results/bush6_contact/<cond>/gif/`, `stills/` | active |
| `bush6_report.py` | `results/bush6_contact/report.md` 작성 (한국어, 결론 먼저) | `summary.json`, `exp_rank.json` 등 결과 파일 | `results/bush6_contact/report.md` | active |
| `bush6_deck_figs.py` | 덱 5절 표·요약 그림 | `summary.json` | `results/bush6_contact/figures/deck/` PNG·`.dat`·`.csv` | active |
| `bush6_fbd_figs.py` | 자유물체도(FBD, free-body diagram): (M0, M1, M2) × (부시, 롤러) | 실제 윤곽, M1 준정적 해 ($\theta$ = 45°) | `results/bush6_contact/figures/fbd/` | active |

## 막 진단·유동 (유막 9 자유도)

| 스크립트 | 목적 | 주 입력 | 주 출력 | 상태 |
|---|---|---|---|---|
| `film_flow_field.py` | 네 부시 막 안 속도장(간극 방향 확대) GIF·그림 | production 궤도 + film probe (속도별) | `results/cache/film_flow/`, `results/film_flow/<rpm>rpm/` | active |
| `clearance_flow_field.py` | 케이스별 네 막의 오일 유동 방향·속도장과 끝단 질량 유량 | `run_clearance_study.py` 케이스 재실행 + film probe | `results/clearance_study/flow_field/<case>/` | active |
| `clearance_grid_convergence.py` | 판 깊이를 준 부시 케이스의 막 격자 수렴 (끝단 유량) | 격자별 `probe_orbit.npz` (`clearance_flow_field.py`) | `results/clearance_study/grid_convergence/` | active |
| `bush_grid_convergence.py` | 곡면 부시 막 격자 $n_\beta$ 수렴 (Richardson 외삽) | production 궤도 + film probe | `--out` 폴더(`results/convergence/n_beta`) `level_*.json`·`.dat` | active |
| `fluctuation_diag.py` | 판 깊이를 준 부시 케이스 유량 요동 진단 실행 (720 샘플/회전 기록) | 케이스 설정, 진단 명세 | `results/fluctuation_diag/runs/*.npz` | active |
| `fluctuation_analysis.py` | 요동 진단의 표·그림·판정 (H1–H4) | `results/fluctuation_diag/runs/*.npz` | `results/fluctuation_diag/` `.csv`·`summary.json`·`fig/` | active |
| `fluctuation_replay.py` | 저장된 진단 run 을 우변 함수로 재생, 끝단 유량을 squeeze·압력 성분으로 분리 | `results/fluctuation_diag/runs/*.npz` | 화면 출력 | active |
| `inertia_map_q.py` | 막 유량 기준 관성 지도와 오리피스 상한 (`docs/INERTIA_MAP_FLOW_SPEC.md`) | 진단 run `.npz`, 케이스 `orbit.npz` | `results/inertia_map_q/` (`map_*.npz`, `frames/`, `fig/`) | active |
| `jet_direction_runs.py` | 진단 run 사이 판 깊이 $\delta$ = 20–90 µm 추가 실행 | `fluctuation_diag.run_one` | `results/jet_direction/runs/` | active |
| `jet_direction.py` | 크랭크각 대 막에서 나가는 오일 jet 방향, $\delta$ 별 | 진단·jet run `.npz`, `results/inertia_map_q/`, 케이스 캐시 | `results/jet_direction/` | active |
| `film_mass_error.py` | 부시 막 끝단별 질량 보존 오차 (후처리) | `results/fluctuation_diag/runs/`, `results/jet_direction/runs/` | `results/film_mass_error/` | active |
| `film_force_share.py` | 각 물체 하중 중 오일 막이 받는 비율, 크랭크각별 | production 궤도 (`--condition` chamber / SEER A / PC2) | `results/film_force_share/<hz>_<cond>/` | active |
| `film_pressure_snapshot.py` | 한 크랭크각의 막 압력장과 모멘트 기여 | production 궤도 (`--condition`, `--theta`) | `results/film_pressure_snapshot/<hz>_<cond>_theta<θ>/` | active |
| `piece_force_balance.py` | 부시 조각별 vane 방향 힘 평형 (잔차 점검) | production 궤도 + film probe | `results/data/bush_film/`, `results/bush_film/` | active |
| `measure_load_sharing.py` | 막 대 G-T 돌기 접촉 하중 분담, 막 파라미터 $\Lambda = h/\sigma$(막 두께 대 합성 거칠기, 윤활 영역 구분) 구간별 | production 궤도 + film probe | 화면 표, 선택 `--json` | active |
| `reconstruct_curved_clearance.py` | vane 고정 창에서 보이는 것만으로 OUT 조각 곡면 간극 재구성 | `results/data/cavitation/*.dat`, `results/cache/orbit_window.npz` | `results/reconstruction/`, `results/data/reconstruction/` | active |

## 공동현상(cavitation) 바닥 압력

| 스크립트 | 목적 | 주 입력 | 주 출력 | 상태 |
|---|---|---|---|---|
| `cavitation_reynolds_check.py` | Gumbel(production) vs Reynolds/Swift–Stieber 공동현상 조건, 같은 궤도에서 비교 | production 궤도 + film probe | `results/data/cavitation/`, `results/cavitation/` | active |
| `export_cavitation_study.py` | 공동현상 바닥 처리 전후 압력장 Tecplot 출력 | production 궤도 + film probe | `results/data/cavitation/cavitation_*.dat` | active |
| `measure_cavitation_floors.py` | 바닥 압력 후보별 수렴 궤도 마찰 손실 | production 궤도 (후보별) | `results/data/orbit/loss_by_cavitation_floor.*` | active |

## 가스·챔버

| 스크립트 | 목적 | 주 입력 | 주 출력 | 상태 |
|---|---|---|---|---|
| `chamber_pressure_gif.py` | 각 영역·부시 면이 보는 압력, 한 회전 GIF | 처방 운동(prescribed motion), 챔버 압력 규칙 | `results/chamber_pressure_gif/` | active |
| `chamber_pressure_plot.py` | 운전 조건별 챔버 압력 대 크랭크각 | 운전 조건 (SEER A, PC2) | `results/chamber_pressure/<condition>/` PNG·`.dat` | active |
| `gas_moment_sources.py` | 롤러 가스 모멘트 $M_\mathrm{gas}$ 를 면별로 분해 (G-T 7 자유도 가스 하중) | 운전 조건, 처방 운동 | `results/gas_moment_sources/<condition>/` | active |
| `groove_gas_figs.py` | 홈 원호 가스 수정 슬라이드 그림 (원호 세 구간) | PC2, $\theta$ = 270° 처방 자세 | `results/groove_gas_fix/figures/` | active |
| `groove_gas_validate.py` | 홈 원호 가스 수정의 닫힌계·영역 점검 G1–G3 | 균일 압력 시험 상태 | `results/groove_gas_fix/validation.json` | active |

## 오일 포켓

| 스크립트 | 목적 | 주 입력 | 주 출력 | 상태 |
|---|---|---|---|---|
| `oil_pocket_volume.py` | 오일 포켓 부피 $V_o$, 1 µm 칼럼 | 처방 운동, 형상 | `results/oil_pocket/` `pocket_volume_1um.dat`·`volume_1um.json` | active |
| `oil_pocket_pumping.py` | vane plunger 가 퍼내는 오일 유량과 그 압력 | 처방 운동, 형상, 오일 물성 | `results/oil_pocket/` `.dat`·`summary.json` | active |
| `oil_pocket_dynamic.py` | 동적 궤도에서 펌핑·압력, 처방 운동과 비교 | `results/clearance_study/cases/<case>/orbit.npz` | `results/oil_pocket/` 비교 `.dat` | active |
| `oil_pocket_helmholtz.py` | 포켓 Helmholtz 주파수 대 plunger 가진 스펙트럼 | `results/oil_pocket/pocket_volume_1um.dat`, `summary.json` | `results/oil_pocket/` `helmholtz.json`·`forcing_spectrum.dat` | active |
| `oil_pocket_compress.py` | 곡면 막 누설을 넣은 포켓 압축성 점검 | 진단·jet run `.npz`, `results/inertia_map_q/frames/`, `results/oil_pocket/` | `results/oil_pocket_compress/` | active |
| `plot_oil_pocket_shape.py` | 포켓 최소·최대 부피 모양 그림 | `results/oil_pocket/volume_1um.json` | `results/oil_pocket/pocket_shape_*` | active |
| `plot_helmholtz_elements.py` | Helmholtz 요소 $V_o$, $A_o$, $L_o$ 위치 그림 (평면·3-D) | `results/oil_pocket/outlet_geometry.dat`, `pocket_volume_1um.dat` | `results/oil_pocket/helmholtz_*` | active |
| `make_oil_pocket_deck.py` | 오일 포켓 압축 모델 불필요 2 장 덱 | `results/oil_pocket/summary.json`, 그림 | `docs/ppts/oil_pocket_compression_check.pptx`·`_spec.json` | active |

## 실험 영상·rig 비교

| 스크립트 | 목적 | 주 입력 | 주 출력 | 상태 |
|---|---|---|---|---|
| `build_field_kit.py` | 독립 실행 field kit 갱신 (`bench` 파이프라인 복사, MANIFEST) | `bench/`, `src/`, speed sweep 궤도 | `field_kit/lib/`, `field_kit/sample_bmp/` | active |
| `plot_glare_location.py` | 합성 bench 의 포화 glare 원 위치 | `bench` 렌더 설정, 1800 rpm 궤도 | `results/bench/figs/`, `results/data/bench/glare_location.dat` | active |
| `rig_shape_consistency.py` | rig 에서 본 부시 모양이 크랭크각에 따라 얼마나 일정한지 (PC2 60 Hz, 331 프레임) | 추적 자세 `~/ws_tmp/er_wmap.pkl`, 수평 맞춘 프레임, `field_kit/shapes/r22_image_mean.json` | `results/chamfer_profile/rig_shape_consistency[_<case>]/` | `check`: field kit 사본(2026-10-29) import |
| `ws_case.py` | PC2 60 Hz 간극을 위치별 모따기 폭 $w(s)$ 로 다시 계산 | kit 측정(`pc2_60Hz_stable/wmap`), 수동 배치 사진 | `results/chamfer_profile/PC2_60Hz_stable_ws/` | `check`: field kit 사본(2026-10-29) import |
| `ws_flatplate_case.py` | 최종 간극: 이 기록에서 본 visible 윤곽 + flat-datum $w(s)$ (`RIG_CASE` = 60 / 45 / seer60) | `rig_shape_consistency/offsets_raw_w4.npz`, `flat_datum/rebuild_<part>/`, kit bmp | `results/chamfer_profile/<case>_ws_flat_plate/` | `check`: field kit 사본(2026-10-29) import (`ws_case` 경유) |
| `ws_groove_map_case.py` | PC2 45 Hz 곡면 간극을 롤러 홈 모따기 지도 $w(\beta)$ 로 | flat-plate 케이스, `chamfer_map/roller/roller_chamfer_map.dat` | `results/chamfer_profile/<case>_groove_wmap/` | `check`: field kit 사본(2026-10-29) import (`ws_case` 경유); 없는 모듈 `mochi.dynamics`, `mochi.geometry` import (kit 사본 쪽) |
| `ws_groove_map_gt7.py` | 측정 막(홈 지도) vs G-T 7 자유도 정적·동적, 2700 rpm GIF | `ws_groove_map_case` 결과, `results/bush6_contact*/<cond>/gt7_fields.npz` | `<groove_wmap>/gif/`, `summary_numbers_gt7.json` | `check`: field kit 사본(2026-10-29) import (`ws_case` 경유); 문서의 `bush6_contact_2700.py` 는 `archive/scripts/B_fix_checks/` |
| `ws_closure_partition.py` | PC2 45 Hz: 측정 간극 합이 네 막에 어떻게 나뉘는지 (부품 폭 보정) | `ws_groove_map_case` 결과, `gt7_fields.npz` | `<groove_wmap>/closure_partition/` | `check`: field kit 사본(2026-10-29) import (`ws_case` 경유) |
| `gap_error_budget.py` | rig 간극 측정 오차원과 크기, 크랭크각별 (PC2 45/60, SEER A 60) | `ws_*` 결과, `gt7_fields.npz` | `results/chamfer_profile/gap_error_budget/` | `check`: field kit 사본(2026-10-29) import (`ws_groove_map_case` → `ws_case` 경유) |
| `exp_bush_y_check.py` | 부시 y 대 홈 중심: 허용 범위, 편향 증폭, 원호 양끝 가시성 (PC2 60/45 Hz) | kit `wmap` 측정 `dof_9.csv`, `offsets_raw_w4.npz` | 화면 출력 | `check`: field kit 사본(2026-10-29) import (실행 줄 `PYTHONPATH` 에 `field_kit/lib`) |
| `exp_closure_check.py` | 모델 없는 rig 경계 오차 점검: 부시 중심 지나는 x 방향 닫힘 합 | `results/chamfer_profile/PC2_<Hz>Hz_stable_ws_flat_plate/data` | `results/exp_phase_check/closure.*` | `check`: field kit 사본(2026-10-29) import (실행 줄 `PYTHONPATH` 에 `field_kit/lib`) |
| `exp_phase_check.py` | PC2 기록의 공칭 크랭크각을 홈 중심 높이로 점검 (상사점(TDC, Top Dead Centre)·하사점(BDC, Bottom Dead Centre) 기준) | kit 추적 자세, `results/bush6_contact/pc2/gap_field.npz` | `results/exp_phase_check/` | `check`: field kit 사본(2026-10-29) import (실행 줄 `PYTHONPATH` 에 `field_kit/lib`) |
| `sync_gif_to_contour.py` | 모델 대 rig 막 GIF 를 rig 윤곽 GIF 프레임 시간에 다시 맞춤 | `results/chamfer_profile/PC2_45Hz_stable_ws_flat_plate[_groove_wmap]/` GIF | 같은 폴더 GIF | active |

## 모따기(chamfer) 측정

| 스크립트 | 목적 | 주 입력 | 주 출력 | 상태 |
|---|---|---|---|---|
| `chamfer_band.py` | 현미경 사진의 모따기 띠 검출, 점별 경계 (라이브러리) | `Component_profile/` 사진 | 없음 (다른 스크립트가 import) | active |
| `chamfer_w_map.py` | 모따기 띠 폭 지도 $w(s)$ | `Component_profile/` 사진, `field_kit/shapes/r22_image_mean.json` | `results/chamfer_profile/` `w_summary.json`·`.dat` | active |
| `bush_contour_merge.py` | 부시 사진들을 모양 기준으로 한 윤곽에 합침 (닮음 변환 + ICP(Iterative Closest Point)) | 사진 경계점, `r22_image_mean.json`, 선택 `placement_manual.json` | `results/chamfer_profile/merge/` | active |
| `flat_datum_place.py` | 각 사진을 자체 평면·원호로 부시 도면 좌표에 배치 (rig 모델 없음) | 사진 경계점 | `results/chamfer_profile/merge/placement_flatdatum.json`, `flat_datum/` | active |
| `flat_datum_rebuild.py` | flat-datum 배치로 모든 사진에서 부시 재구성 (모자이크, 합의 윤곽) | `placement_flatdatum.json` | `results/chamfer_profile/flat_datum/rebuild_<part>/` | active |
| `chamfer_map_bush.py` | 두 부시 조각 모따기 지도 | `flat_datum/rebuild_<part>/` `.dat`·`.json` | `results/chamfer_profile/chamfer_map/bush/` | active |
| `chamfer_map_roller.py` | 롤러 홈 모따기 지도 (사진 병합) | `Component_profile/Roller/` | `results/chamfer_profile/chamfer_map/roller/` | active |
| `chamfer_map_vane.py` | vane 옆면 모따기 지도 (사진 병합) | `Component_profile/Vane/` | `results/chamfer_profile/chamfer_map/vane/` | active |

## 발주 도면·마커·형상 내보내기

| 스크립트 | 목적 | 주 입력 | 주 출력 | 상태 |
|---|---|---|---|---|
| `make_marker_order.py` | 업체용 마커 배치: DXF(Drawing Exchange Format) 도면, 좌표표, 견적 요청서(.docx) | CAD 윤곽, 형상 | `results/marker_layout_v2/` | active |
| `make_marker_motion_gif.py` | 두 방식 마커의 카메라 시야 위치, 한 회전 GIF | 처방 운동, `make_marker_order` 배치 | `results/marker_layout_v2/` `marker_motion.gif`·`marker_visibility.dat` | active |
| `make_marker_real_part.py` | 방식 2 마커(허용 오차 3 µm)를 실제 부품 도면 위에 | 사용자 실부품 DXF | `results/marker_layout_v2/method2_allow3um/` | active |
| `make_vane_lines_order.py` | vane 끝면 평행 레이저 선 두 줄: 도면, 견적 요청, 측정 기록 | `make_marker_order` 설정, 형상 | `results/marker_layout_v2/method3_vane_lines/` | active |
| `make_offset_contour_order.py` | 방식 4: vane·부시 윤곽 안쪽 1000 µm 레이저 윤곽선 | 원본 도면 DXF | `results/marker_layout_v2/method4_offset_contour/` | active |
| `export_rotor_vane_stl.py` | 롤러·고정 vane 3-D STL(stereolithography) 솔리드 | `mochi.common.geometry` 형상 | `results/geometry_stl/` | active |

## 덱·그림 생성

| 스크립트 | 목적 | 주 입력 | 주 출력 | 상태 |
|---|---|---|---|---|
| `make_clearance_deck.py` | R22 rig 케이스 결과 덱 (lab 양식) | `results/clearance_study/` 요약·그림, 격자 수렴, 진단·관성 지도 그림 | `docs/ppts/R22_clearance_study.pptx` | active |
| `make_clearance_plan_figures.py` | 간극 케이스 계획 개념도 (부시 offset 형상, 공칭 간극) | 형상 | `docs/figures/` SVG·PNG | active |
| `make_geometry_deck.py` | 크랭크각 0° 압축기 형상·자유도·챔버 3 장 (native 객체) | 형상, `results/rotor_motion/mechanism.gif` | `docs/decks/compressor_geometry_theta0.pptx` | active |
| `make_review_deck.py` | 2026-08 부시 막 검토 덱 (그림 + pptx) | production 궤도, 결과 GIF | `results/deck/`, `docs/decks/bush_film_review_2026-08.pptx` | active |
| `make_numerics_deck.py` | 기준 rig 모델 수치 기법 덱 | `mochi.film9.reference` | `results/validation/`, `docs/decks/numerics_2026-09.pptx` | active |
| `generate_results.py` | git 에서 빠진 `results/` 그림 갤러리 재생성 (`--data` 로 `.dat`) | 현재 형상·물리, production 궤도 | `results/` 그림, `results/data/` | `check`: 좌표 정의 복사본 다수, `mochi_legacy` 의존, `tests/test_orbit_configuration.py`가 import |

## 기준 기계(J08/T02) 검증

| 스크립트 | 목적 | 주 입력 | 주 출력 | 상태 |
|---|---|---|---|---|
| `validate_reference_bush.py` | J08 부시 막 harness 스윕, 문헌 Fig.8 대비 점수 | `mochi.film9.reference`, `refs/fit_roller.npy` | 화면 표 | active |
| `export_reference_validation.py` | 기준 rig 그림과 원자료 | `mochi.film9.reference` | `results/validation/`, `results/data/validation/` | active |
| `run_rig_revolution.py` | 기준 rig 1 회전 적분, checkpoint 로 이어 돌리기 | `mochi.film9.reference` | `results/validation/rig_revolution_*.npz` | active |

## 검증·점검 도구

| 스크립트 | 목적 | 주 입력 | 주 출력 | 상태 |
|---|---|---|---|---|
| `check_export_stamps.py` | `.dat` 의 physics 지문이 현재 모델과 다른 파일 보고 (다르면 0 이 아닌 종료) | `results/data/` (또는 인자 폴더) `.dat` | 화면 출력 | active |
| `check_code_move_equivalence.py` | 짧은 유막 9 자유도 궤도 + G-T 정적 프레임 저장. 코드·값만 옮기는 작업의 전후 비트 비교(`_SAME_PHYSICS_AS` 근거) | 옛 또는 새 `src/mochi` (`PYTHONPATH`로 고름) | 인자로 준 `.npz` | active (옛 경로 `mochi.dynamics` 등 import는 2026-11-27 분리 전 사본과 비교할 때만 타는 `except ImportError` 분기) |
