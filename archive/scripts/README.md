# 끝난 일회성 스크립트 (`archive/scripts/`)

2026-12-03, `docs/INPUT_REGISTRY_SPEC.md` 7절 0단계(사용자 결정). `scripts/` 168개 중 끝난 일회성 작업 82개를 묶음별로 옮겼다. **내용은 한 줄도 고치지 않았다**(import 경로 포함). 실행 보장 대상이 아니고, `tools/check_inputs.py --scan-scripts` 도 이 폴더는 훑지 않는다. 남은 스크립트 목록은 `scripts/INDEX.md`.

옮기기 전 확인: 남은 `scripts/`, `tests/`, `src/`, `bench/`, `tools/`, `field_kit/` 의 어떤 파일도 이 82개를 import 하지 않고, 문자열 경로(`subprocess`, `runpy`, `"scripts/xxx.py"`)로 부르지도 않는다. 옮기기 전 원본 전체는 `archive/pre_input_registry_2026-12-03/scripts/` 에도 있다.

## 묶음

| 폴더 | 개수 | 이유 | 근거 문서 |
|---|---|---|---|
| `A_deck/` | 18 | 끝난 발표자료 패치와 옛 덱 생성기. 덱은 이미 만들어졌고 이후 손편집본이 원본이다 | `docs/DRAFT_REVIEW_v3.md`, `docs/DRAFT_REVIEW_v4.md`, `docs/SWING_BUSH_PPT_SPEC.md`, `CHANGES.md` 해당 날짜 항목 |
| `B_fix_checks/` | 11 | 물리 수정 직후 한 번 돌린 수정 전후 비교. 결과와 숫자는 `CHANGES.md` 에 기록됨 | `CHANGES.md`: 저널 회전 방향(2026-10-08), 평면 기울기, 시일 마찰 부호(2026-11-23), 홈 원호 가스(2026-11-26), 모따기 경계(2026-11-25) |
| `C_integrator/` | 14 | 2026-10 적분기·수치 연구(양해법, BDF 강성, rtol, 스텝 크기, 크랭크 벤치) | `docs/explicit_integrator_study_2026-10.md`, `docs/notation.md` (BDF 기호) |
| `E_input_registry/` | 1 | 입력 레지스트리 2단계(2026-12-03)에서 없앤 것. `apply_rig_condition.py` 는 `chamber.py` 소스에 압력 숫자를 정규식으로 박아 넣었다. 지금은 `inputs/registry.toml` 의 `default_case` 로 바꾼다(`inputs/README.md` §2). 다시 돌리지 않는다 | `docs/INPUT_REGISTRY_SPEC.md` 7절 2단계 |
| `D_image_early/` | 39 | `ws_*` 파이프라인 이전의 영상·보정 처리(베인 경계, 수동 윤곽, 배율 보정, 초기 모따기) | `R22_CONDITIONS.md` 9절, `docs/EXP_IMAGE_ANALYSIS_SUMMARY.md` |

옮기지 않고 `scripts/` 에 남긴 것(남은 스크립트가 import 함): `bush_contour_merge`, `chamfer_band`, `chamfer_w_map` (← `ws_case.py`), `flat_datum_rebuild`, `flat_datum_place` (← `ws_flatplate_case.py`).

## 다시 돌리려면

대부분 `ROOT = Path(__file__).resolve().parents[1]` 로 저장소 루트를 잡으므로 **이 폴더 안에서는 경로가 틀린다.** 다시 돌릴 때는 파일을 잠시 `scripts/` 로 복사해 저장소 루트에서 실행한다.

```powershell
Copy-Item archive/scripts/C_integrator/rtol_convergence.py scripts/
$env:PYTHONPATH = "src;scripts"; python scripts/rtol_convergence.py
Remove-Item scripts/rtol_convergence.py
```

- 2026-11-27 `src` 분리(`mochi.common` / `mochi.film9` / `mochi.gt7`) 이전에 쓴 파일은 옛 경로(`mochi.dynamics` 등)를 import 하므로 그대로는 돌지 않는다. import 줄을 새 경로로 바꿔야 한다.
- `D_image_early/` 의 일부는 OpenCV(`cv2`)가 필요하다(지금 `.venv` 에는 없음).
- 결과 숫자는 그 뒤의 물리 수정으로 달라질 수 있다. 기록된 숫자는 `CHANGES.md` 와 근거 문서를 본다.

## 파일

- `A_deck/`: apply_pifilm_deck, apply_review_v3, apply_review_v4, add_quasi1d_equations_p3, update_slide29_void, recolor_ob_black, make_improvement_slides, make_bdf_stiffness_slide, compare_journal_sign_deck, merged_deck_figures, mathtype_ole, make_model_overview_deck, make_swing_bush_deck, make_stage5_figures, make_polytropic_slide, stepped_vane_domain_figure, journal_finite_vs_short, make_daikin_model_deck
- `B_fix_checks/`: seal_sign_fix_run, seal_sign_fix_compare, compare_flat_tilt_fix, compare_journal_sign, groove_gas_compare, groove_gas_moment_compare, groove_land_mismatch, bush6_grid_check, bush6_contact_2700, chamfer_boundary_compare, chamfer_boundary_recheck
- `C_integrator/`: explicit_integrator_study, explicit_capture, compare_integrators, make_integrator_deck, make_integrator_figures, _film_probe, bdf_one_step_amplification, bdf_stiffness_compressor, make_bdf_stiffness_figures, rtol_convergence, step_size_study, run_crank_bench, crank_bench_report, run_orbit_sweep
- `E_input_registry/`: apply_rig_condition
- `D_image_early/`: vane_bow_frames, vane_dark_frame, vane_dark_trim, vane_edge_frame, vane_fillet_y, vane_fit_frame, vane_knee_frame, vane_method_repeat, vane_zoom_frame, blue_contour_analysis, dark_band_gaps, discharge_edges_testshot, grid_dots_calibration, make_blue_contour_decks, make_bush_repeat_slide, make_contour_check_deck, make_image_shapes, make_patch_vs_edge_deck, make_visualisation_deck, negative_gap_gif, scale_third_bush, scale_vane_groove, flat_datum_eval, flat_datum_vs_rig, flat_datum_w, flat_line_check, final_bush_compare, microscope_grid_calib, microscope_vs_rig_tilt, template_vs_microscope_png, width_calib_radius_check, ref_length_w, roller_groove_w_datum, rig_groove_edge, make_align_tool_data, gap_map_gif, run_chamfer_case, run_chamfer_case_ckpt, make_chamfer_gap_deck
