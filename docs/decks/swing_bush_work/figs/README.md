# 덱 GIF — 생성 스크립트·프레임·규격

`make_deck_gifs.py` 하나가 세 GIF와 그 프레임 PNG, 정지 그림 하나를 만든다
(DRAFT_REVIEW_v2 7·10·18페이지). 프레임을 손으로 고치려면 `frames/` 의 PNG를 고친 뒤
스크립트의 `_save_gif` 만 다시 부르면 된다.

```
python docs/decks/swing_bush_work/figs/make_deck_gifs.py              # 셋 다
python docs/decks/swing_bush_work/figs/make_deck_gifs.py kinematics   # 하나만
python scripts/make_swing_bush_deck.py                                 # 덱에 다시 넣기
```

| 폴더 | 덱 페이지 | 프레임 | 간격 | 재생 | 해상도 | 수치 출처 |
|---|---|---|---|---|---|---|
| `kinematics/` | 7 (기준점·몸체 기호) | 72 | 5°/프레임 (θ = 0 … 355°) | 100 ms, 무한 반복 (1회전 7.2 s) | 540 × 540 px | `mochi.geometry.prescribed_state`, 실측 치수; $O_s$, $O_d$ = $O_h$ ± 20 µm → `results/data/stage5/kinematics_points.dat` |
| `film_domain/` | 11 (유막 풀이 영역) | 72 | 5°/프레임 | 100 ms, 무한 반복 | 540 × 660 px | `rotor_land_interval` ∩ 피스 면, `flat_contact_length_m` → `results/data/stage5/film_domain.dat` |
| `clearance_1800/` | 22 (네 간극) | 72 | 5°/프레임 (가장 가까운 2° 출력점) | 100 ms, 무한 반복 | 1000 × 440 px | `results/data/speed_sweep/prediction_1800rpm.dat` 에서 읽음 (계산 안 함) |
| — | 22 정지 그림 | 1 | — | — | 200 dpi | `results/stage5/clearance_vs_theta_1800rpm.png` (같은 `.dat`) |

프레임 파일명: `frames/frame_<번호>_theta<각도>.png`.

## 그림 안 표기 규칙

- 좌표축(눈금·축 이름)만 넣는다. 점 이름, 색 의미, 선 종류, 치수는 **슬라이드 본문 범례**에 있다.
- 색은 덱 전체와 같다: $O$ 검정, $O_c$ 초록, $O_h$ 금색, $O_s$ 파랑, $O_d$ 주황; 곡면막 파랑, 평면막 초록,
  베인 보라, 로터 회색, 부시 회청색. 궤적선은 파랑 계열 (요청: v2 7페이지).
- `clearance_1800` 의 $h$ 축은 symlog (1 µm 이하 선형, 위 로그) — 상사점 부근 16 µm 스파이크와
  0–2 µm 대역을 한 축에 같이 보이게 하려는 것. 왼쪽 그림의 점선은 그 프레임 랜드 위에서 $h = 0$ 이 되는
  편심 경계(랜드 위 $c_c$ 호 + 양 끝 접선) — 곡면은 랜드에서만 막혀 있어 $|\mathbf{e}_h|$ 가 $c_c$ 보다 클 수 있다.
