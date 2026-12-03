# 부시 사진 정렬 도구 (2026-11-16)

`index.html` 을 더블클릭해 Chrome 이나 Edge 로 연다 (서버 필요 없음). `align_data.js` 와 `../../Component_profile/` 사진을 같이 읽으므로 폴더 구조를 바꾸지 않는다.

## 순서
1. 부품(흡입/토출 부시)을 고르고, 사진 목록에서 오차(µm)가 큰 사진부터 고른다.
2. "선택한 사진만 보기"를 켜고 "선택 사진으로 확대". 초록 점(E_edge, 끝면 경계)이 노란 모형 선 위에 오도록 끌어서 맞춘다.
   - 거울상이면(윗면·아랫면 반대) `F` 로 뒤집는다.
   - 대략 맞춘 뒤 "자동 미세맞춤"을 누르면 회전·이동(또는 배율까지)을 다시 맞춘다.
   - 믿을 수 없는 사진은 "사용"을 끈다.
3. "저장"으로 `placement_manual.json` 을 내려받아 `results/chamfer_profile/merge/` 에 둔다.
4. `python scripts/bush_contour_merge.py results/chamfer_profile/merge/placement_manual.json`
   → `results/chamfer_profile/merge_manual/` 에 w(s), 합성 그림, 배치 기록.

## 좌표 규약
[x, y] (mm) = (scale_um_px / 1000) · Rot(theta_rad) · [flip · u, −v] + t, u·v = 사진의 열·행 (px).
모형 = 리그 영상의 보이는 윤곽 (`field_kit/shapes/r22_image_mean.json` − 0.1 mm), 원호 중심이 원점. 흡입 부시는 +x 쪽으로 볼록, 토출 부시는 리그 코드(shapes.SIDE = −1)처럼 거울상으로 −x 쪽 볼록.
s = 원호 아래 모서리에서 원호를 따라간 뒤 평면을 거쳐 돌아오는 거리 (mm).

## 데이터 다시 만들기
사진을 추가하거나 바꾸면 `python archive/scripts/D_image_early/make_align_tool_data.py` (자동 배치는 먼저 `python scripts/bush_contour_merge.py`).
