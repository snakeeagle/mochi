"""Build the numerical-methods deck for the reference-rig model (figures + PowerPoint).

Covers what the solver actually does, in the order it does it: time stepping, the 1-D
Reynolds discretisation on the two bush films, the closed-form models that need no grid, and
the flow that ties them together.

Figures land in ``results/validation/`` (one plot per file, docs/plotting_conventions.md),
the deck in ``docs/decks/numerics_2026-09.pptx``.

Usage::

    python scripts/make_numerics_deck.py
"""

from __future__ import annotations

import pathlib
import sys

sys.path.insert(0, "src")

import numpy as np  # noqa: E402

FIGURE_DIR = pathlib.Path("results/validation")
DECK_PATH = pathlib.Path("docs/decks/numerics_2026-09.pptx")

# Two spellings on purpose: python-pptx wants bare hex, matplotlib wants a leading "#".
INK = "1F2933"
INK_MPL = "#1f2933"
MUTED = "5C6068"
MUTED_MPL = "#5c6068"
PAD_COLOUR = "#3d7fc1"
ARC_COLOUR = "#e8752a"
FACE_COLOUR = "#9aa8b8"
GUIDE = "#5c6068"


def _style(plt) -> None:
    plt.rcParams["font.family"] = "Malgun Gothic"
    plt.rcParams["mathtext.fontset"] = "stix"
    plt.rcParams["axes.unicode_minus"] = False


def mesh_figure(path: pathlib.Path) -> pathlib.Path:
    """Where the two bush films put their nodes, on the real piece cross-section."""

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    _style(plt)
    from mochi.film9.reference import RigGeometry

    geo = RigGeometry()
    radius = geo.bush_radius_m * 1e3
    chord = geo.chord_offset_m * 1e3
    alpha = geo.segment_half_angle_rad
    pad = geo.pad_length_m * 1e3
    half = radius * np.sin(alpha)

    fig, ax = plt.subplots(figsize=(7.8, 5.2))
    beta = np.linspace(-alpha, alpha, 400)
    ax.fill(
        np.concatenate([[chord], radius * np.cos(beta), [chord]]),
        np.concatenate([[-half], radius * np.sin(beta), [half]]),
        color=FACE_COLOUR, alpha=0.22, zorder=0,
    )
    ax.plot(radius * np.cos(beta), radius * np.sin(beta), color=ARC_COLOUR, linewidth=2.2)
    ax.plot([chord, chord], [-half, half], color=PAD_COLOUR, linewidth=2.2)

    # Flat-film nodes as short ticks pointing away from the piece, so they read against
    # the chord line itself rather than disappearing into it.
    for y in np.linspace(-0.5 * pad, 0.5 * pad, 121):
        ax.plot([chord - 0.32, chord], [y, y], color=PAD_COLOUR, linewidth=0.7)
    b_nodes = np.linspace(-alpha, alpha, 101)
    ax.plot(radius * np.cos(b_nodes), radius * np.sin(b_nodes), ".", color=ARC_COLOUR,
            markersize=3.2)

    ax.plot([0], [0], "o", color=GUIDE, markersize=5)
    ax.text(0.25, -0.62, "$O_p$", color=GUIDE, fontsize=11)
    ax.annotate("", xy=(chord, -half - 0.9), xytext=(0, -half - 0.9),
                arrowprops={"arrowstyle": "<->", "color": GUIDE, "lw": 1.0})
    ax.text(0.5 * chord, -half - 1.55, "$R_b - H$ = 2.00 mm", color=GUIDE,
            fontsize=9.5, ha="center")
    ax.text(chord - 0.5, half + 0.55, "평면막 (블레이드 쪽)", color=PAD_COLOUR,
            fontsize=11, ha="right", va="bottom")
    ax.text(chord - 0.5, half - 0.1, "$n_s = 121$,  $L_c$ = 8.00 mm", color=PAD_COLOUR,
            fontsize=10, ha="right", va="top")
    ax.text(radius + 0.6, 1.8, "곡면막 (시트 쪽)", color=ARC_COLOUR,
            fontsize=11, ha="left", va="bottom")
    ax.text(radius + 0.6, 1.3, "$n_\\beta = 101$", color=ARC_COLOUR,
            fontsize=10, ha="left", va="top")

    ax.set_xlabel("x (mm)")
    ax.set_ylabel("y (mm)")
    ax.set_title("부시 조각 단면과 두 유막의 격자 (세그먼트 반각 70.53°)")
    ax.set_aspect("equal")
    ax.set_xlim(-4.6, radius + 4.6)
    ax.set_ylim(-half - 2.4, half + 2.1)
    ax.grid(True, color="#e6e6e6", linewidth=0.6)
    ax.set_axisbelow(True)

    path.parent.mkdir(parents=True, exist_ok=True)
    fig.tight_layout()
    fig.savefig(path, dpi=170)
    plt.close(fig)
    return path


def flow_figure(path: pathlib.Path) -> pathlib.Path:
    """One right-hand side evaluation, from state to accelerations."""

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

    _style(plt)
    fig, ax = plt.subplots(figsize=(9.8, 5.6))
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 56)
    ax.axis("off")

    def box(x, y, w, h, text, colour, size=9.5):
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.6",
                                    linewidth=0, facecolor=colour))
        ax.text(x + w / 2, y + h / 2, text, ha="center", va="center",
                color="white", fontsize=size)

    def arrow(x1, y1, x2, y2):
        ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle="-|>",
                                     mutation_scale=11, color=GUIDE, linewidth=1.1))

    box(2, 45, 22, 8, "BDF 적분기\n상태 $\\mathbf{s}\\in\\mathbb{R}^{18}$", INK_MPL)
    box(2, 32, 22, 8, "뉴턴 코렉터\n$(I - c h J)\\Delta = r$", "#36454F")
    arrow(13, 45, 13, 40)
    box(31, 45, 30, 8, "운동학·가스 하중 (폐형)\n$\\psi(\\theta)$, 챔버압, 롤러 OD", "#5c6068")
    arrow(24, 49, 31, 49)
    box(31, 31, 14, 9, "평면막\nFVM", PAD_COLOUR)
    box(47, 31, 14, 9, "곡면막\nFVM", ARC_COLOUR)
    box(63, 31, 14, 9, "저널막\nOcvirk 폐형", "#50808e")
    box(31, 20, 14, 8, "G–T 접촉\n평면", "#7a8b9c")
    box(47, 20, 14, 8, "G–T 접촉\n곡면", "#7a8b9c")
    box(63, 20, 14, 8, "시일 접촉\nHertz 폐형", "#50808e")
    for x in (38, 54, 70):
        arrow(46, 45, x, 40.5)
        arrow(x, 31, x, 28.5)
        arrow(x, 20, x, 17.5)
    # One collection step, so no arrow has to cross a box on its way out.
    box(31, 11, 46, 6, "조각·롤러별 힘·모멘트 합", "#36454F", size=10.5)
    box(82, 11, 16, 29, "강체 가속도\n몸체별 $3\\times3$\n$\\dot{\\mathbf{s}}$", INK_MPL)
    arrow(77, 14, 82, 20)
    arrow(90, 11, 90, 6.5)
    box(31, 2, 46, 5, "$\\dot{\\mathbf{s}} = f(t, \\mathbf{s})$    적분기로 복귀",
        "#36454F", size=10.5)
    arrow(31, 4.5, 13, 4.5)
    arrow(13, 4.5, 13, 32)
    ax.text(2, 26, "격자가 있는 곳은\n두 유막뿐\n(1-D, 축방향 균일)", color=MUTED_MPL,
            fontsize=9.5, va="top")
    ax.set_title("우변 한 번의 평가 흐름", fontsize=13)

    path.parent.mkdir(parents=True, exist_ok=True)
    fig.tight_layout()
    fig.savefig(path, dpi=170)
    plt.close(fig)
    return path


# ---------------------------------------------------------------------------
# Deck
# ---------------------------------------------------------------------------

SLIDE_W, SLIDE_H = 13.333, 7.5


def _blank(deck):
    return deck.slides.add_slide(deck.slide_layouts[6])


def _fill(slide, colour):
    from pptx.dml.color import RGBColor

    slide.background.fill.solid()
    slide.background.fill.fore_color.rgb = RGBColor.from_string(colour)


def _text(slide, left, top, width, height, runs, *, space_after=6):
    """``runs`` is a list of ``(text, size, bold, colour)``; each becomes one paragraph."""

    from pptx.dml.color import RGBColor
    from pptx.util import Inches, Pt

    box = slide.shapes.add_textbox(Inches(left), Inches(top), Inches(width), Inches(height))
    frame = box.text_frame
    frame.word_wrap = True
    for index, (text, size, bold, colour) in enumerate(runs):
        para = frame.paragraphs[0] if index == 0 else frame.add_paragraph()
        para.space_after = Pt(space_after)
        run = para.add_run()
        run.text = text
        run.font.size = Pt(size)
        run.font.bold = bold
        run.font.name = "Times New Roman"
        run.font.color.rgb = RGBColor.from_string(colour)
    return box


def _title_slide(deck, title, subtitle):
    slide = _blank(deck)
    _fill(slide, INK)
    _text(slide, 1.0, 2.6, 11.3, 1.4, [(title, 40, True, "FFFFFF")])
    _text(slide, 1.0, 4.1, 11.3, 1.2, [(subtitle, 16, False, "C7CDD4")])


def _section(deck, number, title, lead):
    slide = _blank(deck)
    _fill(slide, "F4F6F7")
    _text(slide, 0.9, 2.3, 1.8, 1.4, [(number, 54, True, "C0C8CF")])
    _text(slide, 2.7, 2.5, 9.7, 1.0, [(title, 32, True, INK)])
    _text(slide, 2.7, 3.6, 9.7, 1.6, [(lead, 15, False, MUTED)])


def _content(deck, title, rows, *, image=None, image_box=None, note=None):
    from pptx.util import Inches

    slide = _blank(deck)
    _fill(slide, "FFFFFF")
    _text(slide, 0.8, 0.45, 11.8, 0.9, [(title, 27, True, INK)])
    width = 5.6 if image else 11.8
    runs = []
    for head, body in rows:
        runs.append((head, 15, True, INK))
        runs.append((body, 12, False, MUTED))
    _text(slide, 0.8, 1.5, width, 5.3, runs, space_after=9)
    if image:
        left, top, wide = image_box or (6.7, 1.6, 6.0)
        slide.shapes.add_picture(str(image), Inches(left), Inches(top), width=Inches(wide))
    if note:
        _text(slide, 0.8, 6.9, 11.8, 0.4, [(note, 10, False, "8A9199")])


def build_deck(path: pathlib.Path, mesh: pathlib.Path, flow: pathlib.Path) -> pathlib.Path:
    from pptx import Presentation
    from pptx.util import Inches

    deck = Presentation()
    deck.slide_width = Inches(SLIDE_W)
    deck.slide_height = Inches(SLIDE_H)

    _title_slide(
        deck,
        "참조기 부시 모델의 수치해석",
        "시간 전진 · 공간 이산화 (FVM) · 폐형 모델 · 전체 흐름      mochi, 2026-09",
    )

    _section(deck, "1", "시간 전진", "18개 상태를 크랭크 회전에 걸쳐 어떻게 밀고 나가는가")
    _content(
        deck,
        "상태 벡터와 운동방정식",
        [
            ("상태는 위치 9 + 속도 9 = 18개",
             "롤러 편심 2, 롤러 자세 1, 조각 2개 × (중심 2 + 자세 1)."),
            ("좌변은 몸체별 3×3 블록대각",
             "세 몸체가 힘으로만 연결되고 기구학적 구속이 없어 전역 9×9가 필요 없다. "
             "질량중심이 기준점(조각은 아크중심, 롤러는 중심)에서 벗어나 비대각항이 생긴다."),
            ("적분기에는 명시적 우변이 전달된다",
             "3×3 역산이 우변 안에서 끝나므로 DAE도 질량행렬 옵션도 쓰지 않는다."),
            ("스퀴즈 항에 시간 차분이 없다",
             "유막 두께의 시간 변화율이 상태 속도의 닫힌 식이라 과거 값이 필요 없다. "
             "그래서 계가 ODE로 유지된다."),
        ],
        note=(
            "mochi.common.rigid_body.rigid_body_accelerations, "
            "mochi.film9.reference"
        ),
    )
    _content(
        deck,
        "BDF와 뉴턴 코렉터",
        [
            ("풀어야 하는 것은 대수 방정식",
             "다음 상태가 양변에 있어 명시적으로 풀 수 없다. 예측자와 코렉터는 "
             "같은 시각의 값이며 둘 사이에 시간 간격은 없다."),
            ("뉴턴 행렬은 단위행렬 빼기 (스텝 ÷ 차수계수 × 자코비안)",
             "I − cJ 이고 c = Δt/α(q) 다. 스텝은 실제 물리 시간이고 Δt 는 c 안에 한 번만 "
             "들어간다. 스텝이 작아지면 행렬이 단위행렬에 가까워져 수렴이 쉬워진다."),
            ("가변 스텝은 계수가 아니라 이력으로 처리된다",
             "계수표는 등간격 값이고, 스텝이 바뀌면 차분 배열을 새 간격으로 재스케일한다 "
             "(change_D). 차수를 올리려면 같은 스텝으로 q+1 스텝이 필요한데 그런 구간이 "
             "0.1~1.5 % 뿐이라, 실제로는 차수 1–3에서 돈다."),
            ("자코비안은 18×18 전진 유한차분",
             "해석 자코비안은 없다. 희소구조를 시도했으나 롤러 행 3개가 18열 전부에 "
             "의존해 열 그룹이 18개 그대로라 이득이 없었다. 자코비안이 우변 작업의 57.7 % 라, "
             "18열을 완벽히 병렬화해도 상한은 2.20배다."),
            ("측정된 최적 허용오차는 1e-5",
             "1e-6은 658초, 1e-5는 429초, 1e-4는 490초 (같은 100도 구간). 더 느슨하게 "
             "풀면 오히려 나빠진다. 비용을 정하는 것은 오차판정이 아니라 뉴턴 수렴성이다."),
        ],
        note="scipy.integrate.solve_ivp(method='BDF'), solve_bdf_system",
    )

    _section(deck, "2", "공간 이산화", "격자가 있는 곳은 두 부시 유막뿐이다")
    _content(
        deck,
        "1-D Reynolds, 보존형 유한체적",
        [
            ("푸는 식",
             "d/dx ( h³ dp/dx ) = 12 mu ( u_bar dh/dx + dh/dt ),  양끝 압력 지정."),
            ("이산화되는 것은 압력뿐",
             "유막 두께와 그 공간 미분은 해석식에 값을 넣어 얻는다. 두께에는 차분이 없다."),
            ("절점 중심 FVM, 면 플럭스 보존",
             "면에서 플럭스를 만들고 그 차이를 취한다. 한 절점이 내주는 플럭스가 이웃이 "
             "받는 것과 같은 수라 질량이 자동 보존된다. 비보존형으로 전개하면 깨진다."),
            ("삼대각 직접 해법, 반복 없음",
             "LAPACK gtsv (Thomas). 유막 하나에 선형계 하나. 가스 편향은 Reynolds가 "
             "압력에 선형이라 중첩으로 처리하며 누적 적분이면 된다."),
        ],
        note="mochi.common.films.solve_line_pressure",
    )
    _content(
        deck,
        "부시 표면의 격자",
        [
            ("두 유막 모두 미끄럼 방향 1-D",
             "축방향은 균일하다고 두므로 두 번째 차원이 없다."),
            ("평면막은 코드를 따라 균일, 121점",
             "유효 패드 길이 8.00 mm. 도면의 10 mm를 쓰면 측정 틸트에서 유막이 "
             "72각도 중 5개에서 음수가 된다."),
            ("곡면막은 방위각으로 균일, 101점",
             "세그먼트 반각 70.53도. 그 밖에는 재료가 없다."),
            ("면 계수는 절점값의 산술평균을 세제곱",
             "평면은 두께가 좌표에 선형이라 중점값과 정확히 일치한다. 곡면만 2차 오차."),
        ],
        image=mesh,
        image_box=(6.9, 1.6, 5.9),
        note="results/validation/bush_film_mesh.png",
    )
    _content(
        deck,
        "폐형 대조 — 차분은 문제가 아니다",
        [
            ("곡면막 대 long-bearing (Sommerfeld)", "최대 상대오차 2.33e-06"),
            ("평면막 대 경사 슬라이더", "최대 상대오차 1.06e-07"),
            ("저널막 대 Ocvirk", "최대 상대오차 1.11e-04"),
            ("어느 축소를 쓸지는 형상비가 정한다",
             "크랭크핀 저널은 길이/지름 0.739라 축으로 새므로 단폭(Ocvirk). 부시 곡면은 "
             "1.317이라 선을 따라 새므로 장폭. 평면은 축높이가 미끄럼 길이보다 훨씬 크다."),
        ],
        note="results/data/validation/reynolds_*.dat",
    )

    _section(deck, "3", "폐형 모델", "격자 없이 닫힌 식으로 처리하는 세 가지")
    _content(
        deck,
        "Ocvirk 단폭 저널 베어링",
        [
            ("무엇을 버리는가",
             "원주 방향의 압력구동 유동항을 버린다. 압력의 각도 의존성을 버리는 것이 아니다."),
            ("그래서 폐형이 된다",
             "각도 미분이 사라져 각도가 독립변수에서 매개변수로 내려앉는다. 이웃한 각도끼리 "
             "연성이 없으니 경계값 문제를 풀 일이 없다."),
            ("압력장은 축방향 포물선",
             "양 끝 압력이 알려져 있어 적분상수를 따로 정할 필요가 없다."),
            ("상태에서 극좌표 변화율로의 대수 사상",
             "편심비 변화율이 스퀴즈로, 자세각 변화율은 동반속도를 깎는 항으로 들어간다. "
             "편심비는 0.995에서 캡."),
        ],
        note="mochi.common.journal, mochi.common.journal",
    )
    _content(
        deck,
        "Hertz 선접촉 (Palmgren 역산)",
        [
            ("순방향 경험식",
             "접근량[mm] = 3.84e-5 × 하중[N]^0.9 / 길이[mm]^0.8."),
            ("코드는 상태에서 하중을 얻으므로 뒤집어 쓴다",
             "지수가 3/2가 아니라 1.111이다. 선접촉은 하중이 커지면 접촉폭도 함께 자라 "
             "거의 선형이다. 100 N에서 침투량 약 0.22 마이크로미터."),
            ("침투량은 롤링피스톤 조건에서 나온다",
             "반경 간극이 크랭크 반경과 같아, 저널 간극이 허용하는 중심 이동이 곧 침투량. "
             "참조기도 22.0 − 16.8 = 5.2 mm로 동일하다."),
            ("개시는 매끄럽게",
             "0과의 최댓값을 30 나노미터 폭으로 둥글린다. 그 꺾임이 적분기를 세운다."),
        ],
        note="mochi.common.contact.hertz_line_contact_force_n, PHYSICS.md 4.15",
    )
    _content(
        deck,
        "Greenwood–Tripp 돌기 접촉",
        [
            ("정점 높이가 Gauss 분포라는 가정에서 나오는 통계적 접촉압",
             "합성 거칠기 0.53 마이크로미터, 정점 반지름 10 마이크로미터, "
             "환산 탄성계수 115 GPa (강-강)."),
            ("표준 적분은 폐형이 없어 T02 식(17)과 같은 피팅을 쓴다",
             "피팅되는 것은 Gauss 적분 F(5/2) 뿐이다: F(5/2) = 4.4086e-5 × "
             "(4 − 유막/거칠기)^6.804. 압력은 여기에 K·E'·√(거칠기/정점반지름) 을 곱한 값이다. "
             "유막 파라미터가 4 이상이면 정확히 0이고 5 GPa에서 상한."),
            ("지수 6.804가 하중 분담을 자동 조절한다",
             "유막이 얇아지면 돌기압이 솟아 남은 하중을 가져간다. 임의의 페널티 상수가 없다."),
            ("평면은 자세에도 저항한다",
             "패드를 따라 적분하므로 법선력과 모멘트가 둘 다 나온다. 곡면은 반경 압력이 "
             "조각 중심을 지나 모멘트를 만들지 않는다."),
        ],
        note="mochi.common.contact, docs/contact_models.md",
    )

    _section(deck, "4", "전체 흐름", "상태에서 가속도까지, 한 번의 우변 평가")
    slide = _blank(deck)
    _fill(slide, "FFFFFF")
    _text(slide, 0.8, 0.4, 11.8, 0.8, [("우변 한 번의 평가", 27, True, INK)])
    slide.shapes.add_picture(str(flow), Inches(1.1), Inches(1.3), width=Inches(11.1))
    _text(slide, 0.8, 6.95, 11.8, 0.4,
          [("우변 1회당 삼대각 해법 4개 (조각 2 × 유막 2). 나머지는 전부 폐형.",
            10, False, "8A9199")])

    _content(
        deck,
        "비용이 어디로 가는가",
        [
            ("크랭크 1도당 우변 약 6,700회, 삼대각 해법 약 26,800회",
             "자코비안 열을 포함한 수다. nfev 는 2,443회뿐인데, SciPy 의 nfev 가 "
             "자코비안 열을 세지 않기 때문이다 (num_jac 은 카운터 없는 _fun 을 쓴다). "
             "121점 Thomas는 마이크로초 단위이고, 비용은 선형계가 아니라 뉴턴 재시도에 있다."),
            ("자코비안 재계산 1도당 236회 (100도 구간 19,000~27,000회)",
             "SciPy BDF는 코렉터가 실패했을 때만 자코비안을 다시 만든다. 건강한 문제라면 "
             "수십 스텝에 한 번이다 — 측정은 스텝당 0.595회, 생산 모델도 0.336회다."),
            ("강성의 출처는 스퀴즈의 두께 세제곱 반비례",
             "가장 두꺼운 유막(10 마이크로미터)에서도 시상수 181 나노초, 크랭크 주기는 "
             "35.7 밀리초. 사점은 출처가 아니라 두께를 통한 증폭기다."),
            ("자코비안을 어렵게 하는 것",
             "위치 블록에 스퀴즈의 두께 네제곱 반비례(측정으로 확인)와 돌기 접촉의 "
             "6.804제곱이 들어간다. 속도 블록은 선형이라 정확하다."),
        ],
        note="측정 조건: BDF, 허용오차 1e-5, 평면 121점, 곡면 101점",
    )

    path.parent.mkdir(parents=True, exist_ok=True)
    deck.save(str(path))
    return path


def main() -> int:
    mesh = mesh_figure(FIGURE_DIR / "bush_film_mesh.png")
    print(f"wrote {mesh}")
    flow = flow_figure(FIGURE_DIR / "rhs_flow.png")
    print(f"wrote {flow}")
    print(f"wrote {build_deck(DECK_PATH, mesh, flow)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
