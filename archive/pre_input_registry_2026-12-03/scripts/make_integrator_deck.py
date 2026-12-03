"""Build the time-integration deck on the lab template: the equations the solver actually solves.

The left-hand side 3x3, the BDF relation, the predictor, the Newton corrector line by line, the
Jacobian, and the tolerance and step-size logic -- constants from the SciPy source this project
runs on (1.18.0), measured numbers from the reference-rig model. The explicit-integrator study
(``docs/explicit_integrator_study_2026-10.md``) is deliberately not in this deck.

Format follows ``Lab_Presentation_format_New_20240509.pptx``: its title-slide layout, then
"Title Subtitle Content" slides, Arial / 맑은 고딕 text, symbols as Times New Roman text, and the
longer equations as Equation-tool objects in Times New Roman (``m:nor``), each slide closing on
a summary sentence. Helpers come from ``make_geometry_deck``.

Usage::

    python scripts/make_integrator_deck.py
"""

from __future__ import annotations

import re
import sys
from pathlib import Path

from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.shapes import MSO_SHAPE
from pptx.enum.text import PP_ALIGN

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

from make_geometry_deck import (  # noqa: E402
    DISCHARGE,
    GREY,
    HEADER,
    TEMPLATE,
    Frame,
    Machine,
    _drop_template_slides,
    _summary,
    _table,
    _title,
    box_in,
    bv,
    cat,
    ddot,
    dot,
    frac,
    math_box_in,
    matrix,
    nary,
    paren,
    sqrt,
    sub,
    subsup,
    sup,
    text_box_in,
    u,
    v,
    wrap_math,
)

OUT = ROOT / "docs" / "decks" / "numerics_time_integration_2026-09.pptx"
PANEL = RGBColor(0xF2, 0xF4, 0xF6)
LAB = RGBColor(0x15, 0x6C, 0x87)  # the template's speaker colour

_HANGUL = re.compile(r"[\u1100-\u11ff\u3130-\u318f\uac00-\ud7a3]")


def rich(text: str):
    """Plain runs from light markup: ``$...$`` is mathematics, the rest is prose.

    Inside ``$``: letters are italic, everything else upright; ``_{..}`` / ``_x`` subscript
    (italic for a single letter, upright otherwise), ``^{..}`` / ``^x`` superscript,
    ``\\b{..}`` bold italic (vectors), ``\\r{..}`` upright text. Outside ``$``: Hangul in
    맑은 고딕, everything else in Arial.
    """

    runs: list[tuple[str, str]] = []
    for k, part in enumerate(text.split("$")):
        if not part:
            continue
        if k % 2 == 0:
            for chunk in re.findall(
                r"[\u1100-\u11ff\u3130-\u318f\uac00-\ud7a3\s]+|[^\u1100-\u11ff"
                r"\u3130-\u318f\uac00-\ud7a3]+",
                part,
            ):
                runs.append((chunk, "ko" if _HANGUL.search(chunk) else "en"))
            continue
        i = 0
        while i < len(part):
            ch = part[i]
            if ch in "_^":
                if part[i + 1] == "{":
                    j = part.index("}", i)
                    body = part[i + 2 : j]
                    i = j + 1
                else:
                    body = part[i + 1]
                    i += 2
                if ch == "^":
                    runs.append((body, "sup"))
                else:
                    single = len(body) == 1 and body.isalpha()
                    runs.append((body, "sub" if single else "rsub"))
                continue
            if part.startswith("\\b{", i) or part.startswith("\\r{", i):
                j = part.index("}", i)
                runs.append((part[i + 3 : j], "vec" if part[i + 1] == "b" else "up"))
                i = j + 1
                continue
            runs.append((ch, "var" if ch.isalpha() else "up"))
            i += 1
    merged: list[tuple[str, str]] = []
    for text_, kind in runs:
        if merged and merged[-1][1] == kind and kind in ("up", "ko", "en"):
            merged[-1] = (merged[-1][0] + text_, kind)
        else:
            merged.append((text_, kind))
    return merged


def prose(slide, x, y, w, h, items, *, size=14, name=None):
    """``items``: ``("h", text)`` heading, ``("p", text)`` body line, ``("w", text)`` warning."""

    lines, colours = [], []
    for kind, text in items:
        runs = rich(text)
        lines.append(runs)
        colours.append(kind)
    box = text_box_in(slide, x, y, w, h, lines, size=size, name=name, spacing=4)
    for para, kind in zip(box.text_frame.paragraphs, colours, strict=True):
        for run in para.runs:
            if kind == "h":
                run.font.bold = True
                run.font.size = run.font.size + 12700 * 2  # +2 pt
            elif kind == "w":
                run.font.color.rgb = DISCHARGE
    return box


def panel(slide, x, y, w, h):
    return box_in(
        slide,
        x,
        y,
        w,
        h,
        shape=MSO_SHAPE.ROUNDED_RECTANGLE,
        fill=PANEL,
        line=None,
        name="수식 패널",
    )


def equations(slide, x, y, w, h, lines, *, size=16, name="수식"):
    box, fallback = math_box_in(slide, x, y, w, h, lines, size=size, name=name, spacing=4)
    wrap_math(box, fallback)
    return box


def content_slide(prs, layout, title, subtitle):
    slide = prs.slides.add_slide(layout)
    _title(slide, rich(title), rich(subtitle))
    return slide


def source(slide, text):
    text_box_in(
        slide,
        8.6,
        6.3,
        4.55,
        0.28,
        [rich(text)],
        size=10,
        align=PP_ALIGN.RIGHT,
        color=GREY,
        name="출처",
    )


# ---- shorthand for equations ----------------------------------------------------------------


def s_(idx="n+1"):
    return sub(v("s"), u(idx))


def s_star():
    return subsup(v("s"), u("n+1"), u("*"))


def f_at(arg):
    return cat(v("f"), paren(cat(sub(v("t"), u("n+1")), u(", "), arg)))


def norm(x):
    return paren(x, "‖", "‖")


# ---- slides ------------------------------------------------------------------------------------


def title_slide(prs):
    slide = prs.slides.add_slide(prs.slide_layouts[1])  # "Blank", as the template's title slides
    box_in(
        slide,
        0.0,
        0.0,
        13.333,
        3.87,
        shape=MSO_SHAPE.RECTANGLE,
        fill=RGBColor(0xF4, 0xF6, 0xF8),
        line=None,
        name="표지 그림 영역",
    )
    mc = Machine(0.0)
    mc.draw(slide, Frame((10.6, 1.98), 0.042), line_width=1.0)
    text_box_in(
        slide, 0.67, 4.12, 9.5, 1.3, [[("시간 적분의 수식", "ko")]], size=36, name="표지 제목"
    )
    text_box_in(
        slide,
        0.67,
        4.95,
        11.5,
        0.5,
        [rich("좌변 3×3 · BDF 관계식 · 예측자 · 뉴턴 코렉터 · 자코비안 · 허용오차와 스텝 제어")],
        size=18,
        name="표지 부제",
    )
    box = text_box_in(slide, 0.67, 5.58, 6.0, 0.4, [[("이름", "ko")]], size=18, name="발표자")
    for run in box.text_frame.paragraphs[0].runs:
        run.font.bold = True
        run.font.underline = True
        run.font.color.rgb = LAB
    text_box_in(
        slide,
        0.67,
        6.0,
        6.5,
        0.7,
        [
            [("Applied Fluid Mechanics Lab", "en")],
            [("Mechanical Engineering, KAIST", "en")],
        ],
        size=16,
        name="소속",
    )
    text_box_in(
        slide,
        7.17,
        6.3,
        5.5,
        0.5,
        [[("mochi 수치 모델 검토 | 2026-10-02", "ko")]],
        size=16,
        align=PP_ALIGN.RIGHT,
        name="행사와 날짜",
    )


def slide_state(prs, layout):
    slide = content_slide(prs, layout, "상태와 좌변", "2차 운동방정식 9개를 1차 18상태로 펼친다")
    panel(slide, 0.3, 1.38, 12.75, 1.55)
    equations(
        slide,
        0.5,
        1.5,
        12.4,
        1.4,
        [
            [
                (
                    "m",
                    lambda: cat(
                        v("s"),
                        u(" = "),
                        paren(matrix([[v("q")], [dot(v("q"))]]), "[", "]"),
                        u(" ∈ "),
                        sup(u("ℝ"), u("18")),
                        u(",    "),
                        v("q"),
                        u(" = ("),
                        sub(v("e"), v("jx")),
                        u(", "),
                        sub(v("e"), v("jy")),
                        u(", "),
                        sub(v("δφ"), v("r")),
                        u(", "),
                        sub(v("x"), u("S")),
                        u(", "),
                        sub(v("y"), u("S")),
                        u(", "),
                        sub(v("φ"), u("S")),
                        u(", "),
                        sub(v("x"), u("D")),
                        u(", "),
                        sub(v("y"), u("D")),
                        u(", "),
                        sub(v("φ"), u("D")),
                        u(")"),
                    ),
                )
            ],
            [
                (
                    "m",
                    lambda: cat(
                        paren(
                            matrix(
                                [[v("I"), u("0")], [u("0"), cat(v("M"), u("("), v("q"), u(")"))]]
                            ),
                            "[",
                            "]",
                        ),
                        paren(matrix([[dot(v("q"))], [ddot(v("q"))]]), "[", "]"),
                        u(" = "),
                        paren(
                            matrix(
                                [
                                    [dot(v("q"))],
                                    [
                                        cat(
                                            bv("F"),
                                            u("("),
                                            v("q"),
                                            u(", "),
                                            dot(v("q")),
                                            u(", "),
                                            v("t"),
                                            u(")"),
                                        )
                                    ],
                                ]
                            ),
                            "[",
                            "]",
                        ),
                    ),
                )
            ],
        ],
        size=16,
    )
    prose(
        slide,
        0.3,
        3.15,
        6.2,
        3.3,
        [
            ("h", "위 9행은 항등이다"),
            ("p", "$\\r{q̇}$ 가 이미 상태 안에 있으므로 복사만 한다. 물리는 아래 9행에만 있다."),
            ("h", "적분기가 받는 것은 명시적 우변이다"),
            (
                "p",
                "3×3 역산이 우변 안에서 끝나므로 $ṡ = f(t, s)$ 꼴로 넘어간다. DAE 도 질량행렬 "
                "옵션도 쓰지 않는다.",
            ),
        ],
    )
    prose(
        slide,
        6.8,
        3.15,
        6.25,
        3.3,
        [
            ("h", "$M(q)$ 는 몸체별 3×3 블록대각이다"),
            (
                "p",
                "세 몸체(롤러, 흡입측 조각 S, 토출측 조각 D)가 힘으로만 연결되고 기구학적 구속이 "
                "없다. 그래서 9×9 를 풀 일이 없고 3×3 을 세 번 푼다.",
            ),
            ("h", "$M$ 이 $q$ 에 의존하는 이유"),
            ("p", "비대각항이 $\\b{r} = G − P$ 의 월드 성분이고, $\\b{r}$ 이 자세와 함께 돈다."),
        ],
    )
    source(slide, "mochi.film9.reference.integrate_rig_orbit")
    _summary(
        slide,
        rich(
            "적분기에는 $ṡ = f(t, s)$ 하나만 넘어가고, 질량행렬 역산은 $f$ 안에서 "
            "몸체마다 3×3 으로 끝난다."
        ),
    )


def slide_mass(prs, layout):
    slide = content_slide(
        prs,
        layout,
        "좌변의 3×3 — 질량중심이 기준점이 아닐 때",
        "운동방정식을 조각의 아크중심 $O_p$, 롤러의 중심에 대해 쓴다",
    )

    def rx():
        return sub(v("r"), v("x"))

    def ry():
        return sub(v("r"), v("y"))

    def big():
        mtx = paren(
            matrix(
                [
                    [v("m"), u("0"), cat(u("−"), v("m"), ry())],
                    [u("0"), v("m"), cat(v("m"), rx())],
                    [cat(u("−"), v("m"), ry()), cat(v("m"), rx()), sub(v("I"), v("P"))],
                ]
            ),
            "[",
            "]",
        )
        acc_ = paren(
            matrix([[sub(v("a"), u("P,x"))], [sub(v("a"), u("P,y"))], [ddot(v("φ"))]]), "[", "]"
        )
        rhs = paren(
            matrix(
                [
                    [cat(sub(v("F"), v("x")), u(" + "), v("m"), sup(dot(v("φ")), u("2")), rx())],
                    [cat(sub(v("F"), v("y")), u(" + "), v("m"), sup(dot(v("φ")), u("2")), ry())],
                    [sub(v("M"), v("P"))],
                ]
            ),
            "[",
            "]",
        )
        return cat(mtx, acc_, u(" = "), rhs)

    panel(slide, 0.3, 1.38, 7.3, 2.25)
    equations(slide, 0.5, 1.5, 7.0, 2.1, [[("m", big)]], size=18)
    prose(slide, 7.85, 1.38, 5.2, 0.4, [("h", "어디서 나오는가")])
    equations(
        slide,
        7.85,
        1.82,
        5.2,
        1.0,
        [
            [
                (
                    "m",
                    lambda: cat(
                        v("m"),
                        paren(
                            cat(
                                sub(bv("a"), v("P")),
                                u(" + "),
                                ddot(v("φ")),
                                u(" "),
                                bv("ẑ"),
                                u(" × "),
                                bv("r"),
                                u(" − "),
                                sup(dot(v("φ")), u("2")),
                                bv("r"),
                            )
                        ),
                        u(" = "),
                        bv("F"),
                    ),
                )
            ],
            [
                (
                    "m",
                    lambda: cat(
                        sub(v("I"), v("P")),
                        ddot(v("φ")),
                        u(" + "),
                        v("m"),
                        sub(paren(cat(bv("r"), u(" × "), sub(bv("a"), v("P")))), v("z")),
                        u(" = "),
                        sub(v("M"), v("P")),
                    ),
                )
            ],
        ],
        size=15,
    )
    prose(
        slide,
        7.85,
        2.9,
        5.2,
        0.8,
        [
            (
                "p",
                "두 식을 한 계로 묶으면 대칭 3×3 이 된다. "
                "$\\b{r} = G − P$ 는 월드 성분이라 자세와 함께 돈다.",
            )
        ],
        size=13,
    )
    prose(
        slide,
        0.3,
        3.85,
        6.2,
        2.6,
        [
            ("w", "$φ̇$ 는 그 몸체 자신의 각속도다 — 크랭크 $ω$ 가 아니다 (조각 ~37 대 176 rad/s)."),
            ("h", "$\\b{r} = 0$ 이면 대각으로 붕괴한다"),
            (
                "p",
                "$a_P = F / m$,  $φ̈ = M_P / I_P$. 2026-09-18 이전 모델이 이 형태였고 "
                "cm_coupling=False 가 그것을 정확히 복원한다.",
            ),
        ],
    )
    _table(
        slide,
        6.8,
        3.9,
        (1.3, 1.45, 1.45, 2.05),
        [
            (rich("조각"), rich("6.4764 g"), rich("1.4026e−7"), rich("3.6569 mm (0.61 $R_b$)")),
            (rich("롤러"), rich("138.8 g"), rich("2.3550e−5"), rich("0 (환형)")),
        ],
        header=("몸체", "질량", "관성 (kg·m²)", "|r|"),
        size=13,
        row_h=0.36,
    )
    prose(
        slide,
        6.8,
        5.05,
        6.25,
        1.2,
        [
            (
                "p",
                "조각 관성은 아크중심 기준. 원판 근사 $½MR^2 = 1.1658e−7$ 은 실제보다 16.9 % 낮다 "
                "(실제 $I_P$ 가 원판보다 20.3 % 높다).",
            ),
        ],
        size=13,
    )
    source(slide, "mochi.common.rigid_body.rigid_body_accelerations")
    _summary(
        slide,
        rich(
            "질량중심이 기준점에서 벗어나면 병진과 회전이 대칭 3×3 으로 결합하고, "
            "$\\b{r} = 0$ 이면 이전의 대각 형태로 돌아간다."
        ),
    )


def slide_bdf(prs, layout):
    slide = content_slide(
        prs,
        layout,
        "BDF가 정의하는 대수 방정식",
        "시간 전진이 아니라, 매 스텝에서 푸는 비선형 방정식이다",
    )
    panel(slide, 0.3, 1.38, 12.75, 1.75)
    equations(
        slide,
        0.5,
        1.48,
        12.4,
        1.65,
        [
            [
                (
                    "m",
                    lambda: cat(
                        s_(),
                        u(" − "),
                        v("c"),
                        u(" "),
                        f_at(s_()),
                        u(" = "),
                        s_star(),
                        u(" − "),
                        v("ψ"),
                        u(",        "),
                        v("c"),
                        u(" = "),
                        frac(cat(u("Δ"), v("t")), sub(v("α"), v("q"))),
                    ),
                )
            ],
            [
                (
                    "m",
                    lambda: cat(
                        v("ψ"),
                        u(" = "),
                        frac(u("1"), sub(v("α"), v("q"))),
                        nary(
                            "∑",
                            cat(sub(v("γ"), v("j")), u(" "), sup(u("∇"), v("j")), v("s")),
                            cat(v("j"), u("=1")),
                            v("q"),
                            True,
                        ),
                        u(",        "),
                        s_star(),
                        u(" = "),
                        nary("∑", sub(v("D"), v("i")), cat(v("i"), u("=0")), v("q"), True),
                    ),
                )
            ],
        ],
        size=17,
    )
    prose(
        slide,
        0.3,
        3.3,
        6.2,
        3.2,
        [
            (
                "w",
                "단위 점검: $c$ 는 시간, $c f$ 는 상태와 같은 단위. $\\r{Δ}t$ 는 $c$ 안에 한 번만 "
                "들어간다.",
            ),
            ("h", "미지수가 양변에 있다"),
            (
                "p",
                "그래서 명시적으로 풀 수 없고 뉴턴을 쓴다. 예측자 $s^*_{n+1}$ 과 해 $s_{n+1}$ 은 "
                "둘 다 $t_{n+1}$ 의 값이며 사이에 시간 간격이 없다.",
            ),
            ("h", "예측자는 후진차분 다항식의 외삽"),
            (
                "p",
                "$ψ$ 는 이전 값들로만 이루어진 기지량이다. 차수 $q$ 까지의 차분 배열 $D_i$ 를 "
                "그대로 더한 것이 예측자다.",
            ),
        ],
    )
    equations(
        slide,
        6.8,
        3.3,
        6.25,
        0.55,
        [
            [
                (
                    "m",
                    lambda: cat(
                        sub(v("γ"), v("q")),
                        u(" = "),
                        nary("∑", frac(u("1"), v("j")), cat(v("j"), u("=1")), v("q"), True),
                        u(",    "),
                        sub(v("α"), v("q")),
                        u(" = (1 − "),
                        sub(v("κ"), v("q")),
                        u(") "),
                        sub(v("γ"), v("q")),
                        u(",    "),
                        sub(v("C"), cat(u("err,"), v("q"))),
                        u(" = "),
                        sub(v("κ"), v("q")),
                        sub(v("γ"), v("q")),
                        u(" + "),
                        frac(u("1"), cat(v("q"), u(" + 1"))),
                    ),
                )
            ],
        ],
        size=13,
        name="계수 정의",
    )
    _table(
        slide,
        6.8,
        4.12,
        (1.25, 1.0, 1.0, 1.0, 1.0, 1.0),
        [
            (
                rich("$κ_q$"),
                rich("−0.1850"),
                rich("−0.1111"),
                rich("−0.0823"),
                rich("−0.0415"),
                rich("0"),
            ),
            (
                rich("$γ_q$"),
                rich("1.0000"),
                rich("1.5000"),
                rich("1.8333"),
                rich("2.0833"),
                rich("2.2833"),
            ),
            (
                rich("$α_q$"),
                rich("1.1850"),
                rich("1.6667"),
                rich("1.9842"),
                rich("2.1698"),
                rich("2.2833"),
            ),
            (
                rich("$C_{err,q}$"),
                rich("0.3150"),
                rich("0.1667"),
                rich("0.0991"),
                rich("0.1135"),
                rich("0.1667"),
            ),
        ],
        header=("차수 q", "1", "2", "3", "4", "5"),
        size=12,
        row_h=0.28,
    )
    prose(
        slide,
        6.8,
        5.6,
        6.25,
        0.75,
        [
            (
                "w",
                "차수 1–2 만 A-안정 (3·4·5 쐐기 반각 86.03°, 73.35°, 51.84°). 측정상 같은 "
                "$\\r{Δ}t$ "
                "로 $q+1$ 스텝이 이어지는 구간이 리그 0.1 %, 생산 1.5 % 뿐이라 실제 차수는 1–3 "
                "이다.",
            ),
        ],
        size=12,
    )
    source(slide, "scipy/integrate/_ivp/bdf.py (SciPy 1.18.0), MAX_ORDER = 5")
    _summary(
        slide,
        rich(
            "BDF 한 스텝은 $s_{n+1}$ 에 대한 비선형 방정식이고, $\\r{Δ}t$ 는 "
            "$c = \\r{Δ}t/α_q$ 를 통해 한 번만 들어간다."
        ),
    )


def slide_newton(prs, layout):
    slide = content_slide(
        prs,
        layout,
        "뉴턴 코렉터 — 한 줄씩",
        "$d = s_{n+1} − s^*_{n+1}$: 예측자로부터의 누적 보정량",
    )
    panel(slide, 0.3, 1.38, 12.75, 1.85)
    equations(
        slide,
        0.5,
        1.48,
        12.4,
        1.75,
        [
            [("m", lambda: cat(u("LU ← lu"), paren(cat(v("I"), u(" − "), v("c"), v("J")))))],
            [
                (
                    "m",
                    lambda: cat(
                        u("Δ = "),
                        sup(paren(u("LU")), u("−1")),
                        paren(
                            cat(v("c"), u(" "), f_at(v("s")), u(" − "), v("ψ"), u(" − "), v("d"))
                        ),
                    ),
                )
            ],
            [
                (
                    "m",
                    lambda: cat(
                        v("s"),
                        u(" ← "),
                        v("s"),
                        u(" + Δ,     "),
                        v("d"),
                        u(" ← "),
                        v("d"),
                        u(" + Δ"),
                    ),
                )
            ],
        ],
        size=17,
    )
    text_box_in(
        slide,
        6.0,
        1.55,
        6.9,
        0.35,
        [rich("LU 는 자코비안이 갱신되거나 $\\r{Δ}t$ 가 바뀔 때만 다시 분해")],
        size=12,
        color=GREY,
        name="설명 LU",
    )
    prose(slide, 0.3, 3.45, 6.2, 0.4, [("h", "수렴 판정 (최대 4회 반복)")])
    equations(
        slide,
        0.3,
        3.9,
        6.2,
        2.3,
        [
            [
                (
                    "m",
                    lambda: cat(
                        u("rate = "),
                        frac(norm(sub(u("Δ"), v("i"))), norm(sub(u("Δ"), cat(v("i"), u("−1"))))),
                    ),
                )
            ],
            [
                ("t", rich("수렴:  ")),
                ("m", lambda: cat(frac(u("rate"), u("1 − rate")), norm(u("Δ")), u(" < tol"))),
            ],
            [
                ("t", rich("포기:  rate ≥ 1  또는  ")),
                (
                    "m",
                    lambda: cat(
                        frac(sup(u("rate"), cat(u("4 − "), v("i"))), u("1 − rate")),
                        norm(u("Δ")),
                        u(" > tol"),
                    ),
                ),
            ],
        ],
        size=15,
        name="수렴 판정",
    )
    prose(slide, 6.8, 3.45, 6.25, 0.4, [("h", "허용치와 실패 경로")])
    equations(
        slide,
        6.8,
        3.9,
        6.25,
        0.55,
        [
            [
                (
                    "m",
                    lambda: cat(
                        u("tol = max"),
                        paren(
                            cat(
                                frac(cat(u("10"), v("ε")), u("rtol")),
                                u(", min"),
                                paren(cat(u("0.03, "), sqrt(u("rtol")))),
                            )
                        ),
                    ),
                )
            ],
        ],
        size=15,
        name="tol",
    )
    prose(
        slide,
        6.8,
        4.55,
        6.25,
        1.9,
        [
            ("p", "rtol = 1e−5 이면 tol = 3.16e−3. $i$ 는 뉴턴 반복 번호로 차수 $q$ 와 무관하다."),
            (
                "p",
                "자코비안이 낡았으면 다시 만들고 재시도 (njev 가 세는 값). 새 자코비안으로도 "
                "실패하면 "
                "$\\r{Δ}t ← 0.5 \\r{Δ}t$, LU 폐기.",
            ),
            (
                "w",
                "$\\r{Δ}t → 0$ 이면 $c → 0$ 이라 $I − cJ → I$ 이고 반복이 수축한다. 그래서 스텝 "
                "축소가 수렴을 돕는다.",
            ),
        ],
        size=13,
    )
    source(slide, "solve_bdf_system — dy = solve_lu(LU, c*f − psi − d)")
    _summary(
        slide,
        rich(
            "코렉터는 같은 LU 로 최대 4번 반복하고, 수렴이 안 되면 자코비안 갱신 → "
            "스텝 반감 순서로 물러선다."
        ),
    )


def slide_jacobian(prs, layout):
    slide = content_slide(prs, layout, "자코비안", "해석 자코비안은 없다. 18열 전진 유한차분이다")
    panel(slide, 0.3, 1.38, 12.75, 1.0)
    equations(
        slide,
        0.5,
        1.48,
        9.0,
        0.9,
        [
            [
                (
                    "m",
                    lambda: cat(
                        sub(v("J"), v("ij")),
                        u(" = "),
                        frac(
                            cat(
                                sub(v("f"), v("i")),
                                paren(
                                    cat(
                                        v("s"),
                                        u(" + Δ"),
                                        sub(v("s"), v("j")),
                                        u(" "),
                                        sub(bv("e"), v("j")),
                                    )
                                ),
                                u(" − "),
                                sub(v("f"), v("i")),
                                paren(v("s")),
                            ),
                            cat(u("Δ"), sub(v("s"), v("j"))),
                        ),
                    ),
                )
            ],
        ],
        size=17,
    )
    text_box_in(
        slide,
        8.2,
        1.65,
        4.7,
        0.5,
        [rich("열마다 적응 증분, $f$ 를 18회 평가")],
        size=13,
        color=GREY,
        name="설명 FD",
    )
    prose(slide, 0.3, 2.55, 6.2, 0.4, [("h", "측정된 블록 크기")])
    _table(
        slide,
        0.3,
        3.0,
        (3.3, 1.45, 1.0),
        [
            (rich("조각 가속도 ↔ 위치"), rich("3.3e+12"), rich("1/s²")),
            (rich("롤러 가속도 ↔ 위치"), rich("4.2e+11"), rich("1/s²")),
            (rich("가속도 ↔ 속도"), rich("1.3e+10"), rich("1/s")),
            (rich("조각 ↔ 다른 조각"), rich("0 (정확히)"), rich("—")),
        ],
        header=("블록", "크기", "단위"),
        size=13,
        row_h=0.32,
    )
    prose(
        slide,
        0.3,
        4.75,
        6.2,
        1.6,
        [
            ("h", "희소구조가 이득이 없는 이유"),
            (
                "p",
                "조각-조각 블록이 0 이라 화살 구조지만, 롤러 행 3개가 18열 전부에 의존해 어떤 "
                "두 열도 "
                "같은 차분 그룹에 못 들어간다. 18그룹 그대로다.",
            ),
        ],
        size=13,
    )
    prose(slide, 6.8, 2.55, 6.25, 0.4, [("h", "자코비안이 왜 큰가")])
    equations(
        slide,
        6.8,
        3.0,
        6.25,
        0.75,
        [
            [
                ("t", rich("스퀴즈 $F = C ḣ$, $C ∝ h^{−3}$  →  ")),
                (
                    "m",
                    lambda: cat(
                        frac(cat(u("∂"), v("F")), cat(u("∂"), v("h"))),
                        u(" = −"),
                        frac(cat(u("3"), v("C")), v("h")),
                        dot(v("h")),
                        u(" ∝ "),
                        dot(v("h")),
                        sup(v("h"), u("−4")),
                    ),
                ),
            ],
        ],
        size=14,
        name="스퀴즈 미분",
    )
    prose(
        slide,
        6.8,
        3.8,
        6.25,
        2.55,
        [
            (
                "p",
                "측정으로 확인: $h$ 가 절반이면 $C$ 는 8배, $∂F/∂h$ 는 16배. 속도 블록은 $ḣ$ 에 "
                "선형이라 차분이 정확하다.",
            ),
            (
                "p",
                "돌기 접촉은 $(4 − h/σ)^{6.804}$ 로 솟는다. 유막 0.05 µm 에서 "
                "$∂p/∂h = −5.4e14$ Pa/m.",
            ),
            (
                "w",
                "정정 (2026-10-01): 정상 구간의 증분 민감도는 중앙값 0 % 다. 정지점에서는 성분 "
                "1.3e26, "
                "최대 고유값 2.3e14, 조건수 3.7e26 인 비정규 행렬이고 우변이 3.5e24 인 발산 상태라 "
                "실제 강성인지 차분 오차인지 판정할 수 없다 (미판정).",
            ),
        ],
        size=13,
    )
    source(slide, "scipy.integrate._ivp.common.num_jac")
    _summary(
        slide,
        rich(
            "자코비안은 $f$ 18회로 만드는 전진 차분이고, 그 크기는 얇은 유막의 "
            "$h^{−4}$ 스퀴즈와 돌기 접촉이 정한다."
        ),
    )


def slide_steps(prs, layout):
    slide = content_slide(
        prs, layout, "허용오차와 스텝 제어", "무엇을 재고, 그 결과로 $\\r{Δ}t$ 를 어떻게 바꾸는가"
    )
    panel(slide, 0.3, 1.38, 12.75, 2.0)
    equations(
        slide,
        0.5,
        1.48,
        12.4,
        1.9,
        [
            [
                (
                    "m",
                    lambda: cat(
                        sub(u("scale"), v("i")),
                        u(" = "),
                        sub(u("atol"), v("i")),
                        u(" + rtol "),
                        paren(sub(v("s"), v("i")), "|", "|"),
                        u(",     error = "),
                        sub(v("C"), cat(u("err,"), v("q"))),
                        u(" "),
                        v("d"),
                        u(",     "),
                        v("E"),
                        u(" = "),
                        sub(norm(frac(u("error"), u("scale"))), u("RMS")),
                    ),
                )
            ],
            [
                ("t", rich("$E > 1$ 이면 거부:  ")),
                (
                    "m",
                    lambda: cat(
                        u("Δ"),
                        v("t"),
                        u(" ← max"),
                        paren(
                            cat(u("0.2, safety · "), sup(v("E"), cat(u("−1/("), v("q"), u("+1)"))))
                        ),
                        u(" Δ"),
                        v("t"),
                        u(",    safety = 0.9 "),
                        frac(u("2·4 + 1"), sub(u("2·4 + n"), u("iter"))),
                    ),
                ),
            ],
        ],
        size=16,
    )
    prose(
        slide,
        0.3,
        3.55,
        6.2,
        2.9,
        [
            ("h", "이 모델의 atol"),
            ("p", "변위 6개 1e−11 m · 롤러 자세 1e−9 rad · 조각 자세 2개 1e−11 · 속도 9개 1e−6"),
            (
                "w",
                "측정: 18개 중 16개가 rtol 지배라 atol 은 롤러 편심 속도 2개에만 실제로 문다. "
                "조각 중심이 절대 좌표(28 mm)여서 $rtol·|s| = 280$ nm 가 정밀도를 정한다.",
            ),
            ("h", "오차 판정은 $d$ 를 그대로 쓴다"),
            (
                "p",
                "뉴턴이 만든 보정량이 곧 국소오차 추정이므로, 코렉터가 고전하면 오차 추정도 함께 "
                "나빠진다.",
            ),
        ],
        size=13,
    )
    prose(slide, 6.8, 3.55, 6.25, 0.4, [("h", "측정: 같은 100도 구간")])
    _table(
        slide,
        6.8,
        4.0,
        (1.2, 1.4, 1.85, 1.6),
        [
            (rich("1e−6"), rich("658 s"), rich("821,082"), rich("27,204")),
            (rich("1e−5"), rich("429 s"), rich("559,662"), rich("18,949")),
            (rich("1e−4"), rich("490 s"), rich("610,850"), rich("20,912")),
        ],
        header=("rtol", "시간", "우변 호출", "njev"),
        size=13,
        row_h=0.33,
        highlight={1},
    )
    prose(
        slide,
        6.8,
        5.4,
        6.25,
        0.9,
        [
            (
                "w",
                "더 느슨하게 풀면 오히려 나빠진다. 비용을 정하는 것은 오차 판정이 아니라 뉴턴 "
                "수렴성이다.",
            ),
        ],
        size=13,
    )
    source(slide, "MIN_FACTOR = 0.2, MAX_FACTOR = 10, NEWTON_MAXITER = 4")
    _summary(
        slide,
        rich(
            "스텝 크기는 뉴턴 보정량 $d$ 로 잰 오차로 정해지지만, 실제 비용은 뉴턴이 "
            "얼마나 쉽게 수렴하느냐가 정한다."
        ),
    )


def slide_failure(prs, layout):
    slide = content_slide(
        prs,
        layout,
        "실패는 이렇게 연쇄한다",
        "적분기가 아니라 $f$ 가 원인이다 — 정지점에서 $f$ 자체가 이미 발산해 있다",
    )
    steps = [
        (
            "① 유막이 평형 창을 벗어나 닫힌다",
            "조각의 평형은 간극 3.6–6 µm 에만 있다. 10 µm 이상에서는 패드 모멘트를 0 으로 만드는 "
            "틸트가 없어 평행으로 앉고 복원력이 사라진다. 정지점에서 네 유막 전부가 0.05 µm 바닥에 "
            "있다 ($Λ = 0.09$).",
        ),
        (
            "② 자코비안의 크기 자체가 극단으로 간다",
            "$h^{−4}$ 와 6.804 제곱이 솟는다. 정지점의 자코비안은 성분 1.3e26 · 고유값 2.3e14 · "
            "조건수 3.7e26 의 비정규 행렬이라 실제 강성인지 차분 오차인지는 미판정이다.",
        ),
        (
            "③ 뉴턴이 rate ≥ 1 로 포기한다",
            "자코비안을 다시 만들고 재시도 → njev 가 2만 단위로 쌓인다.",
        ),
        (
            "④ 그래도 실패하면 $\\r{Δ}t ← 0.5 \\r{Δ}t$",
            "LU 재분해가 따라온다 → nlu 가 12만 단위로 쌓인다.",
        ),
        (
            "⑤ $\\r{Δ}t < 10 · \\r{spacing}(t)$ 이면 포기",
            '"Required step size is less than spacing between numbers."',
        ),
    ]
    y = 1.4
    for k, (head, body) in enumerate(steps):
        box_in(
            slide,
            0.3,
            y + 0.04,
            0.12,
            0.62,
            fill=DISCHARGE if k == 4 else HEADER,
            line=None,
            name="단계 표지",
        )
        prose(slide, 0.55, y, 12.5, 0.85, [("h", head), ("p", body)], size=13, name=f"단계 {k + 1}")
        y += 0.9 if k < 2 else 0.75
    panel(slide, 0.3, 5.85, 12.75, 0.62)
    prose(
        slide,
        0.5,
        5.92,
        12.4,
        0.55,
        [
            (
                "p",
                "측정: 우변 821,082회 중 비유한값 0회. 그러나 정지점의 $|f|$ 는 3.5e24 로 이미 "
                "발산해 "
                "있다 — $f$ 가 그 값을 돌려주는 한 적분기 교체로 풀 문제가 아니다.",
            ),
        ],
        size=13,
    )
    _summary(
        slide,
        rich(
            "정지는 유막이 평형 창을 벗어나 닫히는 데서 시작하고, 적분기는 그 결과를 "
            "스텝 축소로 따라가다 멈출 뿐이다."
        ),
    )


def build() -> Path:
    prs = Presentation(str(TEMPLATE))
    _drop_template_slides(prs)
    layout = next(lay for lay in prs.slide_layouts if lay.name == "Title Subtitle Content")
    title_slide(prs)
    slide_state(prs, layout)
    slide_mass(prs, layout)
    slide_bdf(prs, layout)
    slide_newton(prs, layout)
    slide_jacobian(prs, layout)
    slide_steps(prs, layout)
    slide_failure(prs, layout)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    try:
        prs.save(str(OUT))
        return OUT
    except PermissionError:
        alt = OUT.with_name(OUT.stem + "_new.pptx")
        prs.save(str(alt))
        return alt


def main() -> int:
    print(f"wrote {build()}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
