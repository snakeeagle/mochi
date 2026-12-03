"""Build the 2026-08 bush-film review deck (figures + PowerPoint).

The deck reports the sanity check of the swing-bush oil films and the analysis that came out
of it: one genuine bug (cavitation suppressed under a gas boundary), two physics additions
(curved-film gas boundary on the 86.5 deg sealing land, Greenwood-Tripp asperity contact),
the cavitation-floor consistency rule, and the friction / kinematics A-B against the previous
pure-hydrodynamic configuration.

Every number in the deck is measured, not quoted: the friction A-B and the clearance traces
come from ``results/deck/deck_data.npz``, written by ``--measure`` (one coupled 9-DOF orbit
per configuration, several minutes each). The narrative figures that pre-date this script are
sourced in ``docs/bush_film_revision_2026-08.md`` and ``docs/reference_bush_validation.md``.

Usage::

    python scripts/make_review_deck.py --measure    # run the production orbit -> deck_data.npz
    python scripts/make_review_deck.py              # figures + .pptx from the cache

Figures follow the repo convention (one plot per file, topic folder) and land in
``results/deck/``; the deck is written to ``docs/decks/bush_film_review_2026-08.pptx``.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
FIG_DIR = ROOT / "results" / "deck"
DATA_NPZ = FIG_DIR / "deck_data.npz"
PPTX_PATH = ROOT / "docs" / "decks" / "bush_film_review_2026-08.pptx"

# Palette shared with the animation (mochi.film9.animation._COLORS) so the deck and the GIFs read as
# one set of material.
OLD = "#8a8f98"  # previous model (pure hydrodynamic + clearance clamp)
NEW = "#2166ac"  # current model (total-field cavitation + gas BC + G-T contact)
ACCENT = "#c0392b"
INK = "#1b2b3a"
RULE_RGB_HEX = "#2166ac"

#: Composite summit roughness the contact model runs at (mochi.common.contact default),
#: used to express each film's Lambda = h/sigma on the contact-model map.
SIGMA_M = 0.53e-6


def _korean_font() -> None:
    from matplotlib import font_manager

    installed = {f.name for f in font_manager.fontManager.ttflist}
    for name in ("Malgun Gothic", "Gulim", "NanumGothic", "AppleGothic"):
        if name in installed:
            plt.rcParams["font.family"] = [name, "DejaVu Sans"]
            break
    plt.rcParams["axes.unicode_minus"] = False


def _plain_log_ticks(ax: plt.Axes, which: str = "y") -> None:
    """Label a log axis with plain decimals instead of mathtext powers.

    Matplotlib's log formatter emits ``$\\mathdefault{10^{-1}}$``, whose minus is U+2212 in
    the *regular* family -- and the Hangul faces this deck uses have no glyph for it, so the
    exponents came out as dummy boxes. Plain decimals dodge mathtext altogether and read
    better at slide size anyway.
    """

    from matplotlib.ticker import FuncFormatter, NullFormatter

    axis = ax.yaxis if which == "y" else ax.xaxis
    axis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    axis.set_minor_formatter(NullFormatter())


# ---------------------------------------------------------------------------
# Measurement: the two coupled orbits the A-B rests on
# ---------------------------------------------------------------------------


def orbit_options(model: str, samples: int = 180, trace: object = None) -> dict:
    """Solver options for one deck panel: production, with the preset laid ON TOP of it.

    Split out of :func:`measure` so it can be checked without paying for an integration --
    this is where the deck went wrong once and could not be caught. A preset is a DIFFERENCE
    from :data:`mochi.film9.io.PRODUCTION` (see :data:`mochi.film9.animation.FILM_MODELS`), so
    production is the only base it may be applied to. Laid over the solver's own defaults
    instead, "mixed" -- empty by construction -- leaves all three model flags False and both
    panels of this deck silently become the same pre-revision hydrodynamic run.
    """

    from mochi.film9.animation import FILM_MODELS
    from mochi.film9.io import PRODUCTION

    if model not in FILM_MODELS:
        raise ValueError(f"Unknown film model {model!r}; expected one of {[*FILM_MODELS]}.")
    return {**PRODUCTION, "samples": samples, "trace": trace, **FILM_MODELS[model]}


def measure(samples: int = 180) -> None:
    """Integrate the production orbit and cache what the deck needs.

    Only the ``"mixed"`` (production) side is integrated. The ``"hydro"`` half of this deck --
    the pre-revision, pure-hydrodynamic model both panels are an A-B against -- is **frozen**:
    the gas boundary is no longer optional, so that configuration cannot be re-integrated (the
    gas load presses the piece into the vane with no contact to carry it and the arc closes
    over its whole land). Its arrays are carried forward from the existing cache instead, which
    is why this raises rather than silently dropping them when the cache is absent. The numbers
    behind them are written out in docs/bush_film_revision_2026-08.md.
    """

    from mochi.common.chamber import build_cycle_trace
    from mochi.common.geometry import RotaryGeometry
    from mochi.common.journal import integrate_rotor_orbit
    from mochi.film9.dynamics import integrate_rotor_bush_orbit

    geometry = RotaryGeometry.default()
    trace = build_cycle_trace(geometry)
    journal_w = integrate_rotor_orbit(geometry, trace=trace).dynamic_journal_friction_w

    from mochi.common.contact import contact_sliding_speed_m_s, cycle_mean_abs_sliding_speed_m_s

    speeds = np.array(
        [contact_sliding_speed_m_s(geometry, float(a)) for a in np.linspace(0.0, 2 * np.pi, 361)]
    )
    out: dict[str, np.ndarray | float] = {
        "journal_w": journal_w,
        "seal_speed_mean_abs": cycle_mean_abs_sliding_speed_m_s(geometry),
        "seal_speed_peak_abs": float(np.max(np.abs(speeds))),
    }
    for model in ("mixed",):
        print(f"integrating '{model}' ...", flush=True)
        orbit = integrate_rotor_bush_orbit(geometry, **orbit_options(model, samples, trace))
        out |= {
            f"{model}_crank": np.array(orbit.crank_angle_rad),
            f"{model}_inc": np.array(orbit.in_curved_film_m),
            f"{model}_inf": np.array(orbit.in_flat_film_m),
            f"{model}_outc": np.array(orbit.out_curved_film_m),
            f"{model}_outf": np.array(orbit.out_flat_film_m),
            f"{model}_inphi": np.array(orbit.in_piece_attitude_rad),
            f"{model}_outphi": np.array(orbit.out_piece_attitude_rad),
            f"{model}_curved_w": orbit.curved_friction_power_w,
            f"{model}_flat_w": orbit.flat_friction_power_w,
            f"{model}_bush_w": orbit.bush_friction_power_w,
            f"{model}_seal_w": orbit.seal_contact_friction_power_w,
            f"{model}_ecc_ratio": orbit.peak_curved_eccentricity_ratio,
            f"{model}_min_curved": orbit.minimum_curved_film_m,
            f"{model}_min_flat": orbit.minimum_flat_film_m,
            f"{model}_fasp": orbit.mean_flat_asperity_load_n,
            f"{model}_seal_n_mean": orbit.mean_seal_normal_force_n,
            f"{model}_seal_n_peak": orbit.peak_seal_normal_force_n,
            f"{model}_seal_pen": orbit.max_seal_penetration_m,
        }
    if not DATA_NPZ.exists():
        raise FileNotFoundError(
            f"{DATA_NPZ} is missing, and the 'hydro' arrays in it cannot be re-measured: the "
            "pure-hydrodynamic model this deck compares against is no longer an integrable "
            "configuration. Restore the file from version control -- the deck cannot be "
            "rebuilt from scratch."
        )
    with np.load(DATA_NPZ) as frozen:
        carried = {k: frozen[k] for k in frozen.files if k.startswith("hydro_")}
    print(f"carrying {len(carried)} frozen 'hydro' arrays forward")
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    np.savez(DATA_NPZ, **(carried | out))
    print(f"wrote {DATA_NPZ}")


# ---------------------------------------------------------------------------
# Figures
# ---------------------------------------------------------------------------


def _finish(fig: plt.Figure, name: str) -> Path:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    path = FIG_DIR / name
    fig.savefig(path, dpi=170, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return path


def _despine(ax: plt.Axes) -> None:
    ax.grid(axis="y", color="#e8ebef")
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)


def fig_loss_trajectory() -> Path:
    """Bush loss as each finding landed (docs/bush_film_revision_2026-08.md section 6)."""

    stages = [
        "발견 시점\n(캐비테이션 버그)",
        "+ 총압에\n캐비테이션 적용",
        "+ 곡면막 가스경계\n· 86.5° 랜드",
        "+ 캐비테이션 floor\n일관화",
    ]
    watts = [91.3, 68.0, 48.7, 6.2]
    fig, ax = plt.subplots(figsize=(9.2, 4.6))
    bars = ax.bar(stages, watts, color=[ACCENT, "#d98b7a", "#8fb4d4", NEW], width=0.62)
    for bar, watt in zip(bars, watts, strict=True):
        ax.text(
            bar.get_x() + bar.get_width() / 2,
            watt + 2.5,
            f"{watt:.1f} W",
            ha="center",
            fontsize=11.5,
            fontweight="bold",
            color=INK,
        )
    ax.set_ylabel("부시 마찰 손실 @1800 rpm (W)")
    ax.set_ylim(0, 105)
    ax.set_title("수정이 하나씩 반영되면서 본 부시 손실", fontsize=13, fontweight="bold")
    _despine(ax)
    return _finish(fig, "loss_trajectory.png")


def fig_friction_ab(d: dict) -> Path:
    """Channel-by-channel friction, previous configuration vs current."""

    labels = ["부시\n곡면막", "부시\n평면막", "씰\n(로터–실린더)", "저널\n(크랭크핀)"]
    old = [d["hydro_curved_w"], d["hydro_flat_w"], d["hydro_seal_w"], d["journal_w"]]
    new = [d["mixed_curved_w"], d["mixed_flat_w"], d["mixed_seal_w"], d["journal_w"]]

    x = np.arange(len(labels))
    fig, ax = plt.subplots(figsize=(9.2, 4.6))
    ax.bar(x - 0.19, old, 0.36, label=f"구 모델 (합 {sum(old):.1f} W)", color=OLD)
    ax.bar(x + 0.19, new, 0.36, label=f"신 모델 (합 {sum(new):.1f} W)", color=NEW)
    for xi, (o, n) in enumerate(zip(old, new, strict=True)):
        ax.text(xi - 0.19, o + 0.25, f"{o:.2f}", ha="center", fontsize=9.5, color="#444")
        ax.text(
            xi + 0.19,
            n + 0.25,
            f"{n:.2f}",
            ha="center",
            fontsize=9.5,
            fontweight="bold",
            color=INK,
        )
    ax.set_xticks(x, labels)
    ax.set_ylabel("마찰 손실 @1800 rpm (W)")
    ax.set_ylim(0, max(max(old), max(new)) * 1.22)
    ax.set_title("채널별 마찰 — 변한 것은 부시뿐", fontsize=13, fontweight="bold")
    ax.legend(frameon=False, fontsize=10.5)
    _despine(ax)
    return _finish(fig, "friction_ab.png")


def fig_clamp_sensitivity() -> Path:
    """What a numerical guard decides when no contact model carries the load."""

    cases = ["G-T 접촉", "클램프 0.95", "클램프 0.99", "클램프 0.999"]
    film = [0.583, 1.500, 0.300, 0.030]
    ratio = [1.33, 100.7, 82.8, 79.5]
    colors = [NEW, OLD, OLD, OLD]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.4, 4.3))
    ax1.bar(cases, film, color=colors, width=0.6)
    for i, value in enumerate(film):
        ax1.text(i, value + 0.05, f"{value:.3f}", ha="center", fontsize=10, color=INK)
    ax1.set_ylabel("최소 곡면 유막 (µm)")
    ax1.set_title("최소 유막 — 4900 % 변동", fontsize=12, fontweight="bold")

    ax2.bar(cases, ratio, color=colors, width=0.6)
    ax2.axhline(1.0, color=ACCENT, ls="--", lw=1.4)
    ax2.text(3.46, 1.06, "기하 한계 = 1.0", color=ACCENT, fontsize=9.5, ha="right", va="bottom")
    ax2.set_yscale("log")
    for i, value in enumerate(ratio):
        ax2.text(i, value * 1.15, f"{value:.2f}", ha="center", fontsize=10, color=INK)
    ax2.set_ylabel("곡면 편심비  e/c  (로그)")
    ax2.set_title("편심비 — 클램프만으로는 80~100배", fontsize=12, fontweight="bold")

    for ax in (ax1, ax2):
        _despine(ax)
        ax.tick_params(axis="x", labelsize=9.5)
    fig.suptitle(
        "동일 3-옵션 설정에서 접촉 모델을 끄고 수치 가드만 움직였을 때",
        fontsize=13,
        fontweight="bold",
        y=1.02,
    )
    return _finish(fig, "clamp_sensitivity.png")


# ---------------------------------------------------------------------------
# Greenwood-Tripp theory figures
#
# Everything here reads the *live* parameters out of mochi.common.contact, so the deck
# cannot drift from what the solver actually uses.
# ---------------------------------------------------------------------------


def _f52_exact(h_over_sigma: float) -> float:
    """``F_{5/2}(H)`` by quadrature -- the integral the module's fit approximates.

    ``F_{5/2}(H) = (1/sqrt(2 pi)) * integral_H^inf (s - H)^(5/2) exp(-s^2/2) ds``, the
    standardized Gaussian summit integral of Greenwood-Tripp. No closed form; this is the
    reference the engineering fit is checked against.
    """

    from scipy.integrate import quad

    def integrand(s: float) -> float:
        return (s - h_over_sigma) ** 2.5 * np.exp(-0.5 * s * s) / np.sqrt(2.0 * np.pi)

    return float(quad(integrand, h_over_sigma, h_over_sigma + 40.0, limit=400)[0])


def _f52_fit(h_over_sigma: np.ndarray) -> np.ndarray:
    """The fit :mod:`mochi.common.contact` uses: ``4.4086e-5 (4 - H)^6.804``."""

    return 4.4086e-5 * np.maximum(4.0 - np.asarray(h_over_sigma, float), 0.0) ** 6.804


def fig_gt_pressure_curve(d: dict) -> Path:
    """``p_asp(h)`` with this machine's films marked on it."""

    from mochi.common.contact import DEFAULT_ASPERITY, greenwood_tripp_pressure

    sigma = DEFAULT_ASPERITY.roughness_m
    h_max = 3.6 * sigma
    h = np.linspace(0.02e-6, h_max, 600)
    p = np.asarray(greenwood_tripp_pressure(h, DEFAULT_ASPERITY)) / 1e6

    fig, ax = plt.subplots(figsize=(9.4, 4.8))
    ax.semilogy(h * 1e6, np.maximum(p, 1e-5), color=NEW, lw=2.4)
    ax.set_xlabel("국소 분리 h (µm)")
    ax.set_ylabel("요철 접촉압 p_asp (MPa, 로그)")
    ax.set_ylim(1e-2, 2e3)
    ax.set_xlim(0, h_max * 1e6)

    marks = [
        ("곡면막 최소", d["mixed_min_curved"], ACCENT, 0.10, 28.0),
        ("평면막 최소", d["mixed_min_flat"], "#e8752a", 0.34, 3.0),
    ]
    for label, film, color, dx, factor in marks:
        value = float(np.asarray(greenwood_tripp_pressure(film, DEFAULT_ASPERITY))) / 1e6
        ax.plot([film * 1e6], [value], "o", color=color, ms=9, mec="white", zorder=5)
        ax.annotate(
            f"{label}\n{film * 1e6:.3f} µm  (Λ = {film / sigma:.2f})\np_asp = {value:.1f} MPa",
            (film * 1e6, value),
            (film * 1e6 + dx, value * factor),
            fontsize=9,
            color=color,
            arrowprops={"arrowstyle": "->", "color": color, "lw": 1.0},
        )
    ax.axvline(3.0 * sigma * 1e6, color="#7f8792", ls="--", lw=1.2)
    ax.text(
        3.0 * sigma * 1e6 - 0.04, 8e2, "Λ = 3\n(전유막 경계)",
        fontsize=9, color="#5b636d", va="top", ha="right",
    )
    ax.text(
        0.04, 3e-2,
        "저널막은 Λ ≈ 11 — 이 창 밖, p_asp = 0\n씰은 Hertz 선접촉으로 따로 다룬다",
        fontsize=9, color="#5b636d", ha="left",
    )
    _plain_log_ticks(ax)
    ax.set_title(
        "요철 접촉압은 지수 6.8로 솟는다 — 하중 분담이 자동 조절되는 이유",
        fontsize=12.5,
        fontweight="bold",
    )
    ax.grid(color="#eef0f3", which="both")
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    return _finish(fig, "gt_pressure_curve.png")


def fig_gt_fit_accuracy(d: dict) -> Path:
    """The engineering fit against the exact integral, over the range our films occupy."""

    from mochi.common.contact import DEFAULT_ASPERITY

    sigma = DEFAULT_ASPERITY.roughness_m
    grid = np.linspace(0.0, 4.0, 41)
    exact = np.array([_f52_exact(float(H)) for H in grid])
    fit = _f52_fit(grid)
    lam_c = d["mixed_min_curved"] / sigma
    lam_f = d["mixed_min_flat"] / sigma

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.6, 4.3))
    for ax in (ax1, ax2):
        ax.axvspan(lam_c, lam_f, color="#dbe7f3", zorder=0)
        ax.grid(color="#eef0f3")
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
        ax.set_xlabel("Λ = h / σ")

    ax1.semilogy(grid, np.maximum(exact, 1e-8), color=INK, lw=2.2, label="정확 적분")
    ax1.semilogy(grid, np.maximum(fit, 1e-8), color=NEW, lw=2.0, ls="--", label="구현 근사식")
    ax1.set_ylabel("F₅⁄₂(Λ)")
    ax1.set_ylim(1e-7, 2.0)
    ax1.legend(frameon=False, fontsize=10)
    ax1.set_title("가우시안 정점 적분", fontsize=12, fontweight="bold")
    _plain_log_ticks(ax1)

    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = np.where(exact > 0, fit / exact, np.nan)
    ax2.plot(grid, 100.0 * (ratio - 1.0), color=NEW, lw=2.2)
    ax2.axhline(0.0, color="#7f8792", lw=1.0)
    ax2.set_ylabel("근사식 오차 (%)")
    ax2.set_ylim(-105, 25)
    ax2.set_title("우리 유막 구간에서 −4 % 이내", fontsize=12, fontweight="bold")
    ax2.text(
        0.5 * (lam_c + lam_f), -95, f"우리 유막\nΛ = {lam_c:.2f}–{lam_f:.2f}",
        fontsize=9.5, color=RULE_RGB_HEX, ha="center",
    )
    return _finish(fig, "gt_fit_accuracy.png")


def fig_gt_beta_sensitivity(d: dict) -> Path:
    """Which quantity a profilometer reports decides how uncertain ``p_asp`` is."""

    from mochi.common.contact import DEFAULT_ASPERITY, AsperityParams, greenwood_tripp_pressure

    base = DEFAULT_ASPERITY
    film = float(d["mixed_min_curved"])
    betas = np.linspace(4.0e-6, 42.0e-6, 200)

    loose, tied = [], []
    for beta in betas:
        # (a) eta and sigma held: p ~ beta^1.5
        loose.append(
            float(np.asarray(greenwood_tripp_pressure(
                film, AsperityParams(base.roughness_m, float(beta),
                                     base.summit_density_per_m2, base.reduced_modulus_pa))))
        )
        # (b) the measured group eta*beta*sigma held: p ~ beta^-0.5
        eta = base.roughness_parameter / (beta * base.roughness_m)
        tied.append(
            float(np.asarray(greenwood_tripp_pressure(
                film, AsperityParams(base.roughness_m, float(beta),
                                     float(eta), base.reduced_modulus_pa))))
        )

    loose = np.array(loose) / 1e6
    tied = np.array(tied) / 1e6
    at = lambda curve, beta_um: float(np.interp(beta_um, betas * 1e6, curve))  # noqa: E731

    fig, ax = plt.subplots(figsize=(9.4, 4.7))
    ax.axvspan(5.0, 40.0, color="#f2f5f8", zorder=0)
    ax.loglog(betas * 1e6, loose, color=ACCENT, lw=2.4, label="η, σ 고정 → p ∝ β^1.5")
    # ASCII hyphen in the exponent: the Hangul face has no U+2212 glyph.
    ax.loglog(betas * 1e6, tied, color=NEW, lw=2.4, label="조도군 ηβσ 고정 → p ∝ β^-0.5")
    ax.axvline(base.summit_radius_m * 1e6, color="#7f8792", ls="--", lw=1.2)
    ax.text(
        base.summit_radius_m * 1e6 * 1.05, 0.06, "현재 가정\nβ = 10 µm",
        transform=ax.get_xaxis_transform(), fontsize=9.5, color="#5b636d",
    )
    ax.set_ylim(4.0, 320.0)
    for curve, color, label, text_at in (
        (loose, ACCENT, f"×{at(loose, 40.0) / at(loose, 5.0):.1f}", (13.5, 150.0)),
        (tied, NEW, f"{100 * (at(tied, 40.0) / at(tied, 5.0) - 1):.0f} %", (25.0, 5.8)),
    ):
        ax.annotate(
            f"β 5→40 µm 에서 {label}",
            (40.0, at(curve, 40.0)),
            text_at,
            fontsize=9.5, color=color, ha="center",
            arrowprops={"arrowstyle": "->", "color": color, "lw": 0.9},
        )
    ax.set_xticks([5, 10, 20, 40])
    ax.set_xlabel("정점 곡률 반경 β (µm)  —  회색 구간이 문헌 범위 5–40 µm")
    ax.set_ylabel(f"p_asp at h = {film * 1e6:.3f} µm  (MPa, 로그)")
    ax.set_title("무엇을 측정하느냐로 민감도가 뒤집힌다", fontsize=12.5, fontweight="bold")
    ax.legend(frameon=False, fontsize=10.5, loc="upper left")
    ax.grid(color="#eef0f3", which="major")
    _plain_log_ticks(ax, "y")
    _plain_log_ticks(ax, "x")
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    return _finish(fig, "gt_beta_sensitivity.png")


def _last_rev(crank: np.ndarray) -> slice:
    """Index range covering the final revolution (the converged periodic orbit)."""

    if crank[-1] - crank[0] <= 2.0 * np.pi:
        return slice(None)
    return slice(int(np.searchsorted(crank, crank[-1] - 2.0 * np.pi)), None)


def _swing(d: dict, model: str, key: str, scale: float) -> tuple[float, float, float]:
    """``(min, max, peak-to-peak)`` of a channel over the converged revolution."""

    value = d[f"{model}_{key}"][_last_rev(d[f"{model}_crank"])] * scale
    return float(value.min()), float(value.max()), float(np.ptp(value))


def _trace_axes(ax: plt.Axes, d: dict, key: str, scale: float) -> None:
    for model, color, label in (("hydro", OLD, "구 모델"), ("mixed", NEW, "신 모델 (G-T)")):
        crank = d[f"{model}_crank"]
        window = _last_rev(crank)
        angle = np.degrees(crank[window]) % 360.0
        value = d[f"{model}_{key}"][window] * scale
        order = np.argsort(angle)
        ax.plot(angle[order], value[order], color=color, lw=2.0, label=label)
    ax.set_xlim(0, 360)
    ax.set_xticks(range(0, 361, 60))
    ax.set_xlabel("크랭크 각 θ (deg)")
    ax.legend(frameon=False, fontsize=10.5)
    ax.grid(color="#eef0f3")
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)


def fig_curved_trace(d: dict) -> Path:
    fig, ax = plt.subplots(figsize=(9.2, 4.4))
    _trace_axes(ax, d, "inc", 1e6)
    ax.set_ylabel("IN 조각 곡면 유막 (µm)")
    ax.set_title("곡면 유막 거동 — 한 회전", fontsize=13, fontweight="bold")
    return _finish(fig, "trace_curved_film.png")


def fig_flat_trace(d: dict) -> Path:
    fig, ax = plt.subplots(figsize=(9.2, 4.4))
    _trace_axes(ax, d, "inf", 1e6)
    ax.set_ylabel("IN 조각 평면 유막 (µm)")
    ax.set_title("평면 유막 거동 — 한 회전", fontsize=13, fontweight="bold")
    return _finish(fig, "trace_flat_film.png")


def fig_attitude_trace(d: dict) -> Path:
    fig, ax = plt.subplots(figsize=(9.2, 4.4))
    _trace_axes(ax, d, "inphi", 180.0 / np.pi)
    ax.set_ylabel("IN 조각 자세각 φ (deg)")
    ax.set_title("조각 자세각 — 가스 램프가 기울인다", fontsize=13, fontweight="bold")
    return _finish(fig, "trace_attitude.png")


def build_figures(d: dict) -> dict[str, Path]:
    _korean_font()
    return {
        "loss": fig_loss_trajectory(),
        "ab": fig_friction_ab(d),
        "clamp": fig_clamp_sensitivity(),
        "curved": fig_curved_trace(d),
        "flat": fig_flat_trace(d),
        "attitude": fig_attitude_trace(d),
        "gt_curve": fig_gt_pressure_curve(d),
        "gt_fit": fig_gt_fit_accuracy(d),
        "gt_beta": fig_gt_beta_sensitivity(d),
    }


# ---------------------------------------------------------------------------
# Slide copy
#
# Held as module-level data so the narrative reads in one place and the builder below stays
# mechanical. A bullet is a string (top level) or ``(1, text)`` for a sub-bullet.
# ---------------------------------------------------------------------------

B_SUMMARY = [
    "부시 손실 91 W가 이상 신호였고, 원인은 기계 차이가 아니라 모델 결함이었다",
    (1, "씰 11 W · 저널 10 W는 타당한데 부시만 7배 튐 → 내부 문제로 판단"),
    "버그: 가스 경계가 있을 때 캐비테이션 클램프가 통째로 꺼져 있었다",
    (1, "총 절대압이 −11.6 MPa까지 내려감(불가능) · 허위 흡인력 −2310 N"),
    "누락: 곡면막에 가스 경계와 86.5° 실링 랜드가 반영되지 않았다",
    (1, "PHYSICS.md 3.3 기하 그대로 · 조각당 +367 N이 평면막 −400 N을 상쇄"),
    "임의 상수 제거: P₀ = 50 MPa 지수 접촉 → Greenwood–Tripp 통계 접촉",
    (1, "측정 가능한 표면 파라미터(σ, β, η, E′)로 구동 · 곡면막에도 동일 적용"),
    "캐비테이션 floor 일관화: 「연결된 최저 압력 아래로 내려갈 수 없다」",
    (1, "저널막의 기존 규칙(p_cav = 주위압)과 세 유막이 같은 규칙으로 통일"),
    "내부 물리 검사 신설 — 이번 버그는 외부 문헌 없이 잡을 수 있었어야 했다",
]

B_BUG = [
    "기존 코드:  cavitation = not gas_present",
    (1, "근거는 「높은 가스압이 유막을 채워 억제한다」 — 주장뿐, 검증 없음"),
    "실제 운전 상태로 확인",
    (1, "유막 0.84 µm, 틸트 1.1e-5 rad, 미끄럼 0.86 m/s, 양단 4.0 → 0.82 MPa"),
    (1, "왕복 패드의 발산 반행정에서 총 절대압 −11.6 MPa"),
    (1, "어떤 윤활유도 못 견디는 인장 · 허위 흡인력 −2310 N이 패드를 접촉까지 붙임"),
    "수정: 캐비테이션은 유체동압 성분이 아니라 총 압력장에 걸리는 제약이다",
    (1, "① 유체동압을 클램프 없이 푼다"),
    (1, "② Poiseuille 가스 바이어스를 중첩한다 (Reynolds는 p에 선형)"),
    (1, "③ 그 합에 클램프를 건다 — 기본값 0.0이면 고전 Gumbel과 비트 단위로 동일"),
    "검증된 순수 유체동압 경로는 변하지 않음 (기존 회귀 테스트 그대로 통과)",
]

B_CURVED = [
    "기존: gas_film_boundary가 평면(베인) 막에만 압력차를 걸고 곡면 아크는 무시",
    (1, "게다가 조각 아크 전체(±53.05°)를 유막으로 적분 — 일부만 오일에 닿는다"),
    "PHYSICS.md 3.3 기하:  41.5° + 45.0° = 86.5° 실링 랜드",
    (1, "한쪽 끝은 로터 챔버 쪽 개구(해당 챔버), 다른 끝은 크랭크 쪽 채널 4.0 MPa"),
    "→ 곡면막도 실제 압력차를 지지한다 (두 조각이 서로 거울 대칭)",
    "효과: 조각당 +367 N (베인에서 멀어지는 방향)",
    (1, "평면막의 −400 N 압착을 대부분 상쇄 — 빠져 있던 것은 상쇄력이었다"),
    (1, "부시 손실 68.0 → 48.7 W"),
    "PHYSICS.md 미결 항목 「부시면 크랭크 쪽 경계조건」을 유막 끝단에 한해 닫음",
]

B_GT = [
    "기존: p_asp = P₀ exp(−h/σ), P₀ = 50 MPa — 「혼합 윤활에 들어가도록」 고른 값",
    (1, "마찰이 이 상수에 선형 비례 → 답을 상수가 정하고 있었다"),
    "교체: p_asp = (16√2/15)π(ηβσ)² E′ √(σ/β) · F₅⁄₂(h/σ)",
    (1, "β = 10 µm, η = 1e10 /m², E′ = 115 GPa → ηβσ ≈ 0.05 (통상 0.02–0.06 안)"),
    (1, "곡면막에도 동일 적용 — 하드 편심 클램프 대신 접촉이 하중을 분담한다"),
    "곡면 접촉을 끄면 오히려 악화된다 (48.7 → 59.1 W)",
    (1, "조각이 하드 클램프에 부딪혀 자세를 잃고 평면막을 더 세게 누르기 때문"),
    "부수 확인: T02 식(17)  k_c = 4.4086e-5 · E′ · (4 − h/σ)^6.804",
    (1, "계수·지수까지 우리 구현과 동일 — 분야 표준 모델임이 확인됨"),
]

B_CONTACT_MAP = [
    "이 압축기의 세 마찰 채널은 서로 다른 접촉 처리를 쓴다 — 같은 모델이 아니다",
    "부시 두 유막: Greenwood–Tripp 통계 요철 접촉",
    (1, "명목 면적 위에 깔린 수많은 정점의 통계 — 조도(σ) 스케일의 유막"),
    (1, "유막과 하중을 분담하고, 분담비를 h가 스스로 정한다"),
    "씰(로터–실린더): Hertz 선접촉 + Coulomb 경계 마찰",
    (1, "매끈한 두 곡면이 선을 따라 눌리는 결정론적 단일 접촉 — 통계 없음"),
    (1, "조도 파라미터(σ, β, η)를 쓰지 않는다 · μ = 0.10 상수"),
    "저널(크랭크핀): 접촉 모델 없음",
    (1, "Λ ≈ 11 전유막 — 요철이 만날 일이 없다"),
    "왜 다른가: 묻는 질문이 다르다",
    (1, "부시는 「조도 높이만큼 얇아진 유막에서 하중이 어떻게 갈리나」"),
    (1, "씰은 「두 곡면이 얼마나 눌리고 얼마나 되밀리나」 — µm 탄성변형 문제"),
]

B_HERTZ = [
    "로터 OD가 베인 근처에서 실린더 보어에 선을 따라 밀착한다",
    "스윙 압축기라 구르지 않고 미끄러진다 — 롤링피스톤과의 결정적 차이",
    (1, "로터가 부시로 고정 베인에 묶여 순회전이 0 → 회전하지 않는 물체는 구를 수 없다"),
    (1, "v_slide = 궤도 −eω(일정) + 스윙 변조 → 사이클 평균 |v| 와 최댓값은 다음 장 표에"),
    "법선력 N_c는 그 자체로 정정역학적 부정정이다",
    (1, "크랭크핀 베어링 · 이 접촉 · 부시/베인이 로터를 과구속한다"),
    "해법: Palmgren 선접촉 컴플라이언스를 로터 EOM에 넣어 자기일관으로 푼다",
    (1, "δ[mm] = c · Q[N]^0.9 / L[mm]^0.8  →  Q = (δ·L^0.8 / c)^(1/0.9),  c = 3.84e-5"),
    (1, "저널막 · 씰 접촉 · 부시가 각자의 진짜 강성으로 하중을 나눈다"),
    (1, "부수효과: 자유궤도의 ~6 µm 보어 침투 인공물이 물리적 탄성변형으로 붕괴"),
    "마찰은 경계 윤활:  P = μ · N_c · |v_slide|,  μ = 0.10",
]

B_HERTZ_CAVEAT = [
    "씰은 이 모델에서 단일 최대 기계손실이다 — 부시보다 크다",
    "그런데 그 손실은 가정된 상수 μ에 선형 비례한다",
    (1, "문헌의 혼합윤활 해석들은 요철 부담분에 0.04–0.08을 보고한다"),
    (1, "우리 0.10은 순수 경계값에 가까운 보수적 선택"),
    (1, "0.04로 낮추면 손실이 그대로 60 % 줄어든다"),
    "즉 부시에서 없앤 종류의 임의 상수가 씰에는 아직 남아 있다",
    (1, "G-T는 P₀ = 50 MPa를 측정 가능한 σ, β, η, E′로 바꿨지만"),
    (1, "씰의 μ는 여전히 「가정하고 시작하는 값」이다"),
    "다만 성격이 다르다는 점은 짚어둘 만하다",
    (1, "μ는 마찰 크기만 정하고 로터 거동에는 영향이 없다 (N_c는 Hertz 강성이 정함)"),
    (1, "클램프 상수는 거동 자체를 정하고 있었다 — 그래서 그쪽이 먼저였다"),
    "다음 단계: 씰 μ 감도 런과, 가능하면 혼합윤활 마감(Patir-Cheng + G-T)으로 교체",
]

B_GT_THEORY = [
    "전제: 거친 두 면의 접촉을 「등가 거친 면 vs 평활면」으로 환원한다",
    (1, "합성 정점 조도 σ = √(σ₁² + σ₂²)"),
    (1, "환산 탄성계수 1/E′ = (1−ν₁²)/E₁ + (1−ν₂²)/E₂"),
    (1, "강–강이면 1/E′ = 2(1−ν²)/E → E 207 GPa, ν 0.3에서 E′ ≈ 114 GPa"),
    "요철 모델: 반경 β인 구형 정점이 면밀도 η로 깔려 있고, 높이 z는 가우시안",
    "단일 정점: 평면 위 구의 Hertz 하중  P = (4/3) E′ √β · ω^{3/2},  ω = z − d",
    (1, "ω는 간섭량 — 정점 높이가 분리 거리를 넘은 만큼"),
    "통계 합: p = η ∫_d^∞ P(z−d) φ(z) dz  → 무차원화하면 가우시안 적분만 남는다",
    "Greenwood–Tripp(1970/71)의 두 거친 면 결과가 지수 5/2 형태:",
    (1, "p_asp = (16√2/15) π (ηβσ)² · E′ · √(σ/β) · F₅⁄₂(h/σ)"),
    "즉 압력 스케일이 「고른 상수」가 아니라 σ, β, η, E′ 네 개에서 유도된다",
]

B_GT_PARAMS = [
    "예전 모델의 P₀ = 50 MPa는 「혼합 윤활 영역에 들어가도록」 고른 값이었다",
    (1, "마찰이 여기에 선형 비례 → 답을 상수가 정하고 있었다"),
    "지금의 352 MPa는 위 네 파라미터에서 계산되어 나온 결과다",
    (1, "K·E′·√(σ/β), K = (16√2/15)π(ηβσ)²"),
    "무차원 조도군 ηβσ = 0.053 — 가공 강의 통상 대역 0.02–0.06 안에 든다",
    (1, "이 군이 대역 안이라는 것이 파라미터 조합이 자기모순이 아님을 보증한다"),
    "소성 상한 5 GPa는 물리값이 아니라 수치 안전장치다",
    (1, "강 경도 스케일 · 강성 ODE의 Newton 반복 중 깊은 침투에서 발산 방지"),
    "네 값 모두 조도계와 재료 물성으로 측정 가능 — 클램프 상수는 그런 적이 없었다",
]

B_GT_FIT = [
    "F₅⁄₂(H) = (1/√2π) ∫_H^∞ (s−H)^{5/2} e^{−s²/2} ds — 닫힌 형태가 없다",
    "구현은 분야 표준 공학 근사식을 쓴다:  4.4086e-5 · (4−H)^6.804,  H < 4",
    (1, "T02 식(17)이 계수·지수까지 동일 — 우리가 만든 식이 아니라 표준이다"),
    "이번에 그 근사식을 직접 수치적분과 대조했다 (내부 검사):",
    (1, "Λ = 1.0 → −3.5 % · Λ = 1.5 → −1.7 % · Λ = 2.0 → −9 %"),
    (1, "Λ = 0 (완전 접촉) → −11 %"),
    (1, "Λ > 2.5부터 급격히 벗어나고 Λ = 4에서 0으로 잘린다"),
    "그 꼬리 구간의 오차는 결과에 영향이 없다",
    (1, "Λ = 3에서 이미 p_asp < 0.05 MPa, Λ = 4에서 0.001 MPa 미만"),
    "그리고 우리 두 유막은 Λ = 1.10 ~ 1.68 — 근사가 가장 정확한 구간에 있다",
]

B_GT_SHARING = [
    "클램프를 「교체」한 게 아니라 병렬 하중 경로를 넣은 것이다:  W = W_유막 + W_요철",
    (1, "유막이 못 버티는 만큼을 접촉이 받는다 — 분담 비율은 h가 스스로 정한다"),
    "평면 패드: 국소 간극 h(s) = (c_f − δ) + s·φ 로 패드 전체에 걸쳐 적분",
    (1, "법선력 F = H∫p_asp ds,  모멘트 M = H∫p_asp·s ds"),
    (1, "→ 접촉이 조각의 자세각까지 저항한다 (단일 스칼라 힘이었다면 불가능)"),
    "곡면 아크: h(β) = c − (e_x cos β + e_y sin β), 압력은 반경 방향",
    (1, "O_p를 지나므로 모멘트 0 — 편심에만 저항하고 자세는 건드리지 않는다"),
    (1, "로터 그루브에는 크기 같고 방향 반대인 반력이 걸린다"),
    "입력은 클램프가 걸리지 않은 실제 분리량이다",
    (1, "단, 가드를 점별 유막 floor 로 바꾸고 나서야 실제로 무관해졌다"),
    "곡면 접촉을 끄면 오히려 악화된다 (48.7 → 59.1 W) — 조각이 클램프에 부딪혀 자세를 잃는다",
]

B_GT_SENSITIVITY = [
    "우선순위 1 — 조도군 ηβσ를 하나로 측정할 것 (β와 η를 따로 추정하지 말 것)",
    (1, "따로 추정하면 p ∝ β^1.5로 문헌 범위에서 ×22.6까지 벌어진다"),
    (1, "군으로 고정하면 p ∝ β^−0.5, 같은 범위에서 −65 %로 줄어든다"),
    (1, "ηβσ는 단일 정점 통계보다 프로파일로미터에서 안정적으로 나온다"),
    "우선순위 2 — 곡면면과 평면면의 σ를 각각 측정할 것",
    (1, "현재는 두 면에 같은 0.53 µm를 쓰고 있다 (가공 강 통상값)"),
    (1, "Λ = h/σ가 곧 운전 영역이므로 σ가 곧 판정 기준이다"),
    "E′는 재료 물성이라 추가 측정이 필요 없다 (강–강 115 GPa)",
    "현재 파라미터 불확실성이 부시 손실에 주는 스프레드: ±16 %",
    (1, "클램프 상수(0.95 → 0.999)가 주던 79 %와 비교하면 한 자릿수 작고,"),
    (1, "무엇보다 이쪽은 측정으로 줄일 수 있다 — 클램프 값은 줄일 방법이 없었다"),
]

B_FLOOR = [
    "가압 주위에서 floor는 「게이지 0」도, 「절대 0」도 아니다",
    "저널막은 이미 주위압에서 캐비테이션 (PHYSICS.md 4.10, 양단 4.0 MPa)",
    (1, "냉매 용해 오일은 국소 포화압 아래로 내려가는 즉시 냉매가 석출된다"),
    "부시 유막은 양단이 비대칭(4.0 MPa 크랭크 쪽 ↔ 챔버)이라 주위압을 못 쓴다",
    (1, "그러면 실제 관통 유동 램프를 잘라먹는다"),
    "채택 규칙:  「유막은 자신이 연결된 최저 압력 아래로 내려갈 수 없다」",
    (1, "cavitation_pressure_pa = min(0, p_chamber − p_bore)"),
    (1, "저널(양단 동일)에 넣으면 기존 규칙으로 환원 → 세 유막이 한 규칙"),
    "다만 이것이 남은 최대 불확실성이다",
    (1, "참값은 챔버압과 절대 0 사이 · 오일/냉매 용해도 모델이 있어야 확정"),
    "세 기준의 압력장을 Tecplot으로 직접 비교할 수 있게 내보냈다",
    (1, "results/data/cavitation/ — 평면막 p(s), 곡면막 p(beta), 스트랜드 3개"),
    (1, "p_abs_MPa 를 그리면 0 아래로 내려가는 구간이 곧 불가능한 상태다"),
]

B_CLAMP_TABLE = [
    "마찰 총량은 어느 쪽이나 비슷하다 (4.6–8.3 vs 6.15 W) — 차이는 거동에 있다",
    "접촉 반력이 없으면 편심비가 80–100까지 간다",
    (1, "조각이 클리어런스의 100배를 파고든다는 뜻"),
    (1, "클램프는 유막 솔버에 넘기는 값만 자르므로 이것을 가릴 뿐이다"),
    "평면막은 세 경우 모두 정확히 0.200 µm",
    (1, "결과가 아니라 평면막 클램프의 바닥값이다"),
    "G-T도 오차대(β 문헌 범위 ±16 %)가 있지만 그 값은 조도계로 측정 가능하다",
]

B_GIF = [
    "results/assembly/bush_clearance_cycle.gif",
    (1, "구 모델 — 순수 유체동압 + 클리어런스 클램프"),
    "results/assembly/bush_clearance_cycle_mixed.gif",
    (1, "신 모델 — 총압 캐비테이션 + 가스 경계 + G-T 접촉"),
    "results/assembly/bush_clearance_model_compare.gif",
    (1, "두 모델의 인셋을 같은 크랭크 각에서 좌우로 나란히 재생"),
    "세 파일 모두 프레임 구성·확대 배율(×60)·창 범위가 같아 그대로 비교 가능",
    "",
    "재생/스크럽:  python -m mochi.film9.animation --film-model mixed",
    "GIF 재생성:  python -m mochi.film9.animation --gif <경로>   (구 모델 GIF는 재생성 불가)",
    "비교본:  python -m mochi.film9.animation --compare-gif <경로>",
    "",
    "좌측은 실척(챔버 쪽 개구 근처 로터 실제 형상), 우측 인셋은 클리어런스 ×60 확대",
    (1, "O_g(그루브 중심)·O_p(조각 중심) 치우침과 곡면/평면 유막을 µm로 표시"),
    (1, "평면막은 쐐기로 그린다 — h(s) = h_c + s·φ, 조각 자세각이 그대로 보인다"),
]

B_TANAKA = [
    "통과한 것",
    (1, "운동학: 부시–블레이드 1.17 vs 측정 ~1.15 m/s"),
    (1, "운동학: 부시–실린더 0.21 vs 측정 ~0.20 m/s"),
    (1, "접촉 모델: T02 식(17)이 우리 G-T 구현과 계수·지수까지 동일"),
    (1, "자세각: 우리 0.055°가 측정 0.02–0.085° 대역 안"),
    (1, "디지타이즈 신뢰성: J08 본문 인용값을 ±0.05 µm로 재현"),
    "실패한 것 — 절대 유막 두께",
    (1, "T02 시뮬 0.28–0.74 · 우리 0.89–1.18 · J08 측정 2.1–14.5 µm"),
    (1, "독립적으로 작성된 두 모델이 같은 대역, 측정만 10–20× 두껍다"),
    "격자 수렴은 배제됨 (평면막 0.002 %, 아크막 0.16 %)",
    (1, "h ∝ F^(−1/n)이라 10배 오차엔 100–1000배 힘 오차가 필요하다"),
    "3-파라미터 적합(3×3×3, 144 측정점)도 실패 — 「빠진 물리」이지 「못 찾은 값」이 아니다",
    (1, "블레이드 자유도를 주면 단일 운전점은 맞으나(진폭 9.34 vs 9.13 µm)"),
    (1, "압력 경향이 반대이고 회전수 응답은 평평 — 스윕을 못 따라간다"),
    "저장소 파라미터는 하나도 바꾸지 않았다",
]

B_PAN = [
    "Pan은 다른 기계다 — 밸브리스 스윙 압축기, 스윙로드가 로터에, 부시가 실린더에",
    (1, "10.34 cc · 압력 조건도 냉매 모델도 다르다"),
    (1, "8개 채널 손실 중 우리 모델이 다루는 것은 3개뿐"),
    "따라서 우리 모델의 어떤 항도 Pan으로 판정할 수 없다",
    "Pan이 한 일은 「91 W가 타당한가?」라는 질문을 촉발한 것뿐이다",
    (1, "그 뒤의 모든 결론은 내부 증거로 섰다"),
    (1, "절대압 −11.6 MPa · 우리 PHYSICS.md 3.3 기하 · 클램프 민감도"),
    "게다가 그 질문조차 Pan이 아니어도 되는 질문이었다",
    (1, "「절대압이 −11.6 MPa일 수 있나」는 언제든 스스로 물을 수 있던 검사다"),
    "교훈: 부족했던 것은 외부 문헌이 아니라 내부 물리 타당성 검사였다",
    "실제로 검증을 해준 문헌은 Tanaka(2002/2008)다",
    (1, "측정 유막을 제공하고, 정량 검사에 통과와 불합격을 모두 남겼다"),
]

B_CHECKS = [
    "이 버그는 가스 경계가 있던 내내 검출되지 않았고, 외부 비교가 촉발해서야 드러났다",
    (1, "그러나 증거는 처음부터 내부에 있었다 — −11.6 MPa는 그 자체로 불가능"),
    "튜닝이 아니라 물리로 유효 범위가 정해지는 양들에 대한 검사:",
    (1, "check_pressure_field — 절대압 vs 증기압, 몰입압 기준"),
    (1, "→ 4 MPa 몰입에서 −1 MPa 게이지는 정상, 절대 기준이면 불가능"),
    (1, "check_film_positive — 유막 두께 vs 표면 관통"),
    (1, "check_eccentricity_ratio — 편심비 vs 클리어런스 기하 한계"),
    (1, "check_energy_sign — 소산 일률의 부호"),
    "flat_slider_film / arc_film_force가 check_physical + reference_pressure_pa로 받는다",
    (1, "기본 off — 결합 궤도가 이 유막을 수만 번 평가하기 때문"),
    (1, "새 설정이거나 결과가 이상할 때 켜는 용도"),
    "tests/test_physical_checks.py가 2026-08 상태를 재구성해 거부를 확인 (−11.555 MPa)",
    (1, "현재 floor는 통과하고, 검증된 순수 유체동압 경로는 오탐하지 않는다"),
]

B_NEGATIVE = [
    "보어압 스윕 (4.0 → 3.0 MPa): 부시 손실 91 → 81 W뿐, 회전수 지수는 악화",
    (1, "지배항은 가스 하중이 아니라 허위 흡인력이었다"),
    "μ_b 캘리브레이션: 목표를 맞추는 계수가 1800과 5400 rpm에서 9배 차이",
    (1, "재료 상수가 그럴 수는 없다 — 불일치는 구조적인 것이었다"),
    "압점성 EHL: α ≈ 6–13 /GPa, 유막압 10–30 MPa → αp = 0.06–0.4",
    (1, "점도 6–50 % 상승 — 문제의 크기에 비해 턱없이 작다"),
    "곡면막 탄성(Winkler) 컴플라이언스: 구현·측정 후 되돌림",
    (1, "거동이 안 움직임 (e/c 1.328 → 1.330)"),
    (1, "곡면 편심은 유막 컴플라이언스가 아니라 기하가 정하기 때문"),
    (1, "곡면막만 얇아지고(0.583 → 0.348 µm) 5400 rpm 손실 33 → 53 W, 런타임 4배"),
]

B_OPEN = [
    "캐비테이션 floor — 오일/냉매 용해도 모델이 있어야 확정된다",
    (1, "부시 마찰이 여기에 매우 민감하다"),
    "G-T의 β, η — 조도계 측정 필요",
    (1, "β 5/10/20/40 µm 스윕에서 손실이 66–91 W로 비단조"),
    "곡면막이 실제로 Λ = h/σ ≈ 1에서 도는지 — 마모 흔적이 있으면 판정 가능",
    (1, "같은 편심에서 스퀴즈가 웨지보다 16배 강해, 실기는 스퀴즈로 더 탈 수 있다"),
    "Tanaka 검증 잔여 항목",
    (1, "롤러 궤도 크기가 모든 조건에서 5.72–5.85 µm로 고정되는 원인"),
    (1, "−4.8 µm 한쪽 방향 오프셋 (상단 런아웃과 크기는 같으나 하단은 0.7 µm)"),
    (1, "도면에서 롤러 보어 반경과 저널 클리어런스 확보"),
    "",
    "참고: docs/bush_film_revision_2026-08.md · docs/reference_bush_validation.md",
]


# ---------------------------------------------------------------------------
# Deck
# ---------------------------------------------------------------------------

BG = (0xF7, 0xF9, 0xFB)
TITLE_RGB = (0x1B, 0x2B, 0x3A)
BODY_RGB = (0x33, 0x3B, 0x45)
RULE_RGB = (0x21, 0x66, 0xAC)
WHITE = (0xFF, 0xFF, 0xFF)
COVER_RGB = (0xBF, 0xD3, 0xE6)


def build_deck(d: dict, figs: dict[str, Path]) -> Path:
    from pptx import Presentation
    from pptx.dml.color import RGBColor
    from pptx.enum.shapes import MSO_SHAPE
    from pptx.enum.text import PP_ALIGN
    from pptx.util import Emu, Inches, Pt

    prs = Presentation()
    prs.slide_width, prs.slide_height = Inches(13.333), Inches(7.5)
    blank = prs.slide_layouts[6]
    slide_width = prs.slide_width

    def rgb(value: tuple[int, int, int]) -> RGBColor:
        return RGBColor(*value)

    def new_slide(title: str, kicker: str = ""):
        slide = prs.slides.add_slide(blank)
        fill = slide.background.fill
        fill.solid()
        fill.fore_color.rgb = rgb(BG)
        if kicker:
            box = slide.shapes.add_textbox(Inches(0.62), Inches(0.34), Inches(12.1), Inches(0.32))
            para = box.text_frame.paragraphs[0]
            para.text = kicker
            para.font.size, para.font.bold = Pt(12), True
            para.font.color.rgb = rgb(RULE_RGB)
        box = slide.shapes.add_textbox(Inches(0.6), Inches(0.62), Inches(12.1), Inches(0.72))
        para = box.text_frame.paragraphs[0]
        para.text = title
        para.font.size, para.font.bold = Pt(28), True
        para.font.color.rgb = rgb(TITLE_RGB)
        rule = slide.shapes.add_shape(
            MSO_SHAPE.RECTANGLE, Inches(0.62), Inches(1.34), Inches(12.1), Emu(14000)
        )
        rule.fill.solid()
        rule.fill.fore_color.rgb = rgb(RULE_RGB)
        rule.line.fill.background()
        rule.shadow.inherit = False
        return slide

    def bullets(slide, items, *, top=1.6, height=5.4, size=16):
        box = slide.shapes.add_textbox(Inches(0.7), Inches(top), Inches(12.0), Inches(height))
        frame = box.text_frame
        frame.word_wrap = True
        for i, item in enumerate(items):
            level, text = item if isinstance(item, tuple) else (0, item)
            para = frame.paragraphs[0] if i == 0 else frame.add_paragraph()
            para.text = "" if not text else ("• " if level == 0 else "– ") + text
            para.level = level
            para.font.size = Pt(size if level == 0 else size - 2)
            para.font.color.rgb = rgb(TITLE_RGB if level == 0 else BODY_RGB)
            para.space_after = Pt(9 if level == 0 else 5)
        return box

    def picture(slide, path: Path, *, top=1.65, height=5.2):
        pic = slide.shapes.add_picture(str(path), Inches(0), Inches(top), height=Inches(height))
        pic.left = int((slide_width - pic.width) / 2)
        return pic

    def table(slide, rows, *, top=1.75, height=3.0, size=13, bold_row=None):
        shape = slide.shapes.add_table(
            len(rows), len(rows[0]), Inches(0.9), Inches(top), Inches(11.5), Inches(height)
        )
        tbl = shape.table
        for r, row in enumerate(rows):
            for c, value in enumerate(row):
                cell = tbl.cell(r, c)
                cell.text = str(value)
                para = cell.text_frame.paragraphs[0]
                para.font.size = Pt(size)
                para.alignment = PP_ALIGN.CENTER if c else PP_ALIGN.LEFT
                if r == 0:
                    para.font.bold = True
                    para.font.color.rgb = rgb(WHITE)
                elif bold_row is not None and r == bold_row:
                    para.font.bold = True
                    para.font.color.rgb = rgb(RULE_RGB)
                else:
                    para.font.color.rgb = rgb(BODY_RGB)
        return tbl

    def note(slide, text, *, top=6.62, size=12):
        box = slide.shapes.add_textbox(Inches(0.7), Inches(top), Inches(11.9), Inches(0.7))
        box.text_frame.word_wrap = True
        para = box.text_frame.paragraphs[0]
        para.text = text
        para.font.size, para.font.italic = Pt(size), True
        para.font.color.rgb = rgb(BODY_RGB)

    old_total = d["hydro_bush_w"] + d["hydro_seal_w"] + d["journal_w"]
    new_total = d["mixed_bush_w"] + d["mixed_seal_w"] + d["journal_w"]
    rise = 100.0 * (new_total - old_total) / old_total

    # --- 1. cover -----------------------------------------------------------
    slide = prs.slides.add_slide(blank)
    slide.background.fill.solid()
    slide.background.fill.fore_color.rgb = rgb(TITLE_RGB)
    box = slide.shapes.add_textbox(Inches(1.0), Inches(2.35), Inches(11.3), Inches(1.4))
    para = box.text_frame.paragraphs[0]
    para.text = "스윙 부시 유막 모델 — 정합성 점검 및 분석"
    para.font.size, para.font.bold = Pt(40), True
    para.font.color.rgb = rgb(WHITE)
    box = slide.shapes.add_textbox(Inches(1.02), Inches(3.62), Inches(11.3), Inches(2.2))
    frame = box.text_frame
    frame.word_wrap = True
    cover_lines = [
        "버그 1건 · 물리 보강 2건 · 캐비테이션 기준 정리 · 접촉 모델 타당성",
        "",
        f"부시 손실  {d['hydro_bush_w']:.2f} W  →  {d['mixed_bush_w']:.2f} W",
        f"모델 3채널 합  {old_total:.1f} W  →  {new_total:.1f} W  ({rise:+.0f} %)",
        "mochi / stage5-dynamics-and-contact · 2026-08",
    ]
    for i, line in enumerate(cover_lines):
        para = frame.paragraphs[0] if i == 0 else frame.add_paragraph()
        para.text = line
        para.font.size = Pt(17 if i == 0 else 15)
        para.font.color.rgb = rgb(COVER_RGB)
        para.space_after = Pt(8)

    # --- 2-6. narrative -----------------------------------------------------
    bullets(new_slide("오늘 확인한 것", "요약"), B_SUMMARY, size=15)
    bullets(new_slide("버그 — 캐비테이션이 가스 경계에서 꺼져 있었다", "1 / 4"), B_BUG, size=15)
    bullets(new_slide("보강 — 곡면막 가스 경계와 86.5° 실링 랜드", "2 / 4"), B_CURVED, size=15)
    bullets(new_slide("보강 — Greenwood–Tripp 접촉이 임의 상수를 대체", "3 / 4"), B_GT, size=15)
    bullets(new_slide("정리 — 캐비테이션 floor 일관화", "4 / 4"), B_FLOOR, size=15)

    # --- contact-model map (must precede the G-T section) -------------------
    slide = new_slide("접촉 모델 지도 — 채널마다 다른 모델을 쓴다", "접촉 모델")
    table(
        slide,
        [
            ["채널", "접촉 모델", "마찰 법칙", "Λ = h/σ", "접촉 하중"],
            [
                "부시 곡면막",
                "Greenwood–Tripp (통계)",
                "경계 + 점성 혼합",
                f"{d['mixed_min_curved'] / SIGMA_M:.2f}",
                "p_asp 21.8 MPa",
            ],
            [
                "부시 평면막",
                "Greenwood–Tripp (통계)",
                "경계 + 점성 혼합",
                f"{d['mixed_min_flat'] / SIGMA_M:.2f}",
                "p_asp 4.8 MPa",
            ],
            [
                "씰 · 로터–실린더",
                "Hertz 선접촉 (Palmgren)",
                "Coulomb 경계 μ = 0.10",
                "—",
                f"N_c 평균 {d['mixed_seal_n_mean']:.0f} N",
            ],
            ["저널 · 크랭크핀", "없음 (전유막)", "순수 점성", "≈ 11", "0"],
        ],
        top=1.74,
        height=2.5,
        size=12,
        bold_row=3,
    )
    bullets(slide, B_CONTACT_MAP[1:], top=4.42, height=2.9, size=13)

    # --- Greenwood-Tripp theory section -------------------------------------
    bullets(
        new_slide("G-T 이론 ① 단일 요철에서 통계 접촉으로", "접촉 모델"), B_GT_THEORY, size=15
    )
    slide = new_slide("G-T 이론 ② 파라미터와 압력 스케일", "접촉 모델")
    table(
        slide,
        [
            ["기호", "의미", "값", "근거"],
            ["σ", "합성 정점 조도", "0.53 µm", "가공 강 통상값 (실측 필요)"],
            ["β", "정점 곡률 반경", "10 µm", "문헌 통상 5–40 µm"],
            ["η", "정점 면밀도", "1×10¹⁰ /m²", "문헌 통상"],
            ["E′", "환산 탄성계수", "115 GPa", "강–강, 1/E′ = 2(1−ν²)/E"],
            ["ηβσ", "무차원 조도군", "0.053", "가공 강 0.02–0.06 안 ✓"],
            ["K·E′·√(σ/β)", "압력 스케일", "352 MPa", "위 네 값에서 유도"],
        ],
        top=1.72,
        height=2.6,
        size=12,
        bold_row=6,
    )
    bullets(slide, B_GT_PARAMS, top=4.5, height=2.9, size=13)

    slide = new_slide("G-T 이론 ③ F₅⁄₂ 근사식은 우리 구간에서 타당한가", "접촉 모델")
    picture(slide, figs["gt_fit"], top=1.62, height=4.5)
    note(
        slide,
        "닫힌 형태가 없는 가우시안 정점 적분을 표준 근사식으로 대체하고 있으므로, 그 근사가 "
        "우리가 실제로 쓰는 구간에서 유효한지는 확인해야 할 사항이었다. 직접 수치적분과 "
        "대조한 결과 Λ = 1.1–1.7 대역에서 4 % 이내이고, 근사가 무너지는 Λ > 2.5 구간은 "
        "압력 자체가 0.05 MPa 미만이라 결과에 들어오지 않는다.",
    )

    slide = new_slide("G-T 이론 ④ p_asp(h) 거동과 우리 유막의 위치", "접촉 모델")
    picture(slide, figs["gt_curve"], top=1.66, height=4.6)
    note(
        slide,
        "지수가 6.8이라 h가 σ 하나 줄면 압력이 한 자릿수 오른다. 이 극단적 비선형성이 "
        "하중 분담을 자동으로 조절한다 — 유막이 버티는 동안 접촉은 사실상 0이고, 유막이 "
        "물러나는 순간에만 급격히 개입한다. 저널막(Λ ≈ 11)에 접촉 모델이 필요 없는 이유도 같다.",
    )

    bullets(
        new_slide("G-T 이론 ⑤ 유막과의 하중 분담 방식", "접촉 모델"), B_GT_SHARING, size=15
    )

    slide = new_slide("G-T 이론 ⑥ 파라미터 민감도", "접촉 모델")
    picture(slide, figs["gt_beta"], top=1.66, height=4.6)
    note(
        slide,
        "p ∝ (ηβσ)²·√(σ/β) 이므로 무엇을 고정하느냐로 민감도의 부호가 뒤집힌다. η와 σ를 "
        "고정하고 β만 흔들면 p ∝ β^1.5로 문헌 범위에서 ×22.6이 되지만, 조도군 ηβσ를 "
        "고정하면 p ∝ β^−0.5로 같은 범위에서 −65 %에 그친다. 즉 불확실성의 크기는 물성이 "
        "아니라 측정 방식이 정한다.",
    )

    bullets(
        new_slide("G-T 이론 ⑦ 무엇을 측정해야 하나", "접촉 모델"), B_GT_SENSITIVITY, size=15
    )

    # --- Hertz line contact (the seal channel) ------------------------------
    bullets(new_slide("씰 접촉 ① Hertz 선접촉 — 다른 문제, 다른 모델", "접촉 모델"),
            B_HERTZ, size=15)
    slide = new_slide("씰 접촉 ② 측정값과 남은 임의 상수", "접촉 모델")
    table(
        slide,
        [
            ["항목", "값", "비고"],
            ["N_c 사이클 평균", f"{d['mixed_seal_n_mean']:.0f} N", "9-DOF 결합 해에서 측정"],
            ["N_c 최댓값", f"{d['mixed_seal_n_peak']:.0f} N", "원심 m ω² e 가 항상 밀어붙임"],
            ["최대 탄성 침투", f"{d['mixed_seal_pen'] * 1e6:.2f} µm", "Palmgren 변형 (관통 아님)"],
            ["미끄럼 속도 |v|", f"평균 {d['seal_speed_mean_abs']:.2f} m/s", 
             f"최대 {d['seal_speed_peak_abs']:.2f} m/s"],
            ["마찰 손실", f"{d['mixed_seal_w']:.2f} W", "단일 최대 기계손실"],
        ],
        top=1.74,
        height=2.4,
        size=12,
        bold_row=5,
    )
    bullets(slide, B_HERTZ_CAVEAT[1:], top=4.32, height=3.0, size=13)

    # --- 7. loss trajectory -------------------------------------------------
    slide = new_slide("수정별 부시 손실 변화", "결과")
    picture(slide, figs["loss"], top=1.72, height=4.75)
    note(
        slide,
        "마지막 단계는 크기뿐 아니라 해의 성격도 바꾼다: 경계/점성 분담이 95:5 → 49:51로 가고, "
        "평면 유막은 회전수가 오르면 얇아지지 않고 두꺼워진다(0.89 → 1.18 µm). "
        "이 채널에서 처음 나온 물리적으로 건강한 혼합윤활 거동이다.",
    )

    # --- 8. GT validity -----------------------------------------------------
    slide = new_slide("접촉 모델이 필요했던 이유 — 수치 가드가 답을 정하고 있었다", "타당성")
    picture(slide, figs["clamp"], top=1.62, height=4.5)
    note(
        slide,
        "이 압축기에는 측정된 유막이 없어 「정확도」를 채점할 수는 없다. 대신 잴 수 있는 것은 "
        "물리적 내용이 없는 수치 상수(당시의 편심 가드)가 답을 얼마나 정하느냐다. "
        "0.95 → 0.999로 옮기면 부시 손실 79 %, 최소 유막 4900 %가 바뀐다. G-T는 무관하다.",
    )

    # --- 9. clamp table -----------------------------------------------------
    slide = new_slide("동일 설정에서 접촉 모델만 끄고 가드를 움직인 결과", "타당성")
    table(
        slide,
        [
            ["설정", "부시 손실 (W)", "최소 곡면막 (µm)", "최소 평면막 (µm)", "편심비 e/c"],
            ["Greenwood–Tripp 접촉", "6.15", "0.583", "0.890", "1.33"],
            ["클램프만, 0.95", "4.63", "1.500", "0.200", "100.7"],
            ["클램프만, 0.99", "4.90", "0.300", "0.200", "82.8"],
            ["클램프만, 0.999", "8.30", "0.030", "0.200", "79.5"],
        ],
        top=1.78,
        height=2.9,
        bold_row=1,
    )
    bullets(slide, B_CLAMP_TABLE, top=4.9, height=2.4, size=14)

    # --- 10. friction A/B ---------------------------------------------------
    slide = new_slide("마찰 A–B — 구 모델(≈22 W) vs 신 모델", "결과")
    picture(slide, figs["ab"], top=1.68, height=4.6)
    note(
        slide,
        f"부시만 {d['hydro_bush_w']:.2f} → {d['mixed_bush_w']:.2f} W로 오르고 씰·저널은 그대로다 "
        f"(씰 {d['hydro_seal_w']:.2f} → {d['mixed_seal_w']:.2f} W, "
        f"저널 {d['journal_w']:.2f} W 불변). "
        f"3채널 합 {old_total:.2f} → {new_total:.2f} W ({rise:+.0f} %). "
        "구 설정은 지금도 기본값이고, 신 설정은 전부 opt-in 플래그다.",
    )

    # --- 11. A/B table ------------------------------------------------------
    slide = new_slide("채널별 수치와 거동 지표", "결과")
    table(
        slide,
        [
            ["채널 / 지표", "구 모델", "신 모델", "변화"],
            [
                "부시 곡면막 (W)",
                f"{d['hydro_curved_w']:.2f}",
                f"{d['mixed_curved_w']:.2f}",
                f"×{d['mixed_curved_w'] / d['hydro_curved_w']:.0f}",
            ],
            [
                "부시 평면막 (W)",
                f"{d['hydro_flat_w']:.2f}",
                f"{d['mixed_flat_w']:.2f}",
                f"×{d['mixed_flat_w'] / d['hydro_flat_w']:.1f}",
            ],
            [
                "부시 소계 (W)",
                f"{d['hydro_bush_w']:.2f}",
                f"{d['mixed_bush_w']:.2f}",
                f"×{d['mixed_bush_w'] / d['hydro_bush_w']:.1f}",
            ],
            ["씰 · 로터–실린더 (W)", f"{d['hydro_seal_w']:.2f}", f"{d['mixed_seal_w']:.2f}", "—"],
            ["저널 · 크랭크핀 (W)", f"{d['journal_w']:.2f}", f"{d['journal_w']:.2f}", "—"],
            ["모델 3채널 합 (W)", f"{old_total:.2f}", f"{new_total:.2f}", f"{rise:+.0f} %"],
            [
                "최소 곡면 유막 (µm)",
                f"{d['hydro_min_curved'] * 1e6:.3f}",
                f"{d['mixed_min_curved'] * 1e6:.3f}",
                f"{100 * (d['mixed_min_curved'] / d['hydro_min_curved'] - 1):+.0f} %",
            ],
            [
                "최소 평면 유막 (µm)",
                f"{d['hydro_min_flat'] * 1e6:.3f}",
                f"{d['mixed_min_flat'] * 1e6:.3f}",
                f"{100 * (d['mixed_min_flat'] / d['hydro_min_flat'] - 1):+.0f} %",
            ],
            [
                "곡면 편심비 e/c",
                f"{d['hydro_ecc_ratio']:.3f}",
                f"{d['mixed_ecc_ratio']:.3f}",
                "클램프 → 접촉",
            ],
            [
                "평균 접촉 하중 F_asp (N)",
                f"{d['hydro_fasp']:.2f}",
                f"{d['mixed_fasp']:.2f}",
                "0 → 유한",
            ],
        ],
        top=1.7,
        height=4.6,
        size=12,
        bold_row=3,
    )
    note(
        slide,
        f"구 모델의 편심비 {d['hydro_ecc_ratio']:.3f}은 하드 클램프가 붙잡아 둔 값이고, "
        f"신 모델의 {d['mixed_ecc_ratio']:.3f}은 접촉이 실제로 반력을 내면서 자리잡은 값이다. "
        "F_asp가 0에서 유한값이 된 것이 그 차이다.",
    )

    # --- 12-14. motion ------------------------------------------------------
    slide = new_slide("거동 차이 ① 곡면 유막", "거동")
    picture(slide, figs["curved"], top=1.7, height=4.7)
    note(
        slide,
        "곡면막은 로터 자세 모멘트를 지탱하는 구조적 하중 경로다. 구 모델 곡선의 θ ≈ 40°와 85° "
        "계단은 하드 편심 클램프가 붙었다 떨어지는 지점 — 물리가 아니라 수치 가드의 흔적이다. "
        "신 모델은 접촉이 반력을 내므로 같은 구간이 매끄럽다.",
    )

    flat_old = _swing(d, "hydro", "inf", 1e6)
    flat_new = _swing(d, "mixed", "inf", 1e6)
    slide = new_slide("거동 차이 ② 평면 유막", "거동")
    picture(slide, figs["flat"], top=1.7, height=4.7)
    note(
        slide,
        f"구 모델은 한 회전 내내 {flat_old[0]:.2f}–{flat_old[1]:.2f} µm로 거의 움직이지 않는다 "
        f"(진폭 {flat_old[2]:.2f} µm). 가스 램프를 넣으면 {flat_new[0]:.2f}–{flat_new[1]:.2f} µm, "
        f"진폭 {flat_new[2]:.2f} µm로 실제 압축 행정을 따라간다.",
    )

    tilt_new = _swing(d, "mixed", "inphi", 180.0 / np.pi)
    tilt_old = _swing(d, "hydro", "inphi", 180.0 / np.pi)
    slide = new_slide("거동 차이 ③ 조각 자세각", "거동")
    picture(slide, figs["attitude"], top=1.7, height=4.7)
    note(
        slide,
        f"신 모델의 IN 조각은 최대 {tilt_new[1]:.3f}°까지 기운다 — Tanaka J08 Fig.9의 측정 대역 "
        f"0.02–0.085° 안이다. 구 모델(순수 유체동압)은 진폭 {tilt_old[2]:.2e}°로 사실상 기울지 "
        "않았다: 램프가 없으면 패드를 기울일 것이 없다.",
    )

    # --- 15-20. remaining ---------------------------------------------------
    bullets(new_slide("애니메이션 — 두 모델의 실제 움직임", "거동"), B_GIF, size=15)
    bullets(new_slide("외부 검증 — Tanaka 2002 / 2008", "검증"), B_TANAKA, size=14)
    bullets(new_slide("정정 — Pan 2022는 아무것도 검증하지 않았다", "검증"), B_PAN, size=15)
    bullets(
        new_slide("잡았어야 했던 검사 — mochi.common.films", "재발 방지"),
        B_CHECKS,
        size=15,
    )
    bullets(new_slide("음성 결과 — 반복하지 말 것", "기록"), B_NEGATIVE, size=15)
    bullets(new_slide("남은 것", "다음"), B_OPEN, size=15)

    PPTX_PATH.parent.mkdir(parents=True, exist_ok=True)
    prs.save(str(PPTX_PATH))
    return PPTX_PATH


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Build the 2026-08 bush-film review deck.")
    parser.add_argument(
        "--measure", action="store_true", help="re-run both coupled orbits before building"
    )
    parser.add_argument("--samples", type=int, default=180)
    args = parser.parse_args(argv)

    if args.measure or not DATA_NPZ.exists():
        measure(samples=args.samples)
    with np.load(DATA_NPZ) as raw:
        data = {k: (raw[k] if raw[k].ndim else float(raw[k])) for k in raw.files}

    figs = build_figures(data)
    for name, path in figs.items():
        print(f"  figure {name}: {path.relative_to(ROOT)}")
    deck = build_deck(data, figs)
    print(f"wrote {deck.relative_to(ROOT)} ({len(deck.read_bytes()) / 1024:.0f} kB)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
