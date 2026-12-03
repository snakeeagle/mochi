"""Oil-viscosity sensitivity of the 1800 rpm production orbit: tables, Tecplot data, figures.

Inputs are ``results/cache/viscosity_sweep/orbit_mu<m>.npz`` (``m`` in mPa s), each written by
``scripts/run_production_orbit.py`` with ``mochi.common.films.LUBRICANT_VISCOSITY_PA_S`` set to
``m``/1000. That one constant is the default viscosity of the bush films and of the crank-pin
journal film, so a run changes both; nothing else in the production orbit names a viscosity.

``PYTHONPATH=src python scripts/viscosity_sweep_report.py`` writes
``results/viscosity_sweep/summary.txt``, ``results/data/viscosity_sweep/{summary,cycle}.dat``
and one figure per file in ``results/viscosity_sweep/figs/``.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from mochi.film9.io import point_zone, write_dat  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
CACHE = ROOT / "results" / "cache" / "viscosity_sweep"
OUT = ROOT / "results" / "viscosity_sweep"
DATA = ROOT / "results" / "data" / "viscosity_sweep"
MUS = (3, 5, 10, 15)  # mPa s
# Hangul next to mathtext needs the Hangul font named on the text itself (as glare_location)
KR = "Malgun Gothic"
COLORS = {3: "#d62728", 5: "#ff7f0e", 10: "#1f77b4", 15: "#2ca02c"}

# (column, label, scale) for the per-run scalars
SCALARS = [
    ("bush_friction_power_w", "bush_loss_W", 1.0),
    ("flat_boundary_friction_power_w", "flat_boundary_W", 1.0),
    ("flat_viscous_friction_power_w", "flat_viscous_W", 1.0),
    ("curved_boundary_friction_power_w", "curved_boundary_W", 1.0),
    ("curved_couette_friction_power_w", "curved_couette_W", 1.0),
    ("curved_poiseuille_friction_power_w", "curved_poiseuille_W", 1.0),
    ("journal_friction_power_w", "journal_loss_W", 1.0),
    ("mean_flat_asperity_load_n", "flat_asperity_load_N", 1.0),
    ("minimum_flat_film_m", "min_flat_film_um", 1e6),
    ("minimum_curved_separation_m", "min_curved_separation_um", 1e6),
    ("peak_rotor_eccentricity_ratio", "peak_journal_ecc_ratio", 1.0),
    ("peak_curved_eccentricity_ratio", "peak_curved_ecc_ratio", 1.0),
]


def load() -> dict[int, dict[str, np.ndarray]]:
    runs = {}
    for m in MUS:
        with np.load(CACHE / f"orbit_mu{m}.npz") as z:
            runs[m] = {k: z[k] for k in z.files}
    return runs


def cycle_columns(r: dict[str, np.ndarray]) -> list[np.ndarray]:
    theta = np.degrees(r["crank_angle_rad"]) % 360.0
    order = np.argsort(theta)  # the last sample sits at 360 = 0: sort so the line does not wrap
    cols = [
        theta,
        r["in_flat_separation_m"] * 1e6,
        r["out_flat_separation_m"] * 1e6,
        r["in_curved_separation_m"] * 1e6,
        r["out_curved_separation_m"] * 1e6,
        r["in_piece_attitude_rad"] * 1e6,
        r["out_piece_attitude_rad"] * 1e6,
        r["rotor_attitude_deviation_rad"] * 1e3,
        np.hypot(r["eccentricity_x_m"], r["eccentricity_y_m"]) / float(r["journal_clearance_m"]),
    ]
    return [c[order] for c in cols]


def main() -> int:
    plt.rcParams["font.family"] = ["Times New Roman", "Malgun Gothic"]
    plt.rcParams["mathtext.fontset"] = "stix"
    plt.rcParams["axes.unicode_minus"] = False
    runs = load()
    mu = np.array(MUS, dtype=float)

    table = {lab: np.array([float(runs[m][k]) * s for m in MUS]) for k, lab, s in SCALARS}
    write_dat(
        DATA / "summary.dat",
        ["mu_mPas", *table],
        [point_zone("production orbit 1800 rpm, 4 rev", [mu, *table.values()])],
        title="Viscosity sensitivity: cycle scalars vs oil viscosity (bush films + journal)",
    )
    names = [
        "theta_deg",
        "h_f_s_um",
        "h_f_d_um",
        "h_c_s_min_um",
        "h_c_d_min_um",
        "phi_s_urad",
        "phi_d_urad",
        "dphi_r_mrad",
        "eps_j",
    ]
    write_dat(
        DATA / "cycle.dat",
        names,
        [point_zone(f"mu = {m} mPa s", cycle_columns(runs[m])) for m in MUS],
        title="Viscosity sensitivity: last revolution vs crank angle, one zone per viscosity",
    )

    OUT.mkdir(parents=True, exist_ok=True)
    lines = ["Viscosity sensitivity, production orbit 1800 rpm (bush films + journal share mu)", ""]
    lines.append(f"{'quantity':28s}" + "".join(f"{m:>11d}" for m in MUS) + "   (mPa s)")
    for lab, vals in table.items():
        lines.append(f"{lab:28s}" + "".join(f"{v:11.4g}" for v in vals))
    (OUT / "summary.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))

    figs = OUT / "figs"
    figs.mkdir(parents=True, exist_ok=True)

    def scalar_plot(name, series, ylabel):
        fig, ax = plt.subplots(figsize=(5.6, 4.0))
        for lab, key, style in series:
            ax.plot(mu, table[key], style, label=lab)
        ax.axvline(10, color="#999999", lw=0.8, ls=":")
        ax.set_xlabel(r"윤활유 점도 $\mu$ (mPa·s)", fontfamily=KR)
        ax.set_ylabel(ylabel, fontfamily=KR)
        ax.set_xticks(mu)
        ax.legend(loc="center left", bbox_to_anchor=(1.02, 0.5), frameon=False, prop={"family": KR})
        fig.savefig(figs / name, dpi=200, bbox_inches="tight")
        plt.close(fig)

    scalar_plot(
        "loss_vs_mu.png",
        [
            ("부시 전체", "bush_loss_W", "ko-"),
            ("평면 경계 마찰", "flat_boundary_W", "s--"),
            ("곡면 경계 마찰", "curved_boundary_W", "^--"),
            ("평면 점성", "flat_viscous_W", "v:"),
            ("곡면 Poiseuille", "curved_poiseuille_W", "d:"),
            ("크랭크핀 저널", "journal_loss_W", "x-."),
        ],
        r"마찰 손실 $\dot W$ (W)",
    )
    scalar_plot(
        "asperity_load_vs_mu.png",
        [("평면 평균 돌기 접촉 하중", "flat_asperity_load_N", "ko-")],
        "하중 (N)",
    )
    scalar_plot(
        "min_film_vs_mu.png",
        [
            (r"최소 평면 막 $h_f$", "min_flat_film_um", "o-"),
            (r"최소 곡면 간극 $h_c$", "min_curved_separation_um", "s-"),
        ],
        r"간극 ($\mu$m)",
    )

    cols = {m: cycle_columns(runs[m]) for m in MUS}
    for idx, fname, ylabel in (
        (1, "flat_film_s_cycle.png", r"흡입부 평면 간극 $h_{f}$ ($\mu$m), $B_S$"),
        (2, "flat_film_d_cycle.png", r"토출부 평면 간극 $h_{f}$ ($\mu$m), $B_D$"),
        (5, "attitude_s_cycle.png", r"흡입부 자세각 $\varphi_s$ ($\mu$rad)"),
        (6, "attitude_d_cycle.png", r"토출부 자세각 $\varphi_d$ ($\mu$rad)"),
        (8, "journal_ecc_cycle.png", r"저널 편심비 $\varepsilon_j$"),
    ):
        fig, ax = plt.subplots(figsize=(6.4, 3.8))
        for m in MUS:
            ax.plot(cols[m][0], cols[m][idx], color=COLORS[m], lw=1.2, label=f"$\\mu$ = {m} mPa·s")
        ax.set_xlabel(r"크랭크각 $\theta$ (°)", fontfamily=KR)
        ax.set_ylabel(ylabel, fontfamily=KR)
        ax.set_xlim(0, 360)
        ax.set_xticks(range(0, 361, 60))
        ax.legend(loc="center left", bbox_to_anchor=(1.02, 0.5), frameon=False, prop={"family": KR})
        fig.savefig(figs / fname, dpi=200, bbox_inches="tight")
        plt.close(fig)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
