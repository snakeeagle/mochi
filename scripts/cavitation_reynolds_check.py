"""Gumbel (production) vs Reynolds/Swift-Stieber cavitation on the frozen production orbit.

Every bush film state of one production revolution is captured through ``film_probe`` and
each film is re-solved three ways on the SAME grid and operator:

    A   production: hydrodynamic solve (p = 0 ends) + Poiseuille gas bias, then max(p, p_cav)
    A'  same discrete operator solved with the gas end pressures as Dirichlet data, then the
        same pointwise clamp -- Gumbel without the superposition detour (consistency check)
    B   the linear complementarity problem  p >= p_cav,  L p = b where p > p_cav  --
        solved by projected SOR (Christopherson), whose limit satisfies p = p_cav and
        dp/dx = 0 at every rupture boundary: the Reynolds (Swift-Stieber) condition.

B - A' is the boundary-condition effect; A' - A is the discretisation of the bias field and
must be negligible. The force difference is then turned into an UPPER bound on what the
piece would do over the next crank sample (2 deg = 185 us) if nothing resisted it
(free mass), and into a damped estimate using the measured squeeze damping.

Output::

    results/data/cavitation/reynolds_condition_check.dat   per frame, per film
    results/cavitation/reynolds_vs_gumbel_force.png         |dF| / |F| over the cycle
    results/cavitation/reynolds_vs_gumbel_field_<film>.png   worst frame, both fields

Usage::

    python scripts/cavitation_reynolds_check.py [--samples 180]
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from mochi.common.chamber import build_cycle_trace  # noqa: E402
from mochi.common.geometry import RotaryGeometry  # noqa: E402
from mochi.common.rigid_body import BUSH_PIECE_MASS_KG
from mochi.film9.dynamics import (
    _curved_film_on_piece,
    _flat_film_on_piece,
    integrate_rotor_bush_orbit,
)
from mochi.film9.io import (  # noqa: E402
    PRODUCTION,
    physics_fingerprint,
    point_zone,
    write_dat,
)

DAT_DIR = ROOT / "results" / "data" / "cavitation"
FIG_DIR = ROOT / "results" / "cavitation"
VISCOSITY = 0.010

#: Measured cycle-median squeeze damping of the curved film on each piece, N per (mm/s),
#: docs/bush_contact_necessity_2026-09.md section 3.4 -- the realistic restraint.
SQUEEZE_DAMPING_N_PER_MM_S = {"in": 577.0, "out": 6.5}


def face_coefficients(film: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    faces = (0.5 * (film[:-1] + film[1:])) ** 3
    return faces[:-1], faces[1:]


def solve_dirichlet(film, source, step, p_start, p_end):
    from scipy.linalg import solve_banded

    n = film.size
    lower, upper = face_coefficients(film)
    ab = np.zeros((3, n - 2))
    ab[0, 1:] = upper[:-1]
    ab[1, :] = -(lower + upper)
    ab[2, :-1] = lower[1:]
    rhs = step * step * source[1:-1]
    rhs[0] -= lower[0] * p_start
    rhs[-1] -= upper[-1] * p_end
    p = np.empty(n)
    p[0], p[-1] = p_start, p_end
    p[1:-1] = solve_banded((1, 1), ab, rhs)
    return p


def solve_reynolds_condition(
    film, source, step, p_start, p_end, p_cav, *, omega=1.6, tol=1.0e-9, max_sweeps=20000
):
    n = film.size
    lower, upper = face_coefficients(film)
    diag = lower + upper
    rhs = step * step * source[1:-1]
    p = np.maximum(solve_dirichlet(film, source, step, p_start, p_end), p_cav)
    p[0], p[-1] = max(p_start, p_cav), max(p_end, p_cav)
    scale = max(abs(p_start), abs(p_end), float(np.abs(p).max()), 1.0)
    interior = np.arange(1, n - 1)
    colours = (interior[interior % 2 == 1], interior[interior % 2 == 0])
    for sweep in range(max_sweeps):
        p_old = p.copy()
        for idx in colours:
            j = idx - 1
            gs = (lower[j] * p[idx - 1] + upper[j] * p[idx + 1] - rhs[j]) / diag[j]
            p[idx] = np.maximum(p_cav, p[idx] + omega * (gs - p[idx]))
        if np.abs(p - p_old).max() <= tol * scale:
            return p, sweep + 1
    raise RuntimeError("projected SOR did not converge")


def curved_forces(p, beta, radius, height):
    d = beta[1] - beta[0]
    return (
        -radius * height * float(np.trapezoid(p * np.cos(beta), dx=d)),
        -radius * height * float(np.trapezoid(p * np.sin(beta), dx=d)),
    )


def flat_forces(p, s, height):
    d = s[1] - s[0]
    return height * float(np.trapezoid(p, dx=d)), height * float(np.trapezoid(p * s, dx=d))


def collect(samples):
    geometry = RotaryGeometry.default()
    records: list[dict] = []
    integrate_rotor_bush_orbit(
        geometry,
        trace=build_cycle_trace(geometry),
        film_probe=records.append,
        **{**PRODUCTION, "samples": samples},
    )
    return records


def analyse_curved(st):
    arc = _curved_film_on_piece(
        st["ecc_x"],
        st["ecc_y"],
        st["ecc_dot_x"],
        st["ecc_dot_y"],
        st["entrainment"],
        st["beta_start"],
        st["beta_end"],
        st["radius"],
        st["height"],
        st["gap"],
        st["n_beta"],
        shear_speed=st["shear_speed"],
        pressure_start_pa=st["pressure_start_pa"],
        pressure_end_pa=st["pressure_end_pa"],
        cavitation_pressure_pa=st["cavitation_pressure_pa"],
        return_field=True,
    )
    beta, film, p_a = arc.beta_rad, arc.film_m, arc.pressure_pa
    cos_b, sin_b = np.cos(beta), np.sin(beta)
    source = (
        12.0
        * VISCOSITY
        * st["radius"] ** 2
        * (
            st["entrainment"] * (st["ecc_x"] * sin_b - st["ecc_y"] * cos_b)
            - (st["ecc_dot_x"] * cos_b + st["ecc_dot_y"] * sin_b)
        )
    )
    step = beta[1] - beta[0]
    p_a2 = np.maximum(
        solve_dirichlet(film, source, step, st["pressure_start_pa"], st["pressure_end_pa"]),
        st["cavitation_pressure_pa"],
    )
    p_b, sweeps = solve_reynolds_condition(
        film,
        source,
        step,
        st["pressure_start_pa"],
        st["pressure_end_pa"],
        st["cavitation_pressure_pa"],
    )
    fa = curved_forces(p_a, beta, st["radius"], st["height"])
    fa2 = curved_forces(p_a2, beta, st["radius"], st["height"])
    fb = curved_forces(p_b, beta, st["radius"], st["height"])
    clamped = int(np.sum(p_a <= st["cavitation_pressure_pa"] + 1.0e-9))
    return {
        "x": beta,
        "p_a": p_a,
        "p_a2": p_a2,
        "p_b": p_b,
        "f_a": fa,
        "f_a2": fa2,
        "f_b": fb,
        "clamped": clamped,
        "sweeps": sweeps,
    }


def analyse_flat(st):
    slider = _flat_film_on_piece(
        st["approach"],
        st["tilt"],
        st["approach_rate"],
        st["tilt_rate"],
        st["slide_speed"],
        st["length"],
        st["height"],
        st["clearance"],
        st["n_s"],
        pressure_start_pa=st["pressure_start_pa"],
        pressure_end_pa=st["pressure_end_pa"],
        cavitation_pressure_pa=st["cavitation_pressure_pa"],
        return_field=True,
        pad_centre=st.get("pad_centre", 0.0),  # records before 2026-12-03: none (pad-local s)
    )
    s, film, p_a = slider.position_m, slider.film_m, slider.pressure_pa
    source = (
        12.0
        * VISCOSITY
        * (0.5 * st["slide_speed"] * st["tilt"] - st["approach_rate"] + s * st["tilt_rate"])
    )
    step = s[1] - s[0]
    p_a2 = np.maximum(
        solve_dirichlet(film, source, step, st["pressure_start_pa"], st["pressure_end_pa"]),
        st["cavitation_pressure_pa"],
    )
    p_b, sweeps = solve_reynolds_condition(
        film,
        source,
        step,
        st["pressure_start_pa"],
        st["pressure_end_pa"],
        st["cavitation_pressure_pa"],
    )
    fa = flat_forces(p_a, s, st["height"])
    fa2 = flat_forces(p_a2, s, st["height"])
    fb = flat_forces(p_b, s, st["height"])
    clamped = int(np.sum(p_a <= st["cavitation_pressure_pa"] + 1.0e-9))
    return {
        "x": s,
        "p_a": p_a,
        "p_a2": p_a2,
        "p_b": p_b,
        "f_a": fa,
        "f_a2": fa2,
        "f_b": fb,
        "clamped": clamped,
        "sweeps": sweeps,
    }


def main(argv=None):
    parser = argparse.ArgumentParser()
    parser.add_argument("--samples", type=int, default=180)
    args = parser.parse_args(argv)
    print(f"physics {physics_fingerprint()}; integrating ({args.samples} samples) ...", flush=True)
    records = collect(args.samples)
    dt = 1.0 / (30.0 * args.samples)
    m_p = BUSH_PIECE_MASS_KG

    rows = {}
    worst = {}
    for kind in ("curved", "flat"):
        for name, side in (("in", 1.0), ("out", -1.0)):
            key = f"{kind}_{name}"
            mine = sorted(
                (r for r in records if r["side"] == side),
                key=lambda r: float(np.degrees(r["theta_rad"]) % 360.0),
            )
            seen = set()
            table = []
            for r in mine:
                theta = float(np.degrees(r["theta_rad"]) % 360.0)
                stamp = f"{theta:.9g}"
                if stamp in seen:
                    continue
                seen.add(stamp)
                res = analyse_curved(r[kind]) if kind == "curved" else analyse_flat(r[kind])
                fa, fa2, fb = (np.array(v) for v in (res["f_a"], res["f_a2"], res["f_b"]))
                d_bc = fb - fa2
                d_disc = fa2 - fa
                mag = float(np.hypot(*fa)) if kind == "curved" else abs(fa[0])
                dmag = float(np.hypot(*d_bc)) if kind == "curved" else abs(d_bc[0])
                table.append(
                    (
                        theta,
                        mag,
                        dmag,
                        float(np.hypot(*d_disc)) if kind == "curved" else abs(d_disc[0]),
                        res["clamped"],
                        res["sweeps"],
                    )
                )
                if key not in worst or dmag > worst[key][0]:
                    worst[key] = (dmag, theta, res)
            rows[key] = np.array(table)

    print(
        "\nper film: frames with clamp, |dF_bc| (Reynolds - Gumbel) and |dF_disc| (bias check) [N]"
    )
    header = (
        "  film          clamp   |F| med   |dF_bc| max   med(clamped)   "
        "|dF_bc|/|F| max   |dF_disc| max"
    )
    print(header)
    summary = {}
    for key, t in rows.items():
        clamped = t[:, 4] > 0
        f_med = np.median(t[:, 1])
        d_max = t[:, 2].max()
        d_med_c = np.median(t[clamped, 2]) if clamped.any() else 0.0
        rel = (t[:, 2] / np.maximum(t[:, 1], 1e-9)).max()
        summary[key] = (d_max, d_med_c)
        print(
            f"  {key:12s} {clamped.sum():3d}/{t.shape[0]}  {f_med:8.1f}  {d_max:12.2f}  "
            f"{d_med_c:13.2f}  {100 * rel:14.2f} %  {t[:, 3].max():12.2e}"
        )

    print(
        f"\nupper bound on the piece response over ONE crank sample (dt = {dt * 1e6:.0f} us), "
        f"m_p = {m_p * 1e3:.2f} g"
    )
    print(
        "  film          |dF| max    free mass: dv [mm/s]   dx [um]   | "
        "damped: dx = dF/c*dt [um]   sustained dx = dF/k [um]"
    )
    stiffness = {"in": 102.0, "out": 1.8}
    for key, (d_max, _) in summary.items():
        name = key.split("_")[1]
        dv = d_max / m_p * dt
        dx_free = 0.5 * d_max / m_p * dt * dt
        dx_damped = d_max / SQUEEZE_DAMPING_N_PER_MM_S[name] * dt * 1e3
        dx_k = d_max / stiffness[name]
        print(
            f"  {key:12s} {d_max:8.2f}  {dv * 1e3:18.3f}  {dx_free * 1e6:8.3f}   | "
            f"{dx_damped:21.4f}   {dx_k:18.3f}"
        )

    DAT_DIR.mkdir(parents=True, exist_ok=True)
    zones = []
    for key, t in rows.items():
        zones.append(point_zone(key, [t[:, k] for k in range(6)]))
    write_dat(
        DAT_DIR / "reynolds_condition_check.dat",
        [
            "theta_deg",
            "F_gumbel_n",
            "dF_reynolds_minus_gumbel_n",
            "dF_bias_discretisation_n",
            "clamped_nodes",
            "sor_sweeps",
        ],
        zones,
        title="Bush films: Reynolds/Swift-Stieber vs Gumbel cavitation, frozen production orbit",
    )

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    from mochi.film9.animation import _set_korean_font

    _set_korean_font()
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    fig, ax = plt.subplots(figsize=(8.6, 5.0), dpi=130)
    colours = {
        "curved_in": "#2166ac",
        "curved_out": "#e8752a",
        "flat_in": "#5aae61",
        "flat_out": "#7b3294",
    }
    labels = {
        "curved_in": "IN 곡면",
        "curved_out": "OUT 곡면",
        "flat_in": "IN 평면",
        "flat_out": "OUT 평면",
    }
    for key, t in rows.items():
        ax.plot(t[:, 0], t[:, 2], color=colours[key], lw=1.5, label=labels[key])
    ax.set_xlim(0, 360)
    ax.set_xticks(range(0, 361, 60))
    ax.set_xlabel("크랭크각 θ (deg)")
    ax.set_ylabel("|F_Reynolds − F_Gumbel| (N)")
    ax.set_title(
        "캐비테이션 경계조건이 유막 힘에 주는 차이 (상태 고정, 생산 궤도)",
        fontsize=11,
        fontweight="bold",
    )
    ax.grid(True, color="#eef0f3")
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.06), ncol=4, fontsize=9, framealpha=0.9)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "reynolds_vs_gumbel_force.png")
    plt.close(fig)

    for key, (dmag, theta, res) in worst.items():
        fig, ax = plt.subplots(figsize=(8.6, 5.0), dpi=130)
        x = np.degrees(res["x"]) if key.startswith("curved") else res["x"] * 1e3
        ax.plot(x, res["p_a"] / 1e6, color="#e8752a", lw=1.8, label="A 생산 (Gumbel, 자르기)")
        ax.plot(
            x,
            res["p_b"] / 1e6,
            "--",
            color="#2166ac",
            lw=1.8,
            label="B Reynolds/Swift–Stieber (투영 SOR)",
        )
        ax.set_xlabel("β (deg, 월드)" if key.startswith("curved") else "s (mm)")
        ax.set_ylabel("절대 압력 (MPa)")
        ax.set_title(
            f"{labels[key]} — 최악 프레임 θ = {theta:.0f}°, |ΔF| = {dmag:.1f} N",
            fontsize=11,
            fontweight="bold",
        )
        ax.grid(True, color="#eef0f3")
        ax.legend(
            loc="lower center", bbox_to_anchor=(0.5, 1.06), ncol=2, fontsize=9, framealpha=0.9
        )
        fig.tight_layout()
        fig.savefig(FIG_DIR / f"reynolds_vs_gumbel_field_{key}.png")
        plt.close(fig)
    print(f"\nwrote {DAT_DIR / 'reynolds_condition_check.dat'} and figures in {FIG_DIR}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
