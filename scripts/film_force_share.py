"""How much of each body's load the oil films carry, crank angle by crank angle (유막 9 자유도).

    PYTHONPATH=src python scripts/film_force_share.py [--hz 60]

One production orbit (``mochi.film9.io.PRODUCTION`` flags) at the chamber constants in
``--condition``: ``chamber`` = the constants in ``mochi.common.chamber`` (suction 6.3, discharge
15.2, crank-side pressure 16.0 kgf/cm^2A, n 1.10); ``seer_a`` / ``pc2`` = the operating conditions
of
``scripts/run_clearance_study.py`` (the ones the G-T studies use; gauge readings + 1 atm). Over the
last revolution every force and moment term on the three bodies is recorded exactly as the
equations of motion sum it:

* bush piece (IN = suction, OUT = discharge), about its arc centre O_p:
  curved film (rotor-groove side) pressure and shear, flat film (vane side) pressure and shear,
  curved / flat asperity contact (Greenwood-Tripp), curved / flat boundary friction, gas;
* roller (rotor), about the bore centre O_b:
  crank-pin journal film pressure force and its shear torque, the groove's curved-film reaction
  split the same way (pressure, shear, asperity, boundary), gas, seal contact, CM inertia term.

Nothing in the model is changed: the piece terms come from ``film_probe`` plus spies on the
film helpers of ``mochi.film9.dynamics`` (same objects, return values only recorded), the rotor
terms from ``RotorBushOrbit.sample_channels``. Share of the films = sum of film term magnitudes
over the sum of all term magnitudes on that body at that crank angle.

Outputs -> results/film_force_share/<hz>hz/ : figures (one plot each), .dat, summary.json, README.md
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from dataclasses import replace
from math import cos, sin
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import mochi.film9.dynamics as dyn  # noqa: E402
from mochi.common.chamber import (  # noqa: E402
    DISCHARGE_PORT_PRESSURE_PA,
    RECESS_PRESSURE_PA,
    SUCTION_PORT_PRESSURE_PA,
    build_cycle_trace,
)
from mochi.common.geometry import RotaryGeometry  # noqa: E402
from mochi.film9.io import PRODUCTION, physics_fingerprint, point_zone, write_dat  # noqa: E402
from mochi.gt7.bush_contact6 import linear_flat_gas, linear_land_gas  # noqa: E402

KGF = 98066.5
KR = "Malgun Gothic"


class Spy:
    """Records the last return value of the film helpers the piece loop calls."""

    def __init__(self) -> None:
        self.arc = None
        self.slider = None
        self.tangential_args = None
        self.gas_moment = 0.0
        self.rigid: list[tuple] = []
        self.last_rigid = None
        self._orig = {}

    def install(self) -> None:
        for name in (
            "_curved_film_on_piece",
            "_flat_film_on_piece",
            "_flat_tangential_on_piece",
            "uniform_pressure_segment",
            "rigid_body_accelerations",
        ):
            self._orig[name] = getattr(dyn, name)
        o = self._orig

        def curved(*a, **k):
            self.arc = o["_curved_film_on_piece"](*a, **k)
            self.gas_moment = 0.0
            return self.arc

        def flat(*a, **k):
            self.slider = o["_flat_film_on_piece"](*a, **k)
            return self.slider

        def tangential(*a, **k):
            self.tangential_args = a
            return o["_flat_tangential_on_piece"](*a, **k)

        def segment(*a, **k):
            out = o["uniform_pressure_segment"](*a, **k)
            self.gas_moment += out[2]
            return out

        def rigid(*a, **k):
            out = o["rigid_body_accelerations"](*a, **k)
            self.last_rigid = (a, out)  # the piece's own call precedes its probe
            return out

        dyn._curved_film_on_piece = curved
        dyn._flat_film_on_piece = flat
        dyn._flat_tangential_on_piece = tangential
        dyn.uniform_pressure_segment = segment
        dyn.rigid_body_accelerations = rigid

    def remove(self) -> None:
        for name, fn in self._orig.items():
            setattr(dyn, name, fn)


def run(hz: float, quick: bool = False, cond=None):
    geometry = replace(RotaryGeometry.default(), frequency_hz=hz)
    trace = build_cycle_trace(geometry)
    spy = Spy()
    rows: list[dict] = []
    checks: dict = {}

    def probe(rec: dict) -> None:
        spy.rigid.append(spy.last_rigid)
        f = rec["forces"]
        side = rec["side"]
        arc, slider = spy.arc, spy.slider
        s_side, arc_center, flat_offset, shear_n, asp_load, slide = spy.tangential_args
        shear_only = spy._orig["_flat_tangential_on_piece"](
            s_side, arc_center, flat_offset, shear_n, 0.0, slide
        )
        full = spy._orig["_flat_tangential_on_piece"](*spy.tangential_args)
        wet = rec["gas"]["dry_flat_m"] * 0.5
        shear_m = arc.shear_moment_nm
        c, fl = rec["curved"], rec["flat"]
        # The pressure the film-less (G-T) model puts on the same stretches: linear between the
        # two end gases. Film pressure minus this = what the film adds (wedge + squeeze).
        lin_c = linear_land_gas(
            c["pressure_start_pa"],
            c["pressure_end_pa"],
            c["beta_start"],
            c["beta_end"],
            c["radius"],
            c["height"],
        )
        lin_f = linear_flat_gas(
            fl["pressure_start_pa"],
            fl["pressure_end_pa"],
            fl["length"],
            wet,
            side,
            c["piece_center"],
            fl["height"],
        )
        if not checks:  # same pressure convention: a uniform film must give the linear load
            o = spy._orig
            a0 = o["_curved_film_on_piece"](
                0.0,
                0.0,
                0.0,
                0.0,
                0.0,
                c["beta_start"],
                c["beta_end"],
                c["radius"],
                c["height"],
                c["gap"],
                c["n_beta"],
                shear_speed=0.0,
                pressure_start_pa=c["pressure_start_pa"],
                pressure_end_pa=c["pressure_end_pa"],
                cavitation_pressure_pa=0.0,
            )
            s0 = o["_flat_film_on_piece"](
                0.0,
                0.0,
                0.0,
                0.0,
                0.0,
                fl["length"],
                fl["height"],
                fl["clearance"],
                fl["n_s"],
                pressure_start_pa=fl["pressure_start_pa"],
                pressure_end_pa=fl["pressure_end_pa"],
                cavitation_pressure_pa=0.0,
                pad_centre=wet,  # s from the flat centre (2026-12-03)
            )
            m0 = -side * s0.moment_nm  # about the flat centre already
            checks.update(
                curved_rel=abs(np.hypot(a0.force_x_n - lin_c[0], a0.force_y_n - lin_c[1]))
                / np.hypot(*lin_c[:2]),
                flat_force_rel=abs(s0.normal_force_n - np.hypot(*lin_f[:2])) / np.hypot(*lin_f[:2]),
                flat_moment_nm=abs(m0 - lin_f[2]),
            )
        rows.append(
            dict(
                theta=rec["theta_rad"],
                side=side,
                phi=rec["phi_rotor"],
                # piece forces (world, on the piece)
                cp=f["curved_film"],
                cs=f["curved_shear"],
                fp=f["flat_film"],
                fs=shear_only[:2],
                ca=f["curved_asperity"],
                fa=f["flat_asperity"],
                cb=f["curved_boundary"],
                fb=(full[0] - shear_only[0], full[1] - shear_only[1]),
                gas=f["gas"],
                m_a=(f["mass_kg"] * f["accel"][0], f["mass_kg"] * f["accel"][1]),
                # piece moments about O_p (world, counter-clockwise +)
                M_cs=shear_m,
                M_fp=-side * slider.moment_nm,  # about the flat centre (s from there)
                M_fs=shear_only[2],
                M_fb=full[2] - shear_only[2],
                M_gas=rec["gas"]["moment_nm"],
                pois=(arc.poiseuille_force_x_n, arc.poiseuille_force_y_n),
                M_pois=arc.poiseuille_moment_nm,
                cp_lin=lin_c[:2],
                fp_lin=lin_f[:2],
                M_fp_lin=lin_f[2],
            )
        )

    spy.install()
    try:
        t0 = time.time()
        opts = dict(PRODUCTION)
        if quick:  # smoke test of this script only
            opts.update(revolutions=1, samples=24, grid_samples=60, n_beta=41, n_s=31)
        if cond is not None:
            opts.update(
                recess_pressure_pa=cond.recess_pa,
                suction_port_pressure_pa=cond.suction_pa,
                discharge_port_pressure_pa=cond.discharge_pa,
                polytropic_exponent=cond.polytropic_exponent,
            )
        orbit = dyn.integrate_rotor_bush_orbit(geometry, trace=trace, film_probe=probe, **opts)
        wall = time.time() - t0
    finally:
        spy.remove()
    return geometry, orbit, rows, spy.rigid, wall, checks


def assemble(geometry, orbit, rows, rigid):
    m_p = orbit.piece_mass_kg
    piece_calls = rigid
    if any(a[0] != m_p for a, _ in rigid):
        raise RuntimeError("a probe did not follow its piece's equation of motion")
    n = len(orbit.crank_angle_rad)
    if len(rows) != 2 * n or len(piece_calls) != 2 * n:
        raise RuntimeError(f"expected {2 * n} piece records, got {len(rows)} / {len(piece_calls)}")
    lever = geometry.cutout_offset_m
    ch = {k: np.asarray(v) for k, v in orbit.sample_channels.items()}
    theta = np.degrees(np.asarray(orbit.crank_angle_rad))
    pieces = {"in": {}, "out": {}}
    closure = []
    rotor_film = {k: np.zeros((n, 2)) for k in ("cp", "cp_lin", "cs", "ca", "cb")}
    rotor_moment = {k: np.zeros(n) for k in ("cp", "cp_lin", "cs", "ca", "cb")}
    for i, (r, (args, _)) in enumerate(zip(rows, piece_calls, strict=True)):
        j, key = i // 2, ("in" if r["side"] > 0 else "out")
        tot_fx, tot_fy, tot_m = args[2], args[3], args[4]
        F = {
            k: np.asarray(r[k], float)
            for k in ("cp", "cs", "fp", "fs", "ca", "fa", "cb", "fb", "gas")
        }
        s = sum(F.values())
        closure.append(max(abs(s[0] - tot_fx), abs(s[1] - tot_fy)))
        M = {k: r[k] for k in ("M_cs", "M_fp", "M_fs", "M_fb", "M_gas")}
        # curved boundary-friction moment and the flat asperity moment close the total
        M["M_rest"] = tot_m - sum(M.values())
        # film pressure = linear base (kept by the G-T model) + hydrodynamic part (film only)
        F["cp_lin"] = np.asarray(r["cp_lin"], float)
        F["fp_lin"] = np.asarray(r["fp_lin"], float)
        F["cp"] = F["cp"] - F["cp_lin"]
        F["fp"] = F["fp"] - F["fp_lin"]
        M["M_fp_lin"] = r["M_fp_lin"]
        M["M_fp"] = M["M_fp"] - M["M_fp_lin"]
        d = pieces[key]
        for k, v in F.items():
            d.setdefault(k, np.zeros((n, 2)))[j] = v
        for k, v in M.items():
            d.setdefault(k, np.zeros(n))[j] = v
        d.setdefault("m_a", np.zeros((n, 2)))[j] = r["m_a"]
        # the groove's reaction on the rotor: -(pressure, shear, asperity, boundary) except the
        # Poiseuille share of the shear, which the groove wall takes in the same direction
        pois = np.asarray(r["pois"])
        react = {
            "cp": -F["cp"],
            "cp_lin": -F["cp_lin"],
            "cs": -F["cs"] + 2 * pois,
            "ca": -F["ca"],
            "cb": -F["cb"],
        }
        nx, ny = cos(r["phi"]), sin(r["phi"])
        for k, v in react.items():
            rotor_film[k][j] += v
            rotor_moment[k][j] += lever * nx * v[1] - lever * ny * v[0]
        rotor_moment["cs"][j] += -(r["M_cs"] - r["M_pois"]) + r["M_pois"]
    # curved boundary moment on the rotor is whatever bush_curved_moment leaves
    rotor_moment["cb"] = (
        ch["bush_curved_moment_nm"]
        - rotor_moment["cp"]
        - rotor_moment["cp_lin"]
        - rotor_moment["cs"]
        - rotor_moment["ca"]
    )
    rotor = {
        "gas": np.column_stack([ch["gas_force_x_n"], ch["gas_force_y_n"]]),
        "jp": np.column_stack([ch["journal_force_x_n"], ch["journal_force_y_n"]]),
        "seal": np.column_stack([ch["seal_force_x_n"], ch["seal_force_y_n"]]),
        "cm": np.column_stack([ch["centrifugal_x_n"], ch["centrifugal_y_n"]]),
        **rotor_film,
        "M_gas": ch["gas_moment_nm"],
        "M_js": ch["journal_friction_moment_nm"],
        "M_seal": ch["seal_moment_nm"],
        **{f"M_{k}": v for k, v in rotor_moment.items()},
    }
    bridge = np.max(
        np.abs(
            sum(rotor_film.values())
            - np.column_stack([ch["bush_reaction_x_n"], ch["bush_reaction_y_n"]])
        )
    )
    return theta, pieces, rotor, float(max(closure)), float(bridge)


# Term tables: (key, label, film?)
PIECE_F = [
    ("cp", "곡면 유막 동압 (롤러 그루브 쪽)", True),
    ("cs", "곡면 유막 전단", True),
    ("fp", "평면 유막 동압 (베인 쪽)", True),
    ("fs", "평면 유막 전단", True),
    ("cp_lin", "곡면 유막 자리의 선형 기저 압력", False),
    ("fp_lin", "평면 유막 자리의 선형 기저 압력", False),
    ("gas", "가스 (노출면)", False),
    ("ca", "곡면 접촉 (G-T)", False),
    ("fa", "평면 접촉 (G-T)", False),
    ("cb", "곡면 경계 마찰", False),
    ("fb", "평면 경계 마찰", False),
]
PIECE_M = [
    ("M_cs", "곡면 유막 전단", True),
    ("M_fs", "평면 유막 전단", True),
    ("M_fp", "평면 유막 동압", True),
    ("M_fp_lin", "평면 유막 자리의 선형 기저 압력", False),
    ("M_gas", "가스 (노출면)", False),
    ("M_fb", "평면 경계 마찰", False),
    ("M_rest", "평면 접촉 + 곡면 경계 마찰", False),
]
ROTOR_F = [
    ("jp", "크랭크 핀 저널 유막 압력", True),
    ("cp", "곡면 유막 동압 반력 (부시 쪽)", True),
    ("cs", "곡면 유막 전단 반력", True),
    ("cp_lin", "곡면 유막 자리의 선형 기저 압력 반력", False),
    ("gas", "가스", False),
    ("ca", "곡면 접촉 반력 (G-T)", False),
    ("cb", "곡면 경계 마찰 반력", False),
    ("seal", "실 접촉 (실린더)", False),
    ("cm", "질량 중심 관성 항", False),
]
ROTOR_M = [
    ("M_js", "크랭크 핀 저널 유막 전단", True),
    ("M_cs", "곡면 유막 전단 반력", True),
    ("M_cp", "곡면 유막 동압 반력", True),
    ("M_cp_lin", "곡면 유막 자리의 선형 기저 압력 반력", False),
    ("M_gas", "가스", False),
    ("M_ca", "곡면 접촉 반력", False),
    ("M_cb", "곡면 경계 마찰 반력", False),
    ("M_seal", "실 접촉", False),
]


def mag(v):
    v = np.asarray(v)
    return np.hypot(v[:, 0], v[:, 1]) if v.ndim == 2 else np.abs(v)


def shares(d, table):
    mags = {k: mag(d[k]) for k, _, _ in table}
    total = sum(mags.values())
    film = sum(mags[k] for k, _, f in table if f)
    return mags, total, 100.0 * film / np.where(total > 0, total, np.nan)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--hz", type=float, default=60.0)
    ap.add_argument("--quick", action="store_true", help="coarse smoke test, scratch output")
    ap.add_argument("--condition", choices=("chamber", "seer_a", "pc2"), default="chamber")
    args = ap.parse_args()
    out = (
        ROOT
        / "results"
        / "film_force_share"
        / (f"{args.hz:g}hz_{args.condition}" + ("_quick" if args.quick else ""))
    )
    out.mkdir(parents=True, exist_ok=True)
    if args.condition == "chamber":
        cond, label = None, "chamber.py 상수"
        p_suc, p_dis, p_rec, n_poly = (
            SUCTION_PORT_PRESSURE_PA,
            DISCHARGE_PORT_PRESSURE_PA,
            RECESS_PRESSURE_PA,
            1.10,  # DEFAULT_POLYTROPIC_EXPONENT
        )
    else:
        sys.path.insert(0, str(ROOT / "scripts"))
        import run_clearance_study as rcs

        cond = rcs.CONDITIONS[args.condition]
        label = {"seer_a": "SEER A", "pc2": "PC 2"}[args.condition]
        p_suc, p_dis, p_rec = cond.suction_pa, cond.discharge_pa, cond.recess_pa
        n_poly = cond.polytropic_exponent
    geometry, orbit, rows, rigid, wall, checks = run(args.hz, args.quick, cond)
    theta, pieces, rotor, closure, bridge = assemble(geometry, orbit, rows, rigid)
    # samples run in time order from mid-cycle; plot and export them in crank-angle order
    order = np.argsort(np.mod(theta, 360.0))
    theta = np.mod(theta, 360.0)[order]
    for d in (rotor, pieces["in"], pieces["out"]):
        for k in d:
            d[k] = np.asarray(d[k])[order]

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update(
        {
            "font.family": ["Times New Roman", KR],
            "mathtext.fontset": "stix",
            "axes.unicode_minus": False,
            "font.size": 11,
            "axes.grid": True,
            "grid.color": "#dddddd",
            "grid.linewidth": 0.6,
        }
    )
    bodies = [
        ("roller", "롤러", rotor, ROTOR_F, ROTOR_M, "$O_b$"),
        ("bush_suc", "흡입 부시", pieces["in"], PIECE_F, PIECE_M, "$O_p$"),
        ("bush_dis", "토출 부시", pieces["out"], PIECE_F, PIECE_M, "$O_p$"),
    ]
    summary = {
        "condition": {
            "frequency_hz": args.hz,
            "condition": args.condition,
            "suction_kgf_cm2_a": p_suc / KGF,
            "discharge_kgf_cm2_a": p_dis / KGF,
            "recess_kgf_cm2_a": p_rec / KGF,
            "polytropic_exponent": n_poly,
            "physics": physics_fingerprint(),
            "wall_s": round(wall, 1),
            "piece_force_closure_n": closure,
            "rotor_reaction_bridge_n": bridge,
            "linear_base_convention_check": checks,
        }
    }
    colors = [
        "#1f5fb4",
        "#4f9be8",
        "#0b8f6a",
        "#6fcfa5",
        "#000000",
        "#c0392b",
        "#e67e22",
        "#8e44ad",
        "#b0a000",
        "#7f8c8d",
        "#d35400",
        "#16a085",
    ]
    for key, name, d, tf, tm, about in bodies:
        mf, tot_f, share_f = shares(d, tf)
        mm, tot_m, share_m = shares(d, tm)

        def with_base(mags, table, total):
            film = sum(mags[k] for k, _, f in table if f or k.endswith("_lin"))
            return 100.0 * film / np.where(total > 0, total, np.nan)

        base_f, base_m = with_base(mf, tf, tot_f), with_base(mm, tm, tot_m)
        summary[key] = {
            "force_film_and_base_share_pct": {
                "mean": float(np.nanmean(base_f)),
                "max": float(np.nanmax(base_f)),
            },
            "moment_film_and_base_share_pct": {
                "mean": float(np.nanmean(base_m)),
                "max": float(np.nanmax(base_m)),
            },
            "force_film_share_pct": {
                "mean": float(np.nanmean(share_f)),
                "max": float(np.nanmax(share_f)),
                "min": float(np.nanmin(share_f)),
            },
            "moment_film_share_pct": {
                "mean": float(np.nanmean(share_m)),
                "max": float(np.nanmax(share_m)),
                "min": float(np.nanmin(share_m)),
            },
            "force_terms_mean_n": {lab: float(np.mean(mf[k])) for k, lab, _ in tf},
            "force_terms_max_n": {lab: float(np.max(mf[k])) for k, lab, _ in tf},
            "moment_terms_mean_nmm": {lab: float(np.mean(mm[k]) * 1e3) for k, lab, _ in tm},
            "moment_terms_max_nmm": {lab: float(np.max(mm[k]) * 1e3) for k, lab, _ in tm},
        }
        for kind, table, mags, unit, scale in (
            ("force", tf, mf, "N", 1.0),
            ("moment", tm, mm, "N·mm", 1e3),
        ):
            fig, ax = plt.subplots(figsize=(7.6, 4.4))
            for c, (k, lab, film) in zip(colors, table, strict=False):
                ax.plot(
                    theta,
                    mags[k] * scale,
                    color=c,
                    lw=1.6 if film else 1.1,
                    ls="-" if film else "--",
                    label=lab + (" ●" if film else ""),
                )
            ax.set_yscale("log")
            ax.set_ylim(bottom=1e-2 if kind == "force" else 1e-1)  # below: numerically zero
            ax.set_xlim(0, 360)
            ax.set_xticks(range(0, 361, 60))
            ax.set_xlabel("크랭크 각도 $\\theta$ (°)", fontfamily=KR)
            what = "힘 크기" if kind == "force" else f"모멘트 크기 ({about} 기준)"
            ax.set_ylabel(f"{what} ({unit})", fontfamily=KR)
            ax.set_title(
                f"{name}: 항별 {what}, {args.hz:g} Hz {label} (실선 ● = 유막)",
                fontsize=11,
                fontfamily=KR,
            )
            ax.legend(
                loc="upper left",
                bbox_to_anchor=(1.01, 1.0),
                frameon=False,
                prop={"family": KR, "size": 9},
            )
            fig.savefig(out / f"{key}_{kind}_terms.png", dpi=200, bbox_inches="tight")
            plt.close(fig)
        fig, ax = plt.subplots(figsize=(7.6, 4.0))
        ax.plot(theta, share_f, color="#1f5fb4", lw=1.6, label="힘")
        ax.plot(theta, share_m, color="#c0392b", lw=1.6, label="모멘트")
        ax.set_xlim(0, 360)
        ax.set_xticks(range(0, 361, 60))
        ax.set_ylim(0, 100)
        ax.set_xlabel("크랭크 각도 $\\theta$ (°)", fontfamily=KR)
        ax.set_ylabel("유막 몫 (%)", fontfamily=KR)
        ax.set_title(
            f"{name}: 유막 항 크기 / 전체 항 크기 합, {args.hz:g} Hz {label}",
            fontsize=11,
            fontfamily=KR,
        )
        ax.legend(
            loc="upper left",
            bbox_to_anchor=(1.01, 1.0),
            frameon=False,
            prop={"family": KR, "size": 10},
        )
        fig.savefig(out / f"{key}_film_share.png", dpi=200, bbox_inches="tight")
        plt.close(fig)
        cols = [theta, share_f, share_m] + [mf[k] for k, _, _ in tf] + [mm[k] for k, _, _ in tm]
        names = (
            ["theta_deg", "film_force_share_pct", "film_moment_share_pct"]
            + [f"F_{k}_n" for k, _, _ in tf]
            + [f"M_{k.removeprefix('M_')}_nm" for k, _, _ in tm]
        )
        write_dat(
            out / f"{key}_terms.dat",
            names,
            [point_zone(name, cols)],
            title=f"{name}: force / moment term magnitudes, {args.hz:g} Hz (film9)",
        )
    (out / "summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=1), encoding="utf-8"
    )
    print(json.dumps(summary, ensure_ascii=False, indent=1))


if __name__ == "__main__":
    main()
