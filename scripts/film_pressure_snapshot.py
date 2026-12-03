"""Oil-film pressure fields at one crank angle and how each becomes a moment (유막 9 자유도).

    PYTHONPATH=src python -X utf8 scripts/film_pressure_snapshot.py --hz 60 --condition pc2 --theta 45

One production orbit (``mochi.film9.io.PRODUCTION``, output sampled every 1 deg instead of 2 deg;
the output grid does not change the integration) at the operating condition of
``scripts/run_clearance_study.py``. At the sample nearest ``--theta`` the exact solver inputs of
every film are captured (spies on the ``mochi.film9.dynamics`` helpers, return values unchanged)
and re-solved with ``return_field=True``:

* bush pieces (IN = suction, OUT = discharge): curved film on the sealing land, flat film on the
  vane; their pressure, the linear end-gas base the G-T model keeps, and the moment about O_p;
* roller: the crank-pin journal film (Ocvirk short bearing, rebuilt from the same state and checked
  against ``_film_force_on_rotor``) and the groove's reaction to the two curved films, with the
  moment about O_b.

Every re-solved resultant is checked against the value the equations of motion used.
Outputs -> results/film_pressure_snapshot/<hz>hz_<condition>_theta<deg>/
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from dataclasses import replace
from math import atan2, cos, hypot, sin
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

import mochi.film9.dynamics as dyn  # noqa: E402
from mochi.common import frames  # noqa: E402
from mochi.common.chamber import build_cycle_trace  # noqa: E402
from mochi.common.geometry import RotaryGeometry  # noqa: E402
from mochi.common.journal import JOURNAL_LENGTH_M, JOURNAL_RADIUS_M  # noqa: E402
from mochi.common.oil import LUBRICANT_VISCOSITY_PA_S  # noqa: E402
from mochi.film9.io import PRODUCTION, physics_fingerprint, point_zone, write_dat  # noqa: E402

KR = "Malgun Gothic"
MPA = 1.0e6
NAMES = {1.0: ("bush_suc", "흡입 부시"), -1.0: ("bush_dis", "토출 부시")}


class Spy:
    """Keeps the last inputs (and results) of the helpers one piece evaluation calls."""

    NAMES = (
        "_curved_film_on_piece",
        "_flat_film_on_piece",
        "piece_contour_points",
        "uniform_pressure_segment",
        "_film_force_on_rotor",
    )

    def __init__(self) -> None:
        self.orig = {n: getattr(dyn, n) for n in self.NAMES}
        self.curved = self.flat = self.corners = self.journal = None
        self.segments: list = []

    def install(self) -> None:
        o = self.orig

        def curved(*a, **k):
            self.curved = (a, k)
            self.segments = []
            return o["_curved_film_on_piece"](*a, **k)

        def flat(*a, **k):
            self.flat = (a, k)
            return o["_flat_film_on_piece"](*a, **k)

        def corners(*a, **k):
            self.corners = o["piece_contour_points"](*a, **k)
            return self.corners

        def segment(*a, **k):
            out = o["uniform_pressure_segment"](*a, **k)
            self.segments.append((a, out))
            return out

        def journal(*a, **k):
            out = o["_film_force_on_rotor"](*a, **k)
            self.journal = (a, k, out)
            return out

        dyn._curved_film_on_piece = curved
        dyn._flat_film_on_piece = flat
        dyn.piece_contour_points = corners
        dyn.uniform_pressure_segment = segment
        dyn._film_force_on_rotor = journal

    def remove(self) -> None:
        for n, fn in self.orig.items():
            setattr(dyn, n, fn)


def run(hz: float, cond, theta_deg: float, quick: bool):
    geometry = replace(RotaryGeometry.default(), frequency_hz=hz)
    trace = build_cycle_trace(geometry)
    spy = Spy()
    hits: list[dict] = []

    def probe(rec: dict) -> None:
        th = np.degrees(rec["theta_rad"]) % 360.0
        if abs(th - theta_deg) > 1.0:
            return
        hits.append(
            dict(
                theta_deg=th,
                theta_rad=rec["theta_rad"],
                rec=rec,
                curved=spy.curved,
                flat=spy.flat,
                corners=dict(spy.corners),
                segments=list(spy.segments),
                journal=spy.journal,
            )
        )

    opts = dict(PRODUCTION)
    opts.update(samples=360)
    if quick:
        opts.update(revolutions=1, grid_samples=60, n_beta=41, n_s=31)
    opts.update(
        recess_pressure_pa=cond.recess_pa,
        suction_port_pressure_pa=cond.suction_pa,
        discharge_port_pressure_pa=cond.discharge_pa,
        polytropic_exponent=cond.polytropic_exponent,
    )
    spy.install()
    try:
        t0 = time.time()
        orbit = dyn.integrate_rotor_bush_orbit(geometry, trace=trace, film_probe=probe, **opts)
        wall = time.time() - t0
    finally:
        spy.remove()
    best = min(abs(h["theta_deg"] - theta_deg) for h in hits)
    pair = [h for h in hits if abs(abs(h["theta_deg"] - theta_deg) - best) < 1e-9]
    if len(pair) != 2:
        raise RuntimeError(f"expected the two pieces at one angle, got {len(pair)}")
    return geometry, orbit, pair, spy.orig, wall


def piece_fields(h: dict, orig: dict, geometry) -> dict:
    """Re-solve one piece's films on the captured inputs and resolve the moment about O_p."""

    rec = h["rec"]
    side = rec["side"]
    c, fl = rec["curved"], rec["flat"]
    a, k = h["curved"]
    arc = orig["_curved_film_on_piece"](*a, **{**k, "return_field": True})
    a, k = h["flat"]
    slider = orig["_flat_film_on_piece"](*a, **{**k, "return_field": True})
    fcx, fcy = rec["forces"]["curved_film"]
    ffx, ffy = rec["forces"]["flat_film"]
    w = 0.5 * rec["gas"]["dry_flat_m"]
    R, H = c["radius"], c["height"]
    beta = arc.beta_rad
    p_c = arc.pressure_pa
    p_c_lin = c["pressure_start_pa"] + (c["pressure_end_pa"] - c["pressure_start_pa"]) * (
        beta - beta[0]
    ) / (beta[-1] - beta[0])
    s = slider.position_m
    p_f = slider.pressure_pa
    p_f_lin = fl["pressure_start_pa"] + (fl["pressure_end_pa"] - fl["pressure_start_pa"]) * (
        s - s[0]
    ) / (s[-1] - s[0])
    arc_center = c["piece_center"]
    u = np.array([cos(arc_center), sin(arc_center)])  # flat normal pointing into the piece

    # Curved face: point R n(beta) from O_p, load -p n R H dbeta, so r x dF = 0 for every element.
    n = np.stack([np.cos(beta), np.sin(beta)])
    dF = -p_c * n * R * H  # per dbeta
    r = R * n
    dM_c = r[0] * dF[1] - r[1] * dF[0]
    F_c = np.trapezoid(dF, beta, axis=1)
    F_c_lin = np.trapezoid(-p_c_lin * n * R * H, beta, axis=1)
    # Flat: the element at s (from the flat centre, since 2026-12-03) is a height s above O_p
    # (world y, both pieces), its load is +p u H ds, so dM = -side s p H ds.
    y = s
    dM_f = -side * y * p_f * H
    dM_f_lin = -side * y * p_f_lin * H
    N = np.trapezoid(p_f * H, s)
    N_lin = np.trapezoid(p_f_lin * H, s)
    M_f = np.trapezoid(dM_f, s)
    M_f_lin = np.trapezoid(dM_f_lin, s)
    cum = np.concatenate([[0.0], np.cumsum(0.5 * (dM_f[1:] + dM_f[:-1]) * np.diff(s))])
    cum_lin = np.concatenate([[0.0], np.cumsum(0.5 * (dM_f_lin[1:] + dM_f_lin[:-1]) * np.diff(s))])
    M_f_model = -side * slider.moment_nm  # the solver's moment is about the flat centre
    gas_m = sum(out[2] for _, out in h["segments"])
    checks = dict(
        curved_force_rel=hypot(F_c[0] - fcx, F_c[1] - fcy) / hypot(fcx, fcy),
        curved_moment_max_abs_nm=float(np.max(np.abs(dM_c))),
        flat_force_rel=hypot(N * u[0] - ffx, N * u[1] - ffy) / hypot(ffx, ffy),
        flat_moment_rel=abs(M_f - M_f_model) / abs(M_f_model),
        gas_moment_rel=abs(gas_m - rec["gas"]["moment_nm"]) / max(abs(rec["gas"]["moment_nm"]), 1e-12),
    )
    return dict(
        side=side,
        arc=arc,
        slider=slider,
        beta=beta,
        p_c=p_c,
        p_c_lin=p_c_lin,
        s=s,
        y=y,
        p_f=p_f,
        p_f_lin=p_f_lin,
        F_c=F_c,
        F_c_lin=F_c_lin,
        N=N,
        N_lin=N_lin,
        u=u,
        M_f=M_f,
        M_f_lin=M_f_lin,
        cum=cum,
        cum_lin=cum_lin,
        y_cp=-side * M_f / N,  # height of the flat resultant's line of action above O_p
        gas_m=gas_m,
        w=w,
        R=R,
        H=H,
        arc_center=arc_center,
        land=(c["land_start"], c["land_end"]),
        corners=h["corners"],
        O_p=(c["ecc_x"], c["ecc_y"]),  # relative to O_h, filled in below
        checks=checks,
    )


def journal_field(j_call) -> dict:
    """Ocvirk short-bearing pressure rebuilt from the captured journal state."""

    (e_x, e_y, v_x, v_y, entrain, clearance), _, out = j_call
    mu, r, L = LUBRICANT_VISCOSITY_PA_S, JOURNAL_RADIUS_M, JOURNAL_LENGTH_M
    e = hypot(e_x, e_y)
    eps = min(e / clearance, 0.995)
    chi = atan2(e_y, e_x)  # line of centres O_c -> O_b; beta = 0 there (thickest film)
    eps_dot = (e_x * v_x + e_y * v_y) / (e * clearance)
    wedge = entrain - (e_x * v_y - e_y * v_x) / (e * e)
    beta = np.linspace(0.0, 2.0 * np.pi, 1441)
    hbar = 1.0 + eps * np.cos(beta)
    N = eps_dot * np.cos(beta) - eps * wedge * np.sin(beta)
    # d/dz(h^3 dp/dz) = 12 mu S, S = c N, p = 0 at z = +-L/2  ->  p = 6 mu N (z^2 - L^2/4)/(c^2 hbar^3)
    p_mid = np.maximum(-(6.0 * mu / clearance**2) * (L**2 / 4.0) * N / hbar**3, 0.0)
    # axial integral of (L^2/4 - z^2) is L^3/6, i.e. 2L/3 times the mid-plane value
    q = p_mid * (2.0 * L / 3.0) * r  # load per dbeta
    world = chi + beta
    nb = np.stack([np.cos(world), np.sin(world)])  # radial from O_b (= from O_c to first order)
    F_on_rotor = np.trapezoid(q * nb, beta, axis=1)  # pressure pushes the bore wall outward
    return dict(
        beta=beta,
        world=world,
        p_mid=p_mid,
        h=clearance * hbar,
        F=F_on_rotor,
        F_model=np.array(out),
        eps=eps,
        chi=chi,
        rel=hypot(*(F_on_rotor - np.array(out))) / hypot(*out),
    )


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--hz", type=float, default=60.0)
    ap.add_argument("--condition", choices=("seer_a", "pc2"), default="pc2")
    ap.add_argument("--theta", type=float, default=45.0)
    ap.add_argument("--quick", action="store_true")
    args = ap.parse_args()
    import run_clearance_study as rcs

    cond = rcs.CONDITIONS[args.condition]
    label = {"seer_a": "SEER A", "pc2": "PC 2"}[args.condition]
    out = (
        ROOT
        / "results"
        / "film_pressure_snapshot"
        / (f"{args.hz:g}hz_{args.condition}_theta{args.theta:g}" + ("_quick" if args.quick else ""))
    )
    out.mkdir(parents=True, exist_ok=True)
    geometry, orbit, pair, orig, wall = run(args.hz, cond, args.theta, args.quick)
    theta = pair[0]["theta_rad"]
    th_deg = pair[0]["theta_deg"]

    # roller kinematics at this sample, rebuilt from the journal state the EOM used
    (e_x, e_y, *_), _, _ = pair[0]["journal"]
    throw, lever = geometry.eccentricity_m, geometry.cutout_offset_m
    O_c = np.array(frames.crank_pin_position(throw, theta))
    O_b = O_c + np.array([e_x, e_y])
    phi = pair[0]["rec"]["phi_rotor"]
    n_hat = np.array(frames.roller_axes(phi)[0])
    O_h = np.array(frames.groove_centre(frames.BodyState(*O_b, phi, 0.0, 0.0, 0.0), lever)[0])

    pieces = {}
    for h in pair:
        f = piece_fields(h, orig, geometry)
        f["O_p"] = O_h + np.array(f["O_p"])
        pieces[f["side"]] = f
    jr = journal_field(pair[0]["journal"])

    # roller: groove reaction to the curved-film PRESSURE (the shear parts are separate terms)
    F_groove = -(pieces[1.0]["F_c"] + pieces[-1.0]["F_c"])
    F_groove_lin = -(pieces[1.0]["F_c_lin"] + pieces[-1.0]["F_c_lin"])
    arm = lever * n_hat
    M_groove = arm[0] * F_groove[1] - arm[1] * F_groove[0]
    M_groove_lin = arm[0] * F_groove_lin[1] - arm[1] * F_groove_lin[0]

    summary = dict(
        condition=dict(
            name=label,
            hz=args.hz,
            theta_deg=th_deg,
            suction_pa=cond.suction_pa,
            discharge_pa=cond.discharge_pa,
            recess_pa=cond.recess_pa,
            polytropic_exponent=cond.polytropic_exponent,
            fingerprint=physics_fingerprint(),
            wall_s=wall,
        ),
        roller=dict(
            journal_force_n=jr["F"].tolist(),
            journal_force_model_n=jr["F_model"].tolist(),
            journal_rebuild_rel=jr["rel"],
            journal_eps=jr["eps"],
            journal_moment_about_Ob_nmm=0.0,
            groove_pressure_force_n=F_groove.tolist(),
            groove_pressure_moment_about_Ob_nmm=M_groove * 1e3,
            groove_linear_base_moment_nmm=M_groove_lin * 1e3,
            groove_hydro_moment_nmm=(M_groove - M_groove_lin) * 1e3,
            lever_mm=lever * 1e3,
            phi_deg=float(np.degrees(phi)),
        ),
    )
    for side, f in pieces.items():
        key, _ = NAMES[side]
        summary[key] = dict(
            curved_force_n=f["F_c"].tolist(),
            curved_force_mag_n=float(hypot(*f["F_c"])),
            curved_linear_base_mag_n=float(hypot(*f["F_c_lin"])),
            curved_moment_about_Op_nmm=0.0,
            curved_p_max_mpa=float(f["p_c"].max() / MPA),
            curved_h_min_um=float(f["arc"].film_m.min() * 1e6),
            flat_normal_force_n=float(f["N"]),
            flat_linear_base_n=float(f["N_lin"]),
            flat_moment_about_Op_nmm=float(f["M_f"] * 1e3),
            flat_linear_base_moment_nmm=float(f["M_f_lin"] * 1e3),
            flat_hydro_moment_nmm=float((f["M_f"] - f["M_f_lin"]) * 1e3),
            flat_line_of_action_mm=float(f["y_cp"] * 1e3),
            flat_p_max_mpa=float(f["p_f"].max() / MPA),
            flat_h_min_um=float(f["slider"].film_m.min() * 1e6),
            wet_offset_mm=f["w"] * 1e3,
            gas_strip_moment_nmm=float(f["gas_m"] * 1e3),
            checks=f["checks"],
        )
    (out / "summary.json").write_text(json.dumps(summary, ensure_ascii=False, indent=1), "utf-8")
    print(json.dumps(summary, ensure_ascii=False, indent=1))

    # ---------------------------------------------------------------- exports
    for side, f in pieces.items():
        key, name = NAMES[side]
        bdeg = np.degrees(f["beta"] - f["arc_center"])
        bdeg = (bdeg + 180.0) % 360.0 - 180.0
        write_dat(
            out / f"{key}_curved_pressure.dat",
            ["beta_rel_deg", "p_film_MPa", "p_linear_base_MPa", "h_um"],
            [point_zone(name, [bdeg, f["p_c"] / MPA, f["p_c_lin"] / MPA, f["arc"].film_m * 1e6])],
            title=f"{name} curved film, {label} {args.hz:g} Hz, theta {th_deg:.2f} deg (film9)",
        )
        write_dat(
            out / f"{key}_flat_pressure.dat",
            ["y_above_Op_mm", "p_film_MPa", "p_linear_base_MPa", "h_um", "M_cum_Nmm", "M_cum_base_Nmm"],
            [
                point_zone(
                    name,
                    [
                        f["y"] * 1e3,
                        f["p_f"] / MPA,
                        f["p_f_lin"] / MPA,
                        f["slider"].film_m * 1e6,
                        f["cum"] * 1e3,
                        f["cum_lin"] * 1e3,
                    ],
                )
            ],
            title=f"{name} flat film, {label} {args.hz:g} Hz, theta {th_deg:.2f} deg (film9)",
        )
    jdeg = np.degrees(jr["world"]) % 360.0
    order = np.argsort(jdeg)
    write_dat(
        out / "roller_journal_pressure.dat",
        ["world_angle_deg", "p_midplane_MPa", "h_um"],
        [point_zone("journal", [jdeg[order], jr["p_mid"][order] / MPA, jr["h"][order] * 1e6])],
        title=f"crank-pin journal film (Ocvirk, gauge), {label} {args.hz:g} Hz, theta {th_deg:.2f} deg",
    )

    # ---------------------------------------------------------------- figures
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
    tag = f"{label}, {args.hz:g} Hz, $\\theta$ = {th_deg:.1f}°"
    C_FILM, C_BASE, C_GAS, C_RES = "#1f5fb4", "#7f7f7f", "#b0b0b0", "#c0392b"

    def legend(ax):
        ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1.0), frameon=False, prop={"family": KR, "size": 9})

    for side, f in pieces.items():
        key, name = NAMES[side]
        bdeg = (np.degrees(f["beta"] - f["arc_center"]) + 180.0) % 360.0 - 180.0
        fig, ax = plt.subplots(figsize=(7.2, 4.0))
        ax.plot(bdeg, f["p_c"] / MPA, color=C_FILM, lw=1.8, label="유막 압력 $p$")
        ax.plot(bdeg, f["p_c_lin"] / MPA, color=C_BASE, lw=1.2, ls="--", label="선형 기저 $p_\\mathrm{lin}$ (G-T)")
        ax.fill_between(bdeg, f["p_c_lin"] / MPA, f["p_c"] / MPA, color=C_FILM, alpha=0.15, label="동압 $p - p_\\mathrm{lin}$")
        ax.set_xlabel("곡면 위치 $\\beta - \\beta_{c,k}$ (°)", fontfamily=KR)
        ax.set_ylabel("압력 (MPa, 절대압)", fontfamily=KR)
        ax.set_title(f"{name} 곡면 유막 압력, {tag}", fontsize=11, fontfamily=KR)
        legend(ax)
        fig.savefig(out / f"{key}_curved_pressure.png", dpi=200, bbox_inches="tight")
        plt.close(fig)

        fig, ax = plt.subplots(figsize=(7.2, 4.0))
        ax.plot(f["y"] * 1e3, f["p_f"] / MPA, color=C_FILM, lw=1.8, label="유막 압력 $p$")
        ax.plot(f["y"] * 1e3, f["p_f_lin"] / MPA, color=C_BASE, lw=1.2, ls="--", label="선형 기저 $p_\\mathrm{lin}$ (G-T)")
        ax.fill_between(f["y"] * 1e3, f["p_f_lin"] / MPA, f["p_f"] / MPA, color=C_FILM, alpha=0.15, label="동압 $p - p_\\mathrm{lin}$")
        ax.set_xlabel("평면 위치 $s$ (평면 중심 0, 챔버 쪽 +, mm)", fontfamily=KR)
        ax.set_ylabel("압력 (MPa, 절대압)", fontfamily=KR)
        ax.set_title(f"{name} 평면 유막 압력 (크랭크 쪽 → 챔버), {tag}", fontsize=11, fontfamily=KR)
        legend(ax)
        fig.savefig(out / f"{key}_flat_pressure.png", dpi=200, bbox_inches="tight")
        plt.close(fig)

        fig, ax = plt.subplots(figsize=(7.2, 4.0))
        ax.plot(f["y"] * 1e3, f["cum"] * 1e3, color=C_FILM, lw=1.8, label="유막 압력 $p$")
        ax.plot(f["y"] * 1e3, f["cum_lin"] * 1e3, color=C_BASE, lw=1.2, ls="--", label="선형 기저 $p_\\mathrm{lin}$")
        ax.axhline(0.0, color="k", lw=0.6)
        ax.set_xlabel("평면 위치: $O_p$ 위 높이 $y$ (mm)", fontfamily=KR)
        ax.set_ylabel("누적 모멘트 $\\int_{-L_f/2}^{s} dM$ (N·mm)", fontfamily=KR)
        ax.set_title(f"{name} 평면 유막 압력의 $O_p$ 기준 모멘트 누적, {tag}", fontsize=11, fontfamily=KR)
        legend(ax)
        fig.savefig(out / f"{key}_flat_moment_buildup.png", dpi=200, bbox_inches="tight")
        plt.close(fig)

        # schematic: piece outline about O_p, pressure arrows, lines of action
        Op = f["O_p"]
        cn = {kk: (np.array(v) - Op) * 1e3 for kk, v in f["corners"].items()}
        R = f["R"] * 1e3
        ang0 = atan2(cn["face_start"][1], cn["face_start"][0])
        ang1 = atan2(cn["face_end"][1], cn["face_end"][0])
        if ang1 < ang0:
            ang1 += 2 * np.pi
        aa = np.linspace(ang0, ang1, 200)
        fig, ax = plt.subplots(figsize=(7.4, 6.2))
        pts = [np.zeros(2)] + [v for v in cn.values()]
        ax.plot(R * np.cos(aa), R * np.sin(aa), color="k", lw=1.2)
        for a_, b_ in (("face_end", "flat_end"), ("flat_end", "flat_start"), ("flat_start", "face_start")):
            ax.plot([cn[a_][0], cn[b_][0]], [cn[a_][1], cn[b_][1]], color="k", lw=1.2)
        pmax = max(f["p_c"].max(), f["p_f"].max())
        scale = 4.0 / (pmax / MPA)  # mm of arrow per MPa
        idx = np.linspace(0, len(f["beta"]) - 1, 29).astype(int)
        for i, j in enumerate(idx):
            b = f["beta"][j]
            L = f["p_c"][j] / MPA * scale
            nb = np.array([cos(b), sin(b)])
            tail, head = (R + L) * nb, R * nb
            pts.append(tail)
            ax.annotate("", head, tail, arrowprops=dict(arrowstyle="-|>", color=C_FILM, lw=0.9, mutation_scale=7))
            if i % 7 == 3:
                ax.plot([tail[0], 0.0], [tail[1], 0.0], color=C_FILM, lw=0.6, ls=":")
        ax.plot([], [], color=C_FILM, lw=1.0, label="곡면 압력 $p\\,\\mathbf{n}$: 모두 $O_p$ 를 지남 → $M = 0$")
        jdx = np.linspace(0, len(f["s"]) - 1, 21).astype(int)
        u = f["u"]
        xf = float(np.mean([cn["flat_start"][0], cn["flat_end"][0]]))
        for j in jdx:
            L = f["p_f"][j] / MPA * scale
            head = np.array([xf, f["y"][j] * 1e3])
            tail = head - L * u
            pts.append(tail)
            ax.annotate("", head, tail, arrowprops=dict(arrowstyle="-|>", color="#2e8b57", lw=0.9, mutation_scale=7))
        ax.plot([], [], color="#2e8b57", lw=1.0, label="평면 압력 $p\\,\\hat u$")
        # gas strips (uniform pressure)
        for a_, b_ in (("face_start", "land_start"), ("land_end", "face_end")):
            pa, pb = cn[a_], cn[b_]
            t0, t1 = atan2(pa[1], pa[0]), atan2(pb[1], pb[0])
            if t1 < t0:
                t1 += 2 * np.pi
            tt = np.linspace(t0, t1, 30)
            ax.plot(R * np.cos(tt), R * np.sin(tt), color=C_GAS, lw=4, solid_capstyle="butt")
        ax.plot([cn["flat_dry"][0], cn["flat_start" if side > 0 else "flat_end"][0]],
                [cn["flat_dry"][1], cn["flat_start" if side > 0 else "flat_end"][1]], color=C_GAS, lw=4)
        ax.plot([], [], color=C_GAS, lw=4, label="가스 경계 (균일 압력, 별도 항)")
        # resultants
        Fc = f["F_c"]
        fs = 6.0 / max(hypot(*Fc), abs(f["N"]))
        ax.annotate("", (0, 0), (-Fc[0] * fs, -Fc[1] * fs), arrowprops=dict(arrowstyle="-|>", color=C_RES, lw=2.0))
        ax.plot([], [], color=C_RES, lw=2.0, label=f"곡면 합력 $|\\mathbf{{F}}_c|$ = {hypot(*Fc):.0f} N (작용선 $O_p$)")
        yc = f["y_cp"] * 1e3
        Fh = np.array([xf, yc])
        ax.annotate("", Fh + f["N"] * fs * u * 0.0 + np.array([0, 0]), Fh - f["N"] * fs * u,
                    arrowprops=dict(arrowstyle="-|>", color="#8e44ad", lw=2.0))
        ax.plot([xf - 2.5 * u[0], 0.0 + 0.0], [yc, yc], color="#8e44ad", lw=0.8, ls="--")
        ax.plot([0, 0], [0, yc], color="#8e44ad", lw=2.4, alpha=0.6)
        ax.plot([], [], color="#8e44ad", lw=2.0,
                label=f"평면 합력 $N$ = {f['N']:.0f} N, 팔 $y_N$ = {yc:.2f} mm → $M$ = {f['M_f'] * 1e3:.0f} N·mm")
        ax.plot(0, 0, "ko", ms=4)
        ax.text(0.4, -0.9, "$O_p$", fontsize=12)
        pts = np.array(pts)
        ax.set_xlim(pts[:, 0].min() - 0.8, pts[:, 0].max() + 0.8)
        ax.set_ylim(pts[:, 1].min() - 0.8, pts[:, 1].max() + 0.8)
        ax.set_aspect("equal")
        ax.set_xlabel("$x - x_p$ (mm)")
        ax.set_ylabel("$y - y_p$ (mm)")
        ax.set_title(f"{name}: 유막 압력과 $O_p$ 기준 모멘트, {tag}", fontsize=11, fontfamily=KR)
        legend(ax)
        fig.savefig(out / f"{key}_moment_schematic.png", dpi=200, bbox_inches="tight")
        plt.close(fig)

    # journal pressure
    fig, ax = plt.subplots(figsize=(7.2, 4.0))
    ax.plot(jdeg[order], jr["p_mid"][order] / MPA, color=C_FILM, lw=1.8, label="중앙면 압력 $p(\\beta, z=0)$")
    ax.set_xlim(0, 360)
    ax.set_xticks(range(0, 361, 60))
    ax.set_xlabel("크랭크 핀 둘레 위치 (월드 각, 반시계 +, °)", fontfamily=KR)
    ax.set_ylabel("압력 (MPa, 주변압 기준 게이지)", fontfamily=KR)
    ax.set_title(f"크랭크 핀 저널 유막 압력 (Ocvirk), {tag}", fontsize=11, fontfamily=KR)
    legend(ax)
    fig.savefig(out / "roller_journal_pressure.png", dpi=200, bbox_inches="tight")
    plt.close(fig)

    # roller schematic about O_b
    fig, ax = plt.subplots(figsize=(7.6, 7.0))
    rj = JOURNAL_RADIUS_M * 1e3
    tt = np.linspace(0, 2 * np.pi, 400)
    Rr = geometry.rotor_radius_m * 1e3
    ax.plot(Rr * np.cos(tt), Rr * np.sin(tt), color=C_GAS, lw=1.0)
    ax.plot(rj * np.cos(tt), rj * np.sin(tt), color="k", lw=1.2)
    oh = (O_h - O_b) * 1e3
    Rg = geometry.cutout_radius_m * 1e3
    ax.plot(oh[0] + Rg * np.cos(tt), oh[1] + Rg * np.sin(tt), color="k", lw=1.0, ls="-")
    jscale = 5.0 / (jr["p_mid"].max() / MPA)
    for j in range(0, len(jr["beta"]), 30):
        if jr["p_mid"][j] <= 0.02 * jr["p_mid"].max():
            continue
        nb = np.array([cos(jr["world"][j]), sin(jr["world"][j])])
        L = jr["p_mid"][j] / MPA * jscale
        ax.annotate("", rj * nb, (rj - L) * nb, arrowprops=dict(arrowstyle="-|>", color="#2e8b57", lw=0.9, mutation_scale=7))
    ax.plot([], [], color="#2e8b57", lw=1.0, label="저널 압력 (중앙면): 모두 $O_b$ 를 지남 → $M = 0$")
    for side, f in pieces.items():
        idx = np.linspace(0, len(f["beta"]) - 1, 17).astype(int)
        sc = 3.0 / (f["p_c"].max() / MPA)
        for j in idx:
            b = f["beta"][j]
            nb = np.array([cos(b), sin(b)])
            L = f["p_c"][j] / MPA * sc
            base = oh + Rg * nb
            ax.annotate("", base + L * nb, base, arrowprops=dict(arrowstyle="-|>", color=C_FILM, lw=0.9, mutation_scale=7))
    ax.plot([], [], color=C_FILM, lw=1.0, label="홈 면 압력 (두 부시 곡면 유막의 반작용): 모두 $O_h$ 를 지남")
    Fj = jr["F"]
    fsc = 12.0 / max(hypot(*Fj), hypot(*F_groove))
    ax.annotate("", Fj * fsc, (0, 0), arrowprops=dict(arrowstyle="-|>", color="#2e8b57", lw=2.2))
    ax.plot([], [], color="#2e8b57", lw=2.2, label=f"저널 합력 {hypot(*Fj):.0f} N (팔 0)")
    ax.annotate("", oh + F_groove * fsc, oh, arrowprops=dict(arrowstyle="-|>", color=C_RES, lw=2.2))
    # perpendicular from O_b to the groove resultant's line of action
    fhat = F_groove / hypot(*F_groove)
    foot = oh - np.dot(oh, fhat) * fhat
    line = np.stack([oh - 14 * fhat, oh + 14 * fhat])
    ax.plot(line[:, 0], line[:, 1], color=C_RES, lw=0.7, ls="--")
    ax.plot([0, foot[0]], [0, foot[1]], color=C_RES, lw=2.4, alpha=0.6)
    d = hypot(*foot)
    ax.plot([], [], color=C_RES, lw=2.2,
            label=f"홈 압력 합력 {hypot(*F_groove):.0f} N, 팔 {d:.2f} mm → $M$ = {M_groove * 1e3:.0f} N·mm")
    ax.plot([0, oh[0]], [0, oh[1]], color="k", lw=0.8)
    ax.plot([], [], color="k", lw=0.8, label=f"$\\ell_g\\hat n$ ({lever * 1e3:.0f} mm)")
    for pt, txt in (((0, 0), "$O_b$"), (oh, "$O_h$")):
        ax.plot(*pt, "ko", ms=4)
        ax.text(pt[0] + 0.8, pt[1] - 1.6, txt, fontsize=12)
    ax.set_aspect("equal")
    ax.set_xlabel("$x - x_b$ (mm)")
    ax.set_ylabel("$y - y_b$ (mm)")
    ax.set_title(f"롤러: 유막 압력과 $O_b$ 기준 모멘트, {tag}", fontsize=11, fontfamily=KR)
    legend(ax)
    fig.savefig(out / "roller_moment_schematic.png", dpi=200, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    main()
