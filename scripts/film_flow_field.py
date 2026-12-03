"""Velocity field inside the four bush films over one revolution, drawn large across the gap.

    PYTHONPATH=src python scripts/film_flow_field.py probe 2700   # orbit + film-solver inputs
    PYTHONPATH=src python scripts/film_flow_field.py draw 2700    # figures, GIFs, .dat

``probe`` integrates the production orbit (``mochi.film9.io.PRODUCTION``) at one speed with a
``film_probe`` -- the exact arguments the coupled orbit handed the film solvers at every
sampled crank angle (as ``scripts/export_cavitation_study.py``) -- and pickles them.

``draw`` re-solves each film through the same production wrappers with ``return_field=True``
and rebuilds the lubrication velocity profile across the gap from the solved pressure,

    u(x, y) = U_w y/h - (1/(2 mu)) dp/dx y (h - y),     0 <= y <= h,

in the frame of the bush piece (the piece wall at y = 0 is at rest):

* flat film: the vane passes the pad at U_w = -v (v the pad's slide along the vane), x = s;
* curved film: the groove passes the piece at U_w = r (dphi/dt - dphi_k/dt), x = r beta.

Both are drawn on the piece-local axis with +x toward the chamber end (the chamber-side opening of
the curved face, the outer end of the flat), so the left end opens to the crank side and the right
end to the piece's own chamber on both pieces. The flux per unit axial width at each end,
q = U_w h/2 - h^3/(12 mu) dp/dx, says which way the oil leaves: q > 0 into the chamber.
Outputs (``results/film_flow/<rpm>rpm/``): one GIF per film (velocity colour + profiles), the
end flux against crank angle per film, and Tecplot .dat beside each.
"""

from __future__ import annotations

import pickle
import sys
import time
from dataclasses import replace
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src")]

from mochi.common.chamber import (  # noqa: E402
    DISCHARGE_PORT_PRESSURE_PA,
    RECESS_PRESSURE_PA,
    SUCTION_PORT_PRESSURE_PA,
    build_cycle_trace,
)
from mochi.common.films import LUBRICANT_VISCOSITY_PA_S, full_flat_contact_length_m  # noqa: E402
from mochi.common.geometry import RotaryGeometry, SwingBush  # noqa: E402
from mochi.film9.dynamics import (  # noqa: E402
    _curved_film_on_piece,
    _flat_film_on_piece,
    integrate_rotor_bush_orbit,
)
from mochi.film9.io import (  # noqa: E402
    PRODUCTION,
    Zone,
    physics_fingerprint,
    point_zone,
    write_dat,
)

CACHE = ROOT / "results" / "cache" / "film_flow"
OUT = ROOT / "results" / "film_flow"
NY = 21  # points across the gap
#: crank-side pressure of the run; ``--recess-gauge`` (last argument) takes the 16
#: kgf/cm^2 reading as gauge (mochi.common.rig_conditions.RECESS_KGF_A, 1.670 MPa) instead of the
#: production 16 kgf/cm^2A, and keeps that run's cache and figures under their own name
CASE = {"recess_pa": RECESS_PRESSURE_PA, "tag": ""}


def _cache(rpm: int) -> Path:
    return CACHE / f"probe_{rpm}rpm{CASE['tag']}.pkl"


def _out(rpm: int) -> Path:
    return OUT / f"{rpm}rpm{CASE['tag']}"


def probe(rpm: int) -> Path:
    geometry = replace(RotaryGeometry.default(), frequency_hz=rpm / 60.0)
    records: list[dict] = []
    t0 = time.perf_counter()
    integrate_rotor_bush_orbit(
        geometry,
        trace=build_cycle_trace(geometry),
        film_probe=records.append,
        recess_pressure_pa=CASE["recess_pa"],
        **PRODUCTION,
    )
    CACHE.mkdir(parents=True, exist_ok=True)
    path = _cache(rpm)
    path.write_bytes(
        pickle.dumps(
            {
                "records": records,
                "fingerprint": physics_fingerprint(),
                "rpm": rpm,
                "recess_pa": CASE["recess_pa"],
            }
        )
    )
    print(f"{rpm} rpm: {time.perf_counter() - t0:.0f} s, {len(records)} piece-states -> {path}")
    return path


def _states(rpm: int) -> tuple[list[dict], str]:
    blob = pickle.loads((_cache(rpm)).read_bytes())
    if blob["fingerprint"] != physics_fingerprint():
        raise SystemExit(f"{_cache(rpm).name} is from physics {blob['fingerprint']}: probe again")
    return blob["records"], blob["fingerprint"]


def flat_field(st: dict) -> dict:
    """Flat pad, piece frame: x = s (mm on the 11.94 mm flat, + toward the chamber end)."""

    f = _flat_film_on_piece(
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
    x = f.position_m  # from the flat centre (records before 2026-12-03: wetted-pad centre)
    return {
        "x": x,
        "h": f.film_m,
        "p": f.pressure_pa,
        "U": -st["slide_speed"],  # the vane past the pad
        "p_rec": st["pressure_start_pa"],
        "p_ch": st["pressure_end_pa"],
        "floor": st["cavitation_pressure_pa"],
        # to the flat centre: 0 since 2026-12-03 (pad_centre recorded), else the dry half
        "shift": 0.0 if "pad_centre" in st else 0.5 * max(FULL_FLAT_M - st["length"], 0.0),
    }


def curved_field(st: dict, side: float) -> dict:
    """Curved film, piece frame: x = r beta_bush (mm, + toward the chamber = the chamber)."""

    f = _curved_film_on_piece(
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
    r = st["radius"]
    x = side * r * (f.beta_rad - st["piece_center"])  # chamber-side opening-positive on both pieces
    order = np.argsort(x)
    # IN: beta_start is the crank-side channel; OUT: it is the chamber (mirror)
    p_rec, p_ch = (
        (st["pressure_start_pa"], st["pressure_end_pa"])
        if side > 0
        else (st["pressure_end_pa"], st["pressure_start_pa"])
    )
    return {
        "x": x[order],
        "h": f.film_m[order],
        "p": f.pressure_pa[order],
        "U": side * r * st["shear_speed"],  # groove past the piece, + toward the chamber
        "p_rec": p_rec,
        "p_ch": p_ch,
        "floor": st["cavitation_pressure_pa"],
        "shift": 0.0,
    }


def velocity(fd: dict, mu: float = LUBRICANT_VISCOSITY_PA_S) -> dict:
    """u(x, y) across the gap, the flux q(x) and its Couette / pressure-driven parts."""

    x, h, p = fd["x"], fd["h"], fd["p"]
    dpdx = np.gradient(p, x)
    eta = np.linspace(0.0, 1.0, NY)
    u = (
        fd["U"] * eta[None, :]
        - dpdx[:, None] * h[:, None] ** 2 / (2 * mu) * (eta * (1 - eta))[None, :]
    )
    q_c = 0.5 * fd["U"] * h
    q_p = -(h**3) / (12 * mu) * dpdx
    return dict(fd, eta=eta, u=u, dpdx=dpdx, q_c=q_c, q_p=q_p, q=q_c + q_p)


FULL_FLAT_M = full_flat_contact_length_m(SwingBush())  # straight flat, fillet to fillet
HALF_ARC_RAD = SwingBush().half_arc_rad()  # piece cylindrical face
FILMS = (
    ("in_flat", 1.0, "flat", "흡입 부시 평면 막 (부시 ↔ 베인)"),
    ("in_curved", 1.0, "curved", "흡입 부시 곡면 막 (부시 ↔ 그루브)"),
    ("out_flat", -1.0, "flat", "토출 부시 평면 막 (부시 ↔ 베인)"),
    ("out_curved", -1.0, "curved", "토출 부시 곡면 막 (부시 ↔ 그루브)"),
)


def draw(rpm: int) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from PIL import Image

    plt.rcParams["font.family"] = ["Arial", "Malgun Gothic"]
    plt.rcParams["mathtext.fontset"] = "stix"
    plt.rcParams["axes.unicode_minus"] = False
    records, fp = _states(rpm)
    out = _out(rpm)
    out.mkdir(parents=True, exist_ok=True)
    by_side: dict[float, dict[str, dict]] = {1.0: {}, -1.0: {}}
    for r in records:  # one per angle; the probe revolution is the last one
        by_side[r["side"]][f"{np.degrees(r['theta_rad']) % 360:.6f}"] = r
    flux_rows = {}
    for name, side, kind, label in FILMS:
        recs = sorted(by_side[side].values(), key=lambda r: np.degrees(r["theta_rad"]) % 360)
        th = np.array([np.degrees(r["theta_rad"]) % 360 for r in recs])
        fields = [
            velocity(flat_field(r["flat"]) if kind == "flat" else curved_field(r["curved"], side))
            for r in recs
        ]
        # colour range: the typical frame, not the few-degree spike near theta = 0 (extend)
        umax = float(np.percentile([np.abs(f["u"]).max() for f in fields], 75))
        hmax = float(max(f["h"].max() for f in fields)) * 1e6
        if kind == "flat":
            xlim = (-0.5 * FULL_FLAT_M * 1e3, 0.5 * FULL_FLAT_M * 1e3)
        else:
            r0 = recs[0]["curved"]["radius"]
            xlim = (-r0 * HALF_ARC_RAD * 1e3, r0 * HALF_ARC_RAD * 1e3)
        frames, zones = [], []
        cmap = plt.get_cmap("RdBu_r")
        for k, (t, f) in enumerate(zip(th, fields, strict=True)):
            xm = (f["x"] + f["shift"]) * 1e3
            ym = f["h"][:, None] * f["eta"][None, :] * 1e6
            fig = plt.figure(figsize=(10.0, 4.4), dpi=100)
            ax = fig.add_axes([0.10, 0.14, 0.77, 0.58])
            cax = fig.add_axes([0.89, 0.14, 0.015, 0.58])
            ax.axvspan(xlim[0], xm[0], color="#e3e3e3", lw=0)
            ax.axvspan(xm[-1], xlim[1], color="#e3e3e3", lw=0)
            mesh = ax.pcolormesh(
                np.repeat(xm[:, None], NY, 1),
                ym,
                f["u"],
                cmap=cmap,
                vmin=-umax,
                vmax=umax,
                shading="gouraud",
            )
            ax.plot(xm, f["h"] * 1e6, "k-", lw=1.0)
            ax.axhline(0.0, color="k", lw=1.5)
            # velocity profiles at 9 stations, arrows along x scaled to 6 % of the axis
            idx = np.linspace(2, len(xm) - 3, 9).astype(int)
            scale = 0.06 * (xlim[1] - xlim[0]) / umax
            for i in idx:
                ys = f["eta"][::2] * f["h"][i] * 1e6
                us = f["u"][i, ::2] * scale
                ax.plot(xm[i] + f["u"][i] * scale, f["eta"] * f["h"][i] * 1e6, "k-", lw=0.7)
                ax.plot([xm[i], xm[i]], [0, f["h"][i] * 1e6], color="k", lw=0.4, ls=":")
                for y0, du in zip(ys[1:-1], us[1:-1], strict=True):
                    if abs(du) > 1e-3 * (xlim[1] - xlim[0]):
                        ax.annotate(
                            "",
                            (xm[i] + du, y0),
                            (xm[i], y0),
                            arrowprops={
                                "arrowstyle": "-|>",
                                "lw": 0.6,
                                "color": "k",
                                "mutation_scale": 6,
                            },
                        )
            ax.set_xlim(*xlim)
            ax.set_ylim(-0.04 * hmax, 1.08 * hmax)
            ax.set_xlabel(
                ("s" if kind == "flat" else "부시 곡면 호 길이 rβ")
                + " (mm)   ← 크랭크 쪽 | 챔버 쪽 →"
            )
            ax.set_ylabel("간극 방향 y (µm)\n(0 = 부시 면)")
            cb = fig.colorbar(mesh, cax=cax, extend="both")
            cb.set_label("u (m/s), + = 챔버 쪽")
            dp = (f["p_rec"] - f["p_ch"]) / 1e6

            def arrow(q):
                return "→ 챔버" if q > 0 else "→ 크랭크 쪽"

            fig.text(
                0.07,
                0.94,
                f"{label}   {rpm} rpm   크랭크각 θ = {t:5.1f}°",
                fontsize=12,
                weight="bold",
            )
            fig.text(
                0.07,
                0.87,
                f"크랭크 쪽 {f['p_rec'] / 1e6:.3f} MPa,  챔버 {f['p_ch'] / 1e6:.3f} MPa,  "
                f"차 {dp:+.3f} MPa;   벽 속도 U = {f['U']:+.3f} m/s (상대면, 부시 기준);   "
                f"막 압력 {f['p'].min() / 1e6:.2f}–{f['p'].max() / 1e6:.2f} MPa",
                fontsize=9.5,
            )
            fig.text(
                0.07,
                0.80,
                f"단위 폭 유량 q (mm²/s):  크랭크 쪽 끝 {f['q'][0] * 1e6:+.2f} "
                f"(Couette {f['q_c'][0] * 1e6:+.2f}, 압력 {f['q_p'][0] * 1e6:+.2f}) "
                f"{arrow(f['q'][0])};"
                f"   챔버 끝 {f['q'][-1] * 1e6:+.2f} (Couette {f['q_c'][-1] * 1e6:+.2f}, "
                f"압력 {f['q_p'][-1] * 1e6:+.2f}) {arrow(f['q'][-1])}",
                fontsize=9.5,
            )
            frame = out / name / f"frame_{k:03d}.png"
            frame.parent.mkdir(exist_ok=True)
            fig.savefig(frame)
            plt.close(fig)
            frames.append(frame)
            ii = np.repeat(xm[:, None], NY, 1)
            zones.append(
                Zone(
                    title=f"theta={t:.1f}deg",
                    columns=tuple(
                        a.flatten(order="F")
                        for a in (
                            ii,
                            ym,
                            f["u"],
                            np.repeat(f["p"][:, None] / 1e6, NY, 1),
                            np.repeat(f["q"][:, None] * 1e6, NY, 1),
                        )
                    ),
                    dims=(len(xm), NY),
                    strand_id=1,
                    solution_time=float(t),
                )
            )
        ims = [Image.open(p).convert("RGB") for p in frames]
        pal = ims[0].quantize(colors=160, method=Image.Quantize.MEDIANCUT)
        ims = [im.quantize(palette=pal, dither=Image.Dither.NONE) for im in ims]
        ims[0].save(out / f"{name}.gif", save_all=True, append_images=ims[1:], duration=120, loop=0)
        write_dat(
            out / f"{name}.dat",
            ["x_mm", "y_um", "u_m_s", "p_MPa", "q_mm2_s"],
            zones,
            title=f"{label}: velocity across the gap, piece frame, {rpm} rpm, physics {fp}; "
            "x + toward the chamber end, y = 0 on the bush face",
        )
        flux_rows[name] = (
            th,
            np.array([f["q"][0] for f in fields]) * 1e6,
            np.array([f["q"][-1] for f in fields]) * 1e6,
            np.array([f["q_c"][0] for f in fields]) * 1e6,
            np.array([f["q_p"][0] for f in fields]) * 1e6,
            np.array([f["q_c"][-1] for f in fields]) * 1e6,
            np.array([f["q_p"][-1] for f in fields]) * 1e6,
            np.array([(f["p_rec"] - f["p_ch"]) / 1e6 for f in fields]),
            np.array([f["U"] for f in fields]),
        )
    for name, _, _, label in FILMS:
        th, q0, q1, qc0, qp0, qc1, qp1, dp, uw = flux_rows[name]
        fig, ax = plt.subplots(figsize=(7.0, 3.4), dpi=120)
        ax.axhline(0, color="k", lw=0.6)
        ax.plot(th, q1, "-", color="#c0392b", lw=1.6, label="q 챔버 끝 (합)")
        ax.plot(th, qc1, "--", color="#c0392b", lw=0.9, label="챔버 끝 Couette")
        ax.plot(th, qp1, ":", color="#c0392b", lw=1.2, label="챔버 끝 압력 구동")
        ax.plot(th, q0, "-", color="#1f6fb4", lw=1.6, label="q 크랭크 쪽 끝 (합)")
        ax.set_xlim(0, 360)
        ax.set_xticks(range(0, 361, 60))
        lo, hi = np.percentile(np.r_[q0, q1, qc1, qp1], [2, 98])
        pad = 0.15 * (hi - lo)
        ax.set_ylim(lo - pad, hi + pad)
        big = np.r_[q0, q1]
        k = int(np.argmax(np.abs(big)))
        if not lo - pad <= big[k] <= hi + pad:  # a spike off the axis: say so above it
            ax.set_title(
                f"축 밖: θ = {th[k % len(th)]:.0f}° 에서 {big[k]:+.0f} mm²/s",
                fontsize=9,
                loc="left",
            )
        ax.set_xlabel("크랭크각 θ (°)")
        ax.set_ylabel("단위 폭 유량 q (mm²/s)\n+ = 챔버 쪽으로")
        ax.legend(loc="center left", bbox_to_anchor=(1.01, 0.5), frameon=False, fontsize=8.5)
        fig.tight_layout()
        fig.savefig(out / f"{name}_end_flux.png")
        plt.close(fig)
        write_dat(
            out / f"{name}_end_flux.dat",
            [
                "theta_deg",
                "q_recess_end_mm2_s",
                "q_chamber_end_mm2_s",
                "qc_recess_end_mm2_s",
                "qp_recess_end_mm2_s",
                "qc_chamber_end_mm2_s",
                "qp_chamber_end_mm2_s",
                "dp_recess_minus_chamber_MPa",
                "U_wall_m_s",
            ],
            [point_zone(name, [th, q0, q1, qc0, qp0, qc1, qp1, dp, uw])],
            title=f"{label}: flux per unit axial width at the two film ends, + toward the chamber, "
            f"{rpm} rpm, physics {fp}",
        )
        print(
            f"{name}: q_chamber_end median {np.median(q1):+.2f} mm2/s, toward the crank "
            f"{np.mean(q1 < 0) * 100:.0f}% of the cycle; dp {dp.min():+.3f}..{dp.max():+.3f} MPa"
        )
    print(
        f"ports: suction {SUCTION_PORT_PRESSURE_PA / 1e6:.3f}, discharge "
        f"{DISCHARGE_PORT_PRESSURE_PA / 1e6:.3f}, crank side {CASE['recess_pa'] / 1e6:.3f} MPa"
    )
    print(f"wrote {out}")


#: crank-angle windows where the rig footage shows a jet toward the chamber (user 2026-10-29)
JET_WINDOWS = (
    ("out_flat", 0.0, 90.0),
    ("out_curved", 0.0, 90.0),
    ("in_flat", 180.0, 270.0),
    ("in_curved", 180.0, 270.0),
)


def windows(rpm: int) -> None:
    """The drawn frames of each film inside its jet window, as their own GIF + flux table."""

    from PIL import Image

    out = _out(rpm)
    dest = out / "jet_windows"
    dest.mkdir(exist_ok=True)
    for name, lo, hi in JET_WINDOWS:
        rows = [
            [float(v) for v in line.split()]
            for line in (out / f"{name}_end_flux.dat").read_text(encoding="utf-8").splitlines()
            if line[:1].isdigit() or line[:1] == "-"
        ]
        th = np.array([r[0] for r in rows])
        keep = np.flatnonzero((th >= lo) & (th <= hi))
        ims = [Image.open(out / name / f"frame_{k:03d}.png").convert("RGB") for k in keep]
        pal = ims[0].quantize(colors=160, method=Image.Quantize.MEDIANCUT)
        ims = [im.quantize(palette=pal, dither=Image.Dither.NONE) for im in ims]
        gif = dest / f"{name}_{lo:03.0f}-{hi:03.0f}deg.gif"
        ims[0].save(gif, save_all=True, append_images=ims[1:], duration=200, loop=0)
        q_rec = np.array([rows[k][1] for k in keep])
        q_ch = np.array([rows[k][2] for k in keep])
        print(
            f"{gif.name}: {len(keep)} frames, theta {th[keep[0]]:.1f}-{th[keep[-1]]:.1f}; "
            f"chamber-end q {q_ch.min():+.2f}..{q_ch.max():+.2f} mm2/s "
            f"(toward chamber {np.mean(q_ch > 0) * 100:.0f}%), "
            f"crank-end q {q_rec.min():+.2f}..{q_rec.max():+.2f}"
        )


def massflow(rpm: int) -> None:
    """Oil mass flow out of the chamber end of each film in its jet window: m = rho q H."""

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    from mochi.common.oil import OIL, OIL_TEMPERATURE_C, density_kg_m3

    plt.rcParams["font.family"] = ["Arial", "Malgun Gothic"]
    plt.rcParams["axes.unicode_minus"] = False
    rho = density_kg_m3(OIL_TEMPERATURE_C, OIL)
    records, fp = _states(rpm)
    height = {"flat": records[0]["flat"]["height"], "curved": records[0]["curved"]["height"]}
    out = _out(rpm)
    dest = out / "jet_windows"
    dest.mkdir(exist_ok=True)
    for name, lo, hi in JET_WINDOWS:
        rows = np.array(
            [
                [float(v) for v in line.split()]
                for line in (out / f"{name}_end_flux.dat").read_text(encoding="utf-8").splitlines()
                if line[:1].isdigit() or line[:1] == "-"
            ]
        )
        th = rows[:, 0]
        sel = (th >= lo) & (th <= hi)
        th, q = th[sel], rows[sel, 2] * 1e-6  # m^2/s at the chamber end
        mdot = rho * q * height[name.split("_")[1]] * 1e6  # mg/s, + toward the chamber
        fig, ax = plt.subplots(figsize=(7.0, 3.4), dpi=120)
        ax.bar(th, mdot, width=1.6, color=np.where(mdot > 0, "#c0392b", "#1f6fb4"))
        ax.axhline(0, color="k", lw=0.7)
        ax.set_xlim(lo, hi)
        ax.set_xticks(np.arange(lo, hi + 1, 15))
        typical = np.percentile(np.abs(mdot), 90)
        lim = max(1.3 * typical, 1e-3)
        ax.set_ylim(-lim, lim)
        k = int(np.argmax(np.abs(mdot)))
        if abs(mdot[k]) > lim:  # spike off the axis: say so above the plot
            ax.set_title(
                f"축 밖: θ = {th[k]:.0f}° 에서 {mdot[k]:+.0f} mg/s", fontsize=9, loc="left"
            )
        ax.set_xlabel("크랭크각 θ (°)")
        ax.set_ylabel("챔버 끝 오일 질량 유량 (mg/s)\n+ 챔버로 분출 / − 크랭크 쪽")
        fig.tight_layout()
        stem = dest / f"{name}_{lo:03.0f}-{hi:03.0f}deg_mass_flow"
        fig.savefig(stem.with_suffix(".png"))
        plt.close(fig)
        write_dat(
            stem.with_suffix(".dat"),
            ["theta_deg", "mdot_chamber_end_mg_s", "q_chamber_end_mm2_s"],
            [point_zone(name, [th, mdot, q * 1e6])],
            title=f"{name}: oil mass flow out of the chamber end (+ into the chamber), "
            f"rho {rho:.1f} kg/m3 (POE VG32, {OIL_TEMPERATURE_C:g} degC), H "
            f"{height[name.split('_')[1]] * 1e3:.3f} mm, {rpm} rpm, physics {fp}",
        )
        into = mdot > 0
        print(
            f"{name} {lo:.0f}-{hi:.0f}: into chamber {into.mean() * 100:.0f}% of frames; "
            f"median {np.median(mdot):+.2f} mg/s, range {mdot.min():+.1f}..{mdot.max():+.1f}; "
            f"net over window {np.trapezoid(mdot, np.radians(th)) / (2 * np.pi * rpm / 60):+.4f} mg"
        )
    print(f"rho {rho:.1f} kg/m3")


def pressure(rpm: int) -> None:
    """Chamber pressure each piece's films saw against crank angle, with the crank side (crank
    side) pressure in black: the boundary pressures of the probe records."""

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams["font.family"] = ["Arial", "Malgun Gothic"]
    plt.rcParams["axes.unicode_minus"] = False
    records, fp = _states(rpm)
    by_side: dict[float, dict[str, dict]] = {1.0: {}, -1.0: {}}
    for r in records:
        by_side[r["side"]][f"{np.degrees(r['theta_rad']) % 360:.6f}"] = r
    cols = {}
    for side in (1.0, -1.0):
        recs = sorted(by_side[side].values(), key=lambda r: np.degrees(r["theta_rad"]) % 360)
        cols[side] = (
            np.array([np.degrees(r["theta_rad"]) % 360 for r in recs]),
            np.array([r["flat"]["pressure_end_pa"] for r in recs]) * 1e-6,
            np.array([r["flat"]["pressure_start_pa"] for r in recs]) * 1e-6,
        )
    fig, ax = plt.subplots(figsize=(7.5, 3.8), dpi=120)
    ax.plot(*cols[-1.0][:2], color="#c0392b", lw=1.4, label="토출부 챔버")
    ax.plot(*cols[1.0][:2], color="#1f6fb4", lw=1.4, label="흡입부 챔버")
    ax.plot(cols[1.0][0], cols[1.0][2], color="k", lw=1.4, label="크랭크축 쪽 중앙")
    ax.set_xlim(0, 360)
    ax.set_xticks(range(0, 361, 45))
    ax.set_xlabel("크랭크각 θ (°)")
    ax.set_ylabel("압력 (MPa, 절대압)")
    ax.grid(alpha=0.3)
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.01), ncol=3, frameon=False, fontsize=9)
    fig.tight_layout()
    dest = _out(rpm)
    fig.savefig(dest / "chamber_pressure.png")
    plt.close(fig)
    write_dat(
        dest / "chamber_pressure.dat",
        ["theta_deg", "p_chamber_MPa", "p_recess_MPa"],
        [
            point_zone("discharge_side", list(cols[-1.0])),
            point_zone("suction_side", list(cols[1.0])),
        ],
        title=f"Chamber pressure at each bush piece's chamber end and crank side "
        f"pressure, absolute, as handed to the film solvers, {rpm} rpm, physics {fp}",
    )
    for side, name in ((-1.0, "discharge"), (1.0, "suction")):
        th, pc, pr = cols[side]
        print(
            f"{name}: chamber {pc.min():.3f}..{pc.max():.3f} MPa "
            f"(max at {th[pc.argmax()]:.0f} deg), crank side {pr.min():.3f}..{pr.max():.3f}"
        )


def jets(rpm: int) -> None:
    """The mechanism (cylinder, vane, rotor, both bush pieces) over one revolution with an arrow
    at each film's chamber end: direction and size of the oil mass flow there (+ into the
    chamber = arrow out of the gap). Poses: the production orbit of bench/truth.py (same physics
    as the probe); flow: the films' end_flux.dat."""

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Circle, FancyArrow, Polygon
    from PIL import Image

    sys.path.insert(0, str(ROOT))
    from bench import truth as T
    from mochi.common.oil import OIL, OIL_TEMPERATURE_C, density_kg_m3

    plt.rcParams["font.family"] = ["Arial", "Malgun Gothic"]
    plt.rcParams["axes.unicode_minus"] = False
    T.select_orbit(rpm)
    if str(np.load(T.orbit_path(rpm))["fingerprint"]) != physics_fingerprint():
        raise SystemExit(f"{T.orbit_path(rpm).name} is from another physics: rerun the sweep")
    rho = density_kg_m3(OIL_TEMPERATURE_C, OIL)
    records, fp = _states(rpm)
    out = _out(rpm)
    dest = out / "jet_arrows"
    (dest / "frames").mkdir(parents=True, exist_ok=True)
    bush = SwingBush()
    corner_y = float(T.OUTLINES["BS"][:, 1].max())  # flat ends at +-corner_y (mm)
    r_mm, half = bush.piece_outer_radius_m * 1e3, bush.half_arc_rad()
    # chamber end (+y in the piece frame, toward the groove chamber-side opening) and the outward
    # direction
    ends = {}
    for name, side, kind, _ in FILMS:
        if kind == "flat":
            p, d = (side * bush.flat_offset_m * 1e3, corner_y), (0.0, 1.0)
        else:
            p = (side * r_mm * np.cos(half), r_mm * np.sin(half))
            d = (-side * np.sin(half), np.cos(half))
        ends[name] = (np.array(p), np.array(d))
    flows = {}
    for name, _, kind, _ in FILMS:
        rows = np.array(
            [
                [float(v) for v in line.split()]
                for line in (out / f"{name}_end_flux.dat").read_text(encoding="utf-8").splitlines()
                if line[:1].isdigit() or line[:1] == "-"
            ]
        )
        height = records[0][kind]["height"]
        flows[name] = (rows[:, 0], rho * rows[:, 2] * 1e-6 * height * 1e6)  # deg, mg/s
    th = flows["in_flat"][0]
    frames = T.orbit_frames_at(np.radians(th))
    ref, lmax = 15.0, 3.0  # mg/s at full arrow length, mm
    zoom = 9.0  # half width of the view that follows the groove (mm)

    def bodies(ax, fr) -> None:
        ax.add_patch(Circle((0, 0), T.R_CYL, fc="#f4f4f4", ec="k", lw=1.0))
        ax.add_patch(Polygon(T.OUTLINES["F"], fc="#9aa5b1", ec="k", lw=0.8))
        ax.add_patch(Polygon(fr.poses["C"].to_world(T.OUTLINES["C"]), fc="#d9d2c3", ec="k", lw=0.8))
        for key in ("BS", "BD"):
            ax.add_patch(
                Polygon(fr.poses[key].to_world(T.OUTLINES[key]), fc="#e8c37a", ec="k", lw=0.8)
            )
        ax.set_aspect("equal")
        ax.axis("off")

    gif, table = [], []
    for k, (t, fr) in enumerate(zip(th, frames, strict=True)):
        fig = plt.figure(figsize=(6.0, 6.0), dpi=100)
        ax = fig.add_axes([0, 0, 1, 1])
        bodies(ax, fr)
        og = T.groove_centre(fr.poses["C"])
        row = [float(t)]
        for name, side, _, _ in FILMS:
            pose = fr.poses["BS" if side > 0 else "BD"]
            p, d = ends[name]
            pw = pose.to_world(p[None])[0]
            dw = pose.to_world(d[None])[0] - pose.to_world(np.zeros((1, 2)))[0]
            m = float(flows[name][1][k])
            row.append(m)
            length = lmax * min(1.0, np.sqrt(abs(m) / ref))
            col = "#c0392b" if m > 0 else "#1f6fb4"
            if length > 0.15:
                start = pw if m > 0 else pw + dw * length
                ax.add_patch(
                    FancyArrow(
                        *start,
                        *(dw * length * np.sign(m)),
                        width=0.12 if abs(m) < ref else 0.25,
                        head_width=0.6,
                        head_length=0.5,
                        length_includes_head=True,
                        color=col,
                        zorder=5,
                    )
                )
        table.append(row)
        ax.set_xlim(og[0] - zoom, og[0] + zoom)
        # above O_h (the chamber-side opening), not past the bore
        top = min(og[1] + zoom + 3, T.R_CYL + 0.2)
        ax.set_ylim(top - 2 * zoom, top)
        png = dest / "frames" / f"frame_{k:03d}.png"
        fig.savefig(png)
        plt.close(fig)
        gif.append(Image.open(png).convert("P", palette=Image.ADAPTIVE))
    gif[0].save(dest / "jet_arrows.gif", save_all=True, append_images=gif[1:], duration=120, loop=0)
    table = np.array(table)
    write_dat(
        dest / "jet_arrows.dat",
        ["theta_deg"] + [f"mdot_{n}_chamber_end_mg_s" for n, *_ in FILMS],
        [point_zone("chamber_end_mass_flow", list(table.T))],
        title=f"Oil mass flow out of each film's chamber end (+ into the chamber) drawn as the "
        f"arrows of jet_arrows.gif; rho {rho:.1f} kg/m3, crank side {CASE['recess_pa'] / 1e6:.3f} "
        f"MPa, {rpm} rpm, physics {fp}",
    )
    print(f"wrote {dest}")


if __name__ == "__main__":
    job, rpm = sys.argv[1], int(sys.argv[2])
    if sys.argv[-1] == "--recess-gauge":
        from mochi.common.chamber import KGF_PER_CM2_PA
        from mochi.common.rig_conditions import RECESS_KGF_A

        CASE.update(recess_pa=RECESS_KGF_A * KGF_PER_CM2_PA, tag="_recess_gauge")
    if job == "pressure":
        pressure(rpm)
    elif job == "jets":
        jets(rpm)
    elif job == "probe":
        probe(rpm)
    elif job == "windows":
        windows(rpm)
    elif job == "massflow":
        massflow(rpm)
    else:
        draw(rpm)
