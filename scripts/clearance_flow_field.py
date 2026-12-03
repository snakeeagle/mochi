"""Oil flow direction and velocity field in the four bush films over one revolution, per case.

    PYTHONPATH=src python scripts/clearance_flow_field.py probe seer_a_3600rpm_dig000
    PYTHONPATH=src python scripts/clearance_flow_field.py draw  seer_a_3600rpm_dig000

``probe`` reruns one case of ``scripts/run_clearance_study.py`` (same bush, piece mass,
port and crank-side pressures, polytropic exponent, film grids ``SETTINGS``) with a
``film_probe``: the exact arguments the coupled orbit handed the film solvers at every sampled
crank angle of the last revolution. The probe run's orbit is saved beside them.

``draw`` re-solves each film with ``return_field=True`` through ``scripts/film_flow_field.py``
(the same production wrappers) and rebuilds the lubrication velocity across the gap,

    u(x, y) = U_w y/h - (1/(2 mu)) dp/dx y (h - y),       q = U_w h/2 - h^3/(12 mu) dp/dx,

in the piece frame, +x toward the piece's own chamber (the crank side at the other end). One GIF
per case: the mechanism near the groove with an arrow at both ends of every film (direction
and size of the oil mass flow rho q H there), the four velocity fields, and the chamber-end
mass flow against crank angle. Tecplot .dat: the fields and the end flows.

Outputs: ``results/clearance_study/flow_field/<case>/``.
"""

from __future__ import annotations

import pickle
import sys
import time
from dataclasses import fields, replace
from math import atan2, sqrt
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "scripts"), str(ROOT)]

import film_flow_field as fff  # noqa: E402
import run_clearance_study as rcs  # noqa: E402

from mochi.common.chamber import build_cycle_trace  # noqa: E402
from mochi.common.geometry import RotaryGeometry, SwingBush  # noqa: E402
from mochi.common.rigid_body import BUSH_PIECE_MASS_KG  # noqa: E402
from mochi.film9.dynamics import integrate_rotor_bush_orbit  # noqa: E402
from mochi.film9.io import Zone, physics_fingerprint, point_zone, write_dat  # noqa: E402

OUT = ROOT / "results" / "clearance_study" / "flow_field"
FILMS = (  # name, side, kind, panel label
    ("in_curved", 1.0, "curved", "흡입 부시 곡면 막 (부시–그루브)"),
    ("in_flat", 1.0, "flat", "흡입 부시 평면 막 (부시–베인)"),
    ("out_curved", -1.0, "curved", "토출 부시 곡면 막 (부시–그루브)"),
    ("out_flat", -1.0, "flat", "토출 부시 평면 막 (부시–베인)"),
)


def _case(name: str) -> tuple[rcs.Condition, int, float, SwingBush]:
    key, rpm, dig = rcs.all_cases()[name]
    return rcs.CONDITIONS[key], rpm, dig, rcs.dug_bush(dig)


def grid_dir(name: str, n_s: int, n_beta: int) -> Path:
    """Probe folder of a grid-convergence run (flat ``n_s`` x curved ``n_beta`` nodes)."""

    return OUT / "grid" / f"{name}_ns{n_s:03d}_nb{n_beta:03d}"


def probe(name: str, n_s: int | None = None, n_beta: int | None = None) -> Path:
    """Probe one case; with ``n_s`` / ``n_beta`` the film grids are overridden and the run goes
    to ``grid_dir`` (the production grid stays in ``OUT / name``)."""

    cond, rpm, dig, bush = _case(name)
    settings = dict(rcs.SETTINGS)  # the study's film grids
    if n_s is not None or n_beta is not None:
        settings.update(n_s=n_s or settings["n_s"], n_beta=n_beta or settings["n_beta"])
        out = grid_dir(name, settings["n_s"], settings["n_beta"])
    else:
        out = OUT / name
    geometry = replace(RotaryGeometry.default(), frequency_hz=rpm / 60.0)
    mass = BUSH_PIECE_MASS_KG * rcs.piece_area_m2(bush) / rcs.piece_area_m2(SwingBush())
    records: list[dict] = []
    t0 = time.perf_counter()
    orbit = integrate_rotor_bush_orbit(
        geometry,
        trace=build_cycle_trace(geometry, bush=bush),
        bush=bush,
        piece_mass_kg=mass,
        recess_pressure_pa=cond.recess_pa,
        suction_port_pressure_pa=cond.suction_pa,
        discharge_port_pressure_pa=cond.discharge_pa,
        polytropic_exponent=cond.polytropic_exponent,
        film_probe=records.append,
        **settings,
    )
    out.mkdir(parents=True, exist_ok=True)
    rec = {
        f.name: np.asarray(getattr(orbit, f.name), dtype=float)
        for f in fields(orbit)
        if not isinstance(getattr(orbit, f.name), dict) and getattr(orbit, f.name) is not None
    }
    np.savez(out / "probe_orbit.npz", **rec)
    (out / "probe.pkl").write_bytes(
        pickle.dumps(
            {
                "records": records,
                "fingerprint": physics_fingerprint(),
                "case": name,
                "n_s": settings["n_s"],
                "n_beta": settings["n_beta"],
            }
        )
    )
    print(f"{name}: {time.perf_counter() - t0:.0f} s, {len(records)} piece-states")
    return out


# --- geometry for the mechanism panel (the case's own, possibly dug, bush) -----------------


def piece_outline(bush: SwingBush, side: float) -> np.ndarray:
    """Piece outline in its own frame (mm), as ``mochi.common.geometry.bush_piece_outline_mm``."""

    r, f, half = bush.piece_outer_radius_m, bush.fillet_radius_m, bush.half_arc_rad()
    cx = bush.flat_offset_m + f
    cy = sqrt((r - f) ** 2 - cx**2)
    a0 = atan2(r * np.sin(half) - cy, r * np.cos(half) - cx)
    pts = [(side * r * np.cos(a), r * np.sin(a)) for a in np.linspace(-half, half, 41)]
    pts += [
        (side * (cx + f * np.cos(a)), cy + f * np.sin(a)) for a in np.linspace(a0, np.pi, 9)[1:]
    ]
    pts += [(side * bush.flat_offset_m, cy), (side * bush.flat_offset_m, -cy)]
    pts += [
        (side * (cx + f * np.cos(a)), -cy + f * np.sin(a))
        for a in np.linspace(np.pi, 2 * np.pi - a0, 9)[1:]
    ]
    return np.array(pts) * 1e3


def film_ends(bush: SwingBush) -> dict[str, tuple[np.ndarray, ...]]:
    """Per film: (crank-end point, chamber-end point, +chamber tangent at each) in mm."""

    r, f = bush.piece_outer_radius_m * 1e3, bush.fillet_radius_m * 1e3
    half = bush.half_arc_rad()
    cy = sqrt((r - f) ** 2 - (bush.flat_offset_m * 1e3 + f) ** 2)
    ends = {}
    for name, side, kind, _ in FILMS:
        if kind == "flat":
            x = side * bush.flat_offset_m * 1e3
            up = np.array([0.0, 1.0])
            ends[name] = (np.array([x, -cy]), np.array([x, cy]), up, up)
        else:
            p0 = np.array([side * r * np.cos(half), -r * np.sin(half)])
            p1 = np.array([side * r * np.cos(half), r * np.sin(half)])
            ends[name] = (
                p0,
                p1,
                np.array([side * np.sin(half), np.cos(half)]),
                np.array([-side * np.sin(half), np.cos(half)]),
            )
    return ends


def _fields(records: list[dict]) -> tuple[np.ndarray, dict[str, list[dict]], dict[str, float]]:
    by_side: dict[float, dict[float, dict]] = {1.0: {}, -1.0: {}}
    for r in records:  # one per angle and side; later passes overwrite earlier ones
        by_side[r["side"]][round(float(np.degrees(r["theta_rad"]) % 360), 4)] = r
    th = np.array(sorted(by_side[1.0]))
    out, height = {}, {}
    for name, side, kind, _ in FILMS:
        recs = [by_side[side][t] for t in th]
        height[name] = recs[0][kind]["height"]
        out[name] = [
            fff.velocity(
                fff.flat_field(r["flat"]) if kind == "flat" else fff.curved_field(r["curved"], side)
            )
            for r in recs
        ]
    return th, out, height


def draw(name: str) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Circle, FancyArrow, Polygon
    from PIL import Image

    from bench import truth as T
    from mochi.common.oil import OIL, OIL_TEMPERATURE_C, density_kg_m3

    plt.rcParams["font.family"] = ["Arial", "Malgun Gothic"]
    plt.rcParams["mathtext.fontset"] = "stix"
    plt.rcParams["axes.unicode_minus"] = False
    cond, rpm, dig, bush = _case(name)
    out = OUT / name
    blob = pickle.loads((out / "probe.pkl").read_bytes())
    fp = blob["fingerprint"]
    if fp != physics_fingerprint():
        raise SystemExit(f"{name}: probe is from physics {fp}; probe again")
    th, flds, height = _fields(blob["records"])
    rho = density_kg_m3(OIL_TEMPERATURE_C, OIL)

    # poses from the probe run's own orbit, at the probe angles
    z = np.load(out / "probe_orbit.npz")
    ang = np.round(np.degrees(np.mod(z["crank_angle_rad"], 2 * np.pi)), 4)
    dof = np.c_[
        z["eccentricity_x_m"] * 1e3,
        z["eccentricity_y_m"] * 1e3,
        z["rotor_attitude_deviation_rad"],
        z["in_piece_x_m"] * 1e3,
        z["in_piece_y_m"] * 1e3,
        z["in_piece_attitude_rad"],
        z["out_piece_x_m"] * 1e3,
        z["out_piece_y_m"] * 1e3,
        z["out_piece_attitude_rad"],
    ]
    row_of = {float(a): k for k, a in enumerate(ang)}
    missing = [t for t in th if float(t) not in row_of]
    if missing:
        raise SystemExit(f"{name}: {len(missing)} probe angles not in the orbit samples")
    frames = [T.frame_from_dof(float(np.radians(t)), dof[row_of[float(t)]]) for t in th]
    outline = {"BS": piece_outline(bush, 1.0), "BD": piece_outline(bush, -1.0)}
    ends = film_ends(bush)

    # end mass flows (mg/s), + toward the chamber
    mdot = {
        n: (
            np.array([f["q"][0] for f in flds[n]]) * rho * height[n] * 1e6,
            np.array([f["q"][-1] for f in flds[n]]) * rho * height[n] * 1e6,
        )
        for n, *_ in FILMS
    }
    # colour range per film: the typical frame (75th percentile), spikes saturate (extend)
    umax = {n: float(np.percentile([np.abs(f["u"]).max() for f in flds[n]], 75)) for n in flds}
    nice = np.array([2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000], dtype=float)
    # gap axis per frame (um), rounded up to a step so it does not jitter every frame
    hmax = {
        n: [float(nice[np.searchsorted(nice, 1.05 * f["h"].max() * 1e6)]) for f in flds[n]]
        for n in flds
    }
    # Reynolds number of the gap flow Re_q = |q| / nu (inertia vs viscous force, q per unit
    # width): above ~1000 the lubrication (Reynolds-equation) flow behind u and q no longer holds
    nu = fff.LUBRICANT_VISCOSITY_PA_S / rho
    re_q = {n: np.array([np.abs(f["q"]).max() / nu for f in flds[n]]) for n in flds}
    gap_max = {n: np.array([f["h"].max() * 1e6 for f in flds[n]]) for n in flds}
    full_flat = fff.full_flat_contact_length_m(bush) * 1e3
    xlim = {
        "flat": (-0.5 * full_flat, 0.5 * full_flat),
        "curved": (
            -bush.piece_outer_radius_m * bush.half_arc_rad() * 1e3,
            bush.piece_outer_radius_m * bush.half_arc_rad() * 1e3,
        ),
    }
    ref, lmax = 15.0, 3.0  # mg/s at the full arrow length (mm); longer flows saturate
    big = float(np.abs(np.r_[[mdot[n][1] for n in mdot]]).max())
    flux_lim = 10 ** np.ceil(np.log10(max(big, 10.0)))
    colors = {
        "in_curved": "#1f6fb4",
        "in_flat": "#6baed6",
        "out_curved": "#c0392b",
        "out_flat": "#f1948a",
    }
    short = {
        "in_curved": "흡입 곡면",
        "in_flat": "흡입 평면",
        "out_curved": "토출 곡면",
        "out_flat": "토출 평면",
    }

    (out / "frames").mkdir(exist_ok=True)
    pngs = []
    for k, t in enumerate(th):
        fr = frames[k]
        fig = plt.figure(figsize=(14.0, 8.0), dpi=80)
        fig.text(
            0.02,
            0.965,
            f"{cond.label}   {rpm} rpm   판 깊이 {dig:g} µm   크랭크각 θ = {t:5.1f}°",
            fontsize=15,
            weight="bold",
        )
        f0 = flds["in_flat"][k]
        f1 = flds["out_flat"][k]
        fig.text(
            0.02,
            0.928,
            f"크랭크 쪽 {f0['p_rec'] / 1e6:.3f} MPa    흡입부 챔버 {f0['p_ch'] / 1e6:.3f} MPa    "
            f"토출부 챔버 {f1['p_ch'] / 1e6:.3f} MPa  (절대압)      "
            "화살표: 막 양 끝의 오일 질량 유량 (빨강 = 챔버 쪽, 파랑 = 크랭크 쪽)",
            fontsize=10.5,
        )
        worst = max(re_q, key=lambda n: re_q[n][k])
        if re_q[worst][k] > 1000.0:
            fig.text(
                0.02,
                0.895,
                f"주의: {short[worst]} 막 간극 최대 {gap_max[worst][k]:.0f} µm, 간극 유동 "
                f"Reynolds 수 Re_q = |q|/ν = {re_q[worst][k]:.0f} (관성력/점성력) > 1000 — "
                "윤활 근사 범위 밖, 이 프레임의 유량·속도는 정량적이지 않음",
                fontsize=10.5,
                color="#b03a2e",
            )
        # mechanism near the groove
        ax = fig.add_axes([0.01, 0.30, 0.33, 0.57])
        ax.add_patch(Circle((0, 0), T.R_CYL, fc="#f4f4f4", ec="k", lw=1.0))
        ax.add_patch(Polygon(T.OUTLINES["F"], fc="#9aa5b1", ec="k", lw=0.8))
        ax.add_patch(Polygon(fr.poses["C"].to_world(T.OUTLINES["C"]), fc="#d9d2c3", ec="k", lw=0.8))
        for key in ("BS", "BD"):
            ax.add_patch(
                Polygon(fr.poses[key].to_world(outline[key]), fc="#e8c37a", ec="k", lw=0.8)
            )
        for n, side, _, _ in FILMS:
            pose = fr.poses["BS" if side > 0 else "BD"]
            o = pose.to_world(np.zeros((1, 2)))[0]
            for end in (0, 1):
                p = pose.to_world(ends[n][end][None])[0]
                d = pose.to_world(ends[n][2 + end][None])[0] - o
                m = float(mdot[n][end][k])
                length = lmax * min(1.0, np.sqrt(abs(m) / ref))
                if length < 0.15:
                    continue
                vec = d * length * np.sign(m)
                start = p if (m > 0) == (end == 1) else p - vec  # leaving / entering the gap
                ax.add_patch(
                    FancyArrow(
                        *start,
                        *vec,
                        width=0.12 if abs(m) < ref else 0.25,
                        head_width=0.6,
                        head_length=0.5,
                        length_includes_head=True,
                        color="#c0392b" if m > 0 else "#1f6fb4",
                        zorder=5,
                    )
                )
        og = T.groove_centre(fr.poses["C"])
        zoom = 10.5  # both pieces whole, with room for the end arrows
        ax.set_xlim(og[0] - zoom, og[0] + zoom)
        ax.set_ylim(og[1] - zoom, og[1] + zoom)
        ax.set_aspect("equal")
        ax.axis("off")
        ax.text(
            0.0, -0.02, "←  토출부 (out)", transform=ax.transAxes, ha="left", va="top", fontsize=10
        )
        ax.text(
            1.0, -0.02, "흡입부 (in)  →", transform=ax.transAxes, ha="right", va="top", fontsize=10
        )

        # chamber-end mass flow against crank angle
        axf = fig.add_axes([0.075, 0.065, 0.255, 0.15])
        axf.axhline(0, color="k", lw=0.6)
        for n, *_ in FILMS:
            axf.plot(th, mdot[n][1], color=colors[n], lw=1.2, label=short[n])
        axf.axvline(t, color="k", lw=1.0)
        axf.set_xlim(0, 360)
        axf.set_xticks(range(0, 361, 90))
        axf.set_yscale("symlog", linthresh=10.0)
        axf.set_ylim(-flux_lim, flux_lim)
        dec = np.unique(np.round(np.linspace(1, np.log10(flux_lim), 3)))
        axf.set_yticks(np.r_[-(10.0 ** dec[::-1]), 0.0, 10.0**dec])
        axf.yaxis.set_minor_locator(matplotlib.ticker.NullLocator())
        axf.set_xlabel("크랭크각 θ (°)", fontsize=10)
        axf.set_ylabel("챔버 끝 유량\n(mg/s, + 챔버로)", fontsize=9)
        axf.tick_params(labelsize=9)
        axf.legend(
            loc="lower left",
            bbox_to_anchor=(0.0, 1.0),
            ncol=4,
            frameon=False,
            fontsize=8.5,
            handlelength=1.4,
            columnspacing=0.8,
        )

        # velocity fields, 2 x 2: rows suction / discharge piece, columns curved / flat
        for i, (n, _side, kind, label) in enumerate(FILMS):
            col, row = i % 2, i // 2
            x0 = 0.40 + col * 0.31
            y0 = 0.53 - row * 0.43
            axv = fig.add_axes([x0, y0, 0.20, 0.29])
            cax = fig.add_axes([x0 + 0.207, y0, 0.008, 0.29])
            f = flds[n][k]
            xm = (f["x"] + f["shift"]) * 1e3
            ym = f["h"][:, None] * f["eta"][None, :] * 1e6
            lim = (xlim[kind][0], xlim[kind][1])
            axv.axvspan(lim[0], xm[0], color="#e3e3e3", lw=0)
            axv.axvspan(xm[-1], lim[1], color="#e3e3e3", lw=0)
            mesh = axv.pcolormesh(
                np.repeat(xm[:, None], fff.NY, 1),
                ym,
                f["u"],
                cmap="RdBu_r",
                vmin=-umax[n],
                vmax=umax[n],
                shading="gouraud",
            )
            axv.plot(xm, f["h"] * 1e6, "k-", lw=0.9)
            axv.axhline(0.0, color="k", lw=1.4)
            idx = np.linspace(3, len(xm) - 4, 7).astype(int)
            scale = 0.07 * (lim[1] - lim[0]) / umax[n]
            for j in idx:
                eta = f["eta"]
                cap = 0.12 * (lim[1] - lim[0])  # spikes saturate like the colour scale
                prof = np.clip(f["u"][j] * scale, -cap, cap)
                axv.plot(xm[j] + prof, eta * f["h"][j] * 1e6, "k-", lw=0.7)
                axv.plot([xm[j], xm[j]], [0, f["h"][j] * 1e6], color="k", lw=0.4, ls=":")
                sel = slice(2, -2, 4)
                du = np.clip(
                    f["u"][j, sel] * scale, -0.12 * (lim[1] - lim[0]), 0.12 * (lim[1] - lim[0])
                )
                yy = eta[sel] * f["h"][j] * 1e6
                ok = np.abs(du) > 2e-3 * (lim[1] - lim[0])
                axv.quiver(
                    np.full(ok.sum(), xm[j]),
                    yy[ok],
                    du[ok],
                    np.zeros(ok.sum()),
                    angles="xy",
                    scale_units="xy",
                    scale=1.0,
                    width=0.004,
                    headwidth=4,
                    headlength=4,
                    headaxislength=3.5,
                    color="k",
                )
            axv.set_xlim(*lim)
            axv.set_ylim(-0.04 * hmax[n][k], hmax[n][k])
            axv.set_title(
                f"{label}\n유량 q (mm²/s): 크랭크 쪽 끝 {f['q'][0] * 1e6:+.1f}, "
                f"챔버 끝 {f['q'][-1] * 1e6:+.1f}",
                fontsize=10,
                loc="left",
            )
            axv.set_xlabel(
                ("$s$" if kind == "flat" else r"$r\beta$") + " (mm)   크랭크 쪽 ← | → 챔버",
                fontsize=9.5,
                fontfamily="Malgun Gothic",
            )
            axv.set_ylabel("간극 $y$ (µm)", fontsize=9.5, fontfamily="Malgun Gothic")
            axv.tick_params(labelsize=9)
            cb = fig.colorbar(mesh, cax=cax, extend="both")
            cb.ax.tick_params(labelsize=8)
            cb.set_label("$u$ (m/s)", fontsize=9)
        png = out / "frames" / f"frame_{k:03d}.png"
        fig.savefig(png)
        plt.close(fig)
        pngs.append(png)

    ims = [Image.open(p).convert("RGB") for p in pngs]
    pal = ims[len(ims) // 3].quantize(colors=200, method=Image.Quantize.MEDIANCUT)
    ims = [im.quantize(palette=pal, dither=Image.Dither.NONE) for im in ims]
    gif = out / f"{name}_flow_field.gif"
    ims[0].save(gif, save_all=True, append_images=ims[1:], duration=100, loop=0)

    # Tecplot: velocity fields (one strand per film) and the end mass flows
    for n, _, _, label in FILMS:
        zones = []
        for t, f in zip(th, flds[n], strict=True):
            xm = (f["x"] + f["shift"]) * 1e3
            ii = np.repeat(xm[:, None], fff.NY, 1)
            ym = f["h"][:, None] * f["eta"][None, :] * 1e6
            zones.append(
                Zone(
                    title=f"theta={t:.1f}deg",
                    columns=tuple(
                        a.flatten(order="F")
                        for a in (
                            ii,
                            ym,
                            f["u"],
                            np.repeat(f["p"][:, None] / 1e6, fff.NY, 1),
                            np.repeat(f["q"][:, None] * 1e6, fff.NY, 1),
                        )
                    ),
                    dims=(len(xm), fff.NY),
                    strand_id=1,
                    solution_time=float(t),
                )
            )
        write_dat(
            out / f"{n}_velocity.dat",
            ["x_mm", "y_um", "u_m_s", "p_MPa", "q_mm2_s"],
            zones,
            title=f"{name} {label}: velocity across the gap, piece frame (y = 0 on the bush), "
            f"x + toward the chamber end; physics {fp}",
        )
    cols = [th]
    names = ["theta_deg"]
    for n, *_ in FILMS:
        cols += [mdot[n][0], mdot[n][1]]
        names += [f"mdot_{n}_recess_end_mg_s", f"mdot_{n}_chamber_end_mg_s"]
    write_dat(
        out / "end_mass_flow.dat",
        names,
        [point_zone(name, cols)],
        title=f"{name}: oil mass flow rho q H at both ends of each film, + toward the piece's "
        f"chamber; rho {rho:.1f} kg/m3 (POE VG32, {OIL_TEMPERATURE_C:g} degC); physics {fp}",
    )
    for n, *_ in FILMS:
        q1 = mdot[n][1]
        print(
            f"{n}: chamber end into chamber {np.mean(q1 > 0) * 100:.0f}% of the cycle, "
            f"median {np.median(q1):+.2f} mg/s, mean {np.mean(q1):+.2f} mg/s"
        )
    print(f"wrote {gif}")


if __name__ == "__main__":
    job, case = sys.argv[1], sys.argv[2]
    if job == "probe":
        grid = [int(v) for v in sys.argv[3:5]]  # optional: n_s n_beta
        probe(case, *grid)
    else:
        draw(case)
