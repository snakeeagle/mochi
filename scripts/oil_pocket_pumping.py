"""Oil pumped by the vane plunger in the roller groove, and the pressure it costs (2026-11-03).

    PYTHONPATH=src python scripts/oil_pocket_pumping.py

The oil pocket (user definition 2026-11-08) is the vane-width slot between the two bush pieces,
inside the groove circle and below the full-thickness vane: the dug vane section between the
ledges above the vane tip, and the groove bottom below the tip near BDC. It is filled with oil at
the crank-space pressure. Roller-face crank-side channels and the groove-bottom gaps outside the
slot are not counted (``scripts/oil_pocket_volume.py``). As the groove rides 2e = 9 mm along the
fixed vane, the full-thickness vane section enters and leaves the bush slot like a plunger and
the pocket volume V_o(theta) changes.

Outlet path (user, 2026-11-08): the roller-face crank-side channel (8 sqrt 2 = 11.31 mm wide, 2.9 /
3.4 mm deep, about the rotor-centre -> groove-centre axis) minus the vane ledges (2.4 mm, one
measured vane width b_v) that run inside it. Under a ledge only the ledge-core gap is left, 0.5 mm
(top) and 1.0 mm (bottom); beside the ledges the crank side is open to its full depth and, being
full of oil, is part of the path. The path crosses the roller core from the groove arc down to
the crank-pin bore edge (2.9-6.4 mm across the width); the ledges reach down to the vane tip
(with its R1.5 corner rounds), below which the whole depth is open. Near BDC the groove bottom
passes the vane tip and the ledges leave the core; the band under the ledge footprint then fills
through the window between the tip and the groove arc, so the outlet widens gradually.

1. V_o(theta): exact integral on 1 um columns (``oil_pocket_volume.Pocket``) at every 1 deg of
   crank angle, prescribed motion (mochi.common.geometry). Axial height 16.2 mm above the vane tip
   (21 - 2 x 2.4; the ledges are solid), 21 mm below it. Full-thickness depth 14.0 mm (dug
   section 11 mm, rig dimension from the user). ``pocket_mask`` (25 um raster) is kept only to
   draw the pocket.
2. Q_o = -omega dV_o/dtheta from a 12-harmonic Fourier fit of V_o (exact derivatives).
3. Pocket pressure relative to the crank space: incompressible 1-D line model, the unsteady
   Bernoulli equation along the outlet (steady loss coefficients applied instantaneously):
       dp_o = (rho L_o / A_o) dQ_o/dt  +  zeta rho Q_o|Q_o| / (2 A_o^2)  +  Q_o / G_lam
   The channel is split into columns ds across its width, each sampled along the axis (gap
   heights under a ledge, full depth elsewhere: series), the columns in parallel. Inertance
   L_o/A_o = 1 / int ds / int dt/h; laminar resistance likewise with 12 mu / sum h^3 (parallel
   plates, top and bottom); A_o = the narrowest area int h_min ds (about 30-33 mm2, up to 45
   mm2 at BDC), used by the entry + exit loss zeta = 0.5 + 1.0; L_o = (L_o/A_o) A_o is the
   equivalent length. The wide pocket and crank space are taken as free of inertia.
4. Compressibility: Helmholtz frequency f_H = sqrt(K_o A_o / (rho L_o V_o)) / (2 pi) of the
   pocket compliance against the outlet inertance (lowest over the cycle), and a direct
   integration with the pocket compressible.

Outputs ``results/oil_pocket/``: one plot per file with a Tecplot .dat beside each, and
``summary.json``.
"""

from __future__ import annotations

import json
import sys
from dataclasses import replace
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from mochi.common.films import LUBRICANT_VISCOSITY_PA_S  # noqa: E402
from mochi.common.geometry import (  # noqa: E402
    AxialBands,
    RotaryGeometry,
    SwingBush,
    prescribed_state,
)
from mochi.common.journal import JOURNAL_RADIUS_M  # noqa: E402
from mochi.common.oil import OIL, OIL_TEMPERATURE_C, density_kg_m3  # noqa: E402
from mochi.film9.io import point_zone, write_dat  # noqa: E402

sys.path.insert(0, str(ROOT / "scripts"))
from oil_pocket_volume import Pocket  # noqa: E402

OUT = ROOT / "results" / "oil_pocket"
RPM = 3600.0
STEP = 25e-6  # raster pitch (m)
HARMONICS = 12
ZETA = 1.5  # entry 0.5 + exit 1.0
GAP_H = (0.5e-3, 1.0e-3)  # ledge-to-core gap, top / bottom (channel 2.9 / 3.4 - ledge 2.4)
RECESS_H = (2.9e-3, 3.4e-3)  # crank-side channel depth top / bottom, open below the vane tip
CHANNEL_W = 8.0e-3 * np.sqrt(2.0)  # crank-side channel width 11.31 mm, about the rotor-groove axis
CHANNEL_COLUMNS = 453  # columns across the channel width (25 um)
AXIS_SAMPLES = 400  # samples along the channel axis per column
OUTLET_STEP_DEG = 0.25  # crank-angle step of the outlet geometry
K_OIL = (1.5e9, 0.2e9)  # POE bulk modulus; 0.2 GPa = with released refrigerant gas


def pocket_mask(geometry: RotaryGeometry, bands: AxialBands, theta: float) -> dict:
    """Raster of the oil pocket at one crank angle (deg), on the groove-centred 25 um grid.

    Returns global coordinates ``x``, ``y`` (m), the masks ``oil``, ``bush``, ``full_vane``
    and ``in_groove``, and ``height`` (m): the axial height counted for each oil cell.
    """

    bush = SwingBush()
    r = geometry.cutout_radius_m
    ax = np.arange(-r - 1e-3, r + 1e-3, STEP) + 0.5 * STEP
    gx_l, gy_l = np.meshgrid(ax, ax)
    ingroove = gx_l**2 + gy_l**2 <= r * r
    step_y = geometry.cylinder_radius_m - bands.full_vane_depth_m
    st = prescribed_state(geometry, np.radians(theta))
    gx, gy = st.cutout_center_m
    x, y = gx_l + gx, gy_l + gy
    bushed = bush.occupies(x, y, (gx, gy))
    slot = np.abs(x) <= 0.5 * geometry.vane_width_m
    full_vane = slot & (y >= step_y)
    oil = ingroove & ~bushed & ~full_vane & ((gy_l < 0.0) | slot)
    height = np.where(
        slot & (y >= st.vane_tip_m[1]), bands.open_gap_m(geometry), geometry.cylinder_height_m
    )
    return {
        "x": x,
        "y": y,
        "oil": oil,
        "bush": bushed,
        "full_vane": full_vane,
        "in_groove": ingroove,
        "height": height,
    }


def _tip_y(geometry: RotaryGeometry, y0: float, x: np.ndarray) -> np.ndarray:
    """Vane tip y (m) in column x of the plan outline, with the R1.5 corner rounds."""

    rf = geometry.vane_tip_fillet_m
    edge = np.maximum(np.abs(x) - (0.5 * geometry.vane_width_m - rf), 0.0)
    return y0 + rf - np.sqrt(np.maximum(rf * rf - edge**2, 0.0))


def outlet(geometry: RotaryGeometry, theta: float, mu: float, centres=None) -> dict:
    """Outlet of the pocket at crank angle theta (rad): crank-side channel minus vane ledges.

    The channel is cut into both roller faces, CHANNEL_W wide about the rotor-centre -> groove-
    centre axis, and crosses the roller core from the groove arc down to the crank-pin bore
    edge. It is split into columns across its width (offset s from the axis), each sampled
    along the axis. Where a sample lies under a vane ledge (|x| <= b_v/2, y above the tip) the
    open heights are the ledge-core gaps GAP_H, elsewhere the full crank-side channel depths
    RECESS_H; the
    columns run in series along the axis and in parallel across the width. Inside the vane
    width with the tip already above the groove arc (near BDC), the band under the ledge
    footprint fills through the window between the tip and the arc, so the entry height there
    is min(h_gap + window, h_recess) per band.

    Returns the narrowest flow area ``area`` (m2, used by the entry + exit loss), the inertance
    per density ``l_over_a`` (1/m: dp = rho l_over_a dQ/dt), the laminar resistance ``r_lam``
    (Pa s/m3), ``length`` = l_over_a x area (equivalent L_o, m), and ``gap_centre`` (m), the run
    under the ledges on the channel axis. ``centres`` = (rotor centre, groove centre) (m)
    overrides the prescribed motion, e.g. with a dynamic orbit; the vane stays fixed.
    """

    st = prescribed_state(geometry, theta)
    if centres is None:
        rc, gc = np.asarray(st.rotor_center_m), np.asarray(st.cutout_center_m)
    else:
        rc, gc = (np.asarray(c, dtype=float) for c in centres)
    axis = gc - rc
    l_g = float(np.hypot(*axis))
    e = axis / l_g
    n = np.array([e[1], -e[0]])
    r, rj, half = geometry.cutout_radius_m, JOURNAL_RADIUS_M, 0.5 * geometry.vane_width_m
    y0 = st.vane_tip_m[1]
    s = np.linspace(-0.5 * CHANNEL_W, 0.5 * CHANNEL_W, CHANNEL_COLUMNS)
    w = np.full(s.size, s[1] - s[0])
    w[[0, -1]] *= 0.5  # trapezoid weights
    t_bore = np.sqrt(rj * rj - s * s)
    t_arc = l_g - np.sqrt(r * r - s * s)
    frac = (np.arange(AXIS_SAMPLES) + 0.5) / AXIS_SAMPLES
    t = t_bore[:, None] + (t_arc - t_bore)[:, None] * frac[None, :]
    dt = (t_arc - t_bore) / AXIS_SAMPLES
    px = rc[0] + t * e[0] + s[:, None] * n[0]
    py = rc[1] + t * e[1] + s[:, None] * n[1]
    ledge = (np.abs(px) <= half) & (py >= _tip_y(geometry, y0, px))
    hg, hr = sum(GAP_H), sum(RECESS_H)
    cube_g, cube_r = sum(h**3 for h in GAP_H), sum(h**3 for h in RECESS_H)
    n_gap = ledge.sum(axis=1)
    inert = dt * (n_gap / hg + (AXIS_SAMPLES - n_gap) / hr)  # int dt / h per column
    lam = 12.0 * mu * dt * (n_gap / cube_g + (AXIS_SAMPLES - n_gap) / cube_r)
    # entry height at the groove arc
    ax_, ay_ = (rc + t_arc[:, None] * e + s[:, None] * n).T
    window = np.maximum(_tip_y(geometry, y0, ax_) - ay_, 0.0)
    h_entry = np.where(
        np.abs(ax_) <= half,
        sum(np.minimum(h + window, d) for h, d in zip(GAP_H, RECESS_H, strict=True)),
        hr,
    )
    h_min = np.where(n_gap > 0, hg, h_entry)
    area = float((h_min * w).sum())
    l_over_a = 1.0 / float((w / inert).sum())
    mid = s.size // 2
    return {
        "area": area,
        "l_over_a": l_over_a,
        "r_lam": 1.0 / float((w / lam).sum()),
        "length": l_over_a * area,
        "gap_centre": float(n_gap[mid] * dt[mid]),
    }


def fourier(theta: np.ndarray, v: np.ndarray, n: int):
    a = [float(np.mean(v))] + [2.0 * float(np.mean(v * np.cos(k * theta))) for k in range(1, n + 1)]
    b = [0.0] + [2.0 * float(np.mean(v * np.sin(k * theta))) for k in range(1, n + 1)]

    def ev(x, d=0):
        out = np.full_like(x, a[0] if d == 0 else 0.0, dtype=float)
        for k in range(1, n + 1):
            c, s = np.cos(k * x), np.sin(k * x)
            if d == 0:
                out += a[k] * c + b[k] * s
            elif d == 1:
                out += k * (-a[k] * s + b[k] * c)
            else:
                out += -(k**2) * (a[k] * c + b[k] * s)
        return out

    return ev


def pressure_model(th, v, th_o, rows, omega: float, rho: float, mu: float) -> dict:
    """V_o samples (uniform in theta, rad) and outlet rows (at th_o, ascending, one revolution)
    -> pumping flow, the incompressible pocket pressure and its terms, the compressible check.
    """

    f = fourier(th, v, HARMONICS)
    x = np.linspace(0.0, 2.0 * np.pi, 3601)
    q = -omega * f(x, 1)  # out of the pocket (m3/s)
    dq = -(omega**2) * f(x, 2)
    od = {k: np.array([r_[k] for r_ in rows]) for k in rows[0]}
    base = float(th_o[0])
    th_ext = np.append(th_o, base + 2.0 * np.pi)

    def on(xa, key):
        xs = np.mod(np.asarray(xa) - base, 2.0 * np.pi) + base
        return np.interp(xs, th_ext, np.append(od[key], od[key][0]))

    area_x, loa_x, rlam_x, length_x = (on(x, k) for k in ("area", "l_over_a", "r_lam", "length"))
    inertia = rho * loa_x * dq
    loss = ZETA * rho * q * np.abs(q) / (2.0 * area_x**2)
    lam = rlam_x * q
    dp = inertia + loss + lam
    # Compressibility check: integrate the pocket continuity WITH the oil bulk modulus,
    # (V_o / K_o) dp/dt = -dV_o/dt - Q, coupled to the outlet momentum (inertia + losses),
    # started on the incompressible state so no start-up ringing is injected, 6 revolutions.
    from scipy.integrate import solve_ivp

    period = 2.0 * np.pi / omega
    tt = np.linspace(5.0 * period, 6.0 * period, x.size)
    compressible = {}
    for k_oil in K_OIL:

        def rhs(t, s, k_oil=k_oil):
            dp_, qq = s
            ang = omega * t
            xa = np.array([ang])
            ddp = k_oil / f(xa)[0] * (-omega * f(xa, 1)[0] - qq)
            a_, loa_, rl_ = (float(on(ang, k)) for k in ("area", "l_over_a", "r_lam"))
            loss_ = ZETA * rho * qq * abs(qq) / (2.0 * a_**2) + rl_ * qq
            return [ddp, (dp_ - loss_) / (rho * loa_)]

        sol = solve_ivp(
            rhs,
            [0.0, 6.0 * period],
            [float(dp[0]), float(q[0])],
            method="LSODA",
            rtol=1e-9,
            atol=[1e-2, 1e-14],
            max_step=period / 4000,
            dense_output=True,
        )
        dpc = sol.sol(tt)[0]
        compressible[f"K{k_oil / 1e9:.1f}GPa"] = {
            "dp_min_kpa": float(dpc.min()) / 1e3,
            "dp_max_kpa": float(dpc.max()) / 1e3,
            "max_diff_from_incompressible_kpa": float(np.abs(dpc - dp).max()) / 1e3,
        }
    # lowest Helmholtz frequency over the cycle: f_H = sqrt(K_o / (rho (L/A) V_o)) / 2 pi
    lv = on(th, "l_over_a") * v
    helm = {
        f"K{k / 1e9:.1f}GPa_min_over_cycle": float(np.sqrt(k / (rho * lv.max())) / (2.0 * np.pi))
        for k in K_OIL
    }
    return {
        "f": f,
        "fit_err": float(np.abs(f(th) - v).max()),
        "x": x,
        "q": q,
        "dq": dq,
        "od": od,
        "area_x": area_x,
        "length_x": length_x,
        "inertia": inertia,
        "loss": loss,
        "lam": lam,
        "dp": dp,
        "compressible": compressible,
        "helm": helm,
    }


def main() -> int:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams["font.family"] = ["Times New Roman", "Malgun Gothic"]
    plt.rcParams["mathtext.fontset"] = "stix"
    plt.rcParams["axes.unicode_minus"] = False
    plt.rcParams["font.size"] = 13
    OUT.mkdir(parents=True, exist_ok=True)
    geometry = replace(RotaryGeometry.default(), frequency_hz=RPM / 60.0)
    omega = 2.0 * np.pi * RPM / 60.0
    rho = density_kg_m3(OIL_TEMPERATURE_C, OIL)
    mu = LUBRICANT_VISCOSITY_PA_S
    deg = np.arange(0.0, 360.0, 1.0)
    th = np.radians(deg)
    pocket = Pocket(geometry)  # slot only, dug section 11 mm, 1 um columns
    v = np.array([pocket.volume(float(t))["total"] for t in deg])
    b_v = geometry.vane_width_m
    # Outlet on a 0.25 deg grid, interpolated (periodic) onto the fine grid. No column has zero
    # length: the core between the bore and the groove arc is 2.9 mm or longer everywhere.
    deg_o = np.arange(0.0, 360.0, OUTLET_STEP_DEG)
    th_o = np.radians(deg_o)
    rows = [outlet(geometry, float(t), mu) for t in th_o]
    m = pressure_model(th, v, th_o, rows, omega, rho, mu)
    f, fit_err, x, q, dq, od = (m[k] for k in ("f", "fit_err", "x", "q", "dq", "od"))
    area_x, length_x, dp = m["area_x"], m["length_x"], m["dp"]
    inertia, loss, lam = m["inertia"], m["loss"], m["lam"]
    compressible, helm = m["compressible"], m["helm"]
    speed = np.abs(q) / area_x
    i_q, i_u = int(np.abs(q).argmax()), int(speed.argmax())
    re_gap = {
        f"h{h * 1e3:.1f}mm": rho * float(speed[i_u]) * 2.0 * h / mu for h in GAP_H + RECESS_H
    }
    ledges = sum(d - h for d, h in zip(RECESS_H, GAP_H, strict=True))  # 2 x 2.4 mm
    hand = CHANNEL_W * sum(RECESS_H) - b_v * ledges
    summary = {
        "rpm": RPM,
        "rho_kg_m3": rho,
        "mu_pa_s": mu,
        "omega_rad_s": omega,
        "V_min_cm3": float(v.min()) * 1e6,
        "V_max_cm3": float(v.max()) * 1e6,
        "dV_cm3": float(np.ptp(v)) * 1e6,
        "theta_V_min_deg": float(deg[v.argmin()]),
        "theta_V_max_deg": float(deg[v.argmax()]),
        "fourier_fit_error_cm3": fit_err * 1e6,
        "dVdtheta_max_cm3_per_rad": float(np.abs(f(x, 1)).max()) * 1e6,
        "Q_max_cm3_s": float(np.abs(q).max()) * 1e6,
        "Q_mean_abs_cm3_s": float(np.mean(np.abs(q))) * 1e6,
        "dQdt_max_m3_s2": float(np.abs(dq).max()),
        "outlet": "crank-side channel 11.31 mm x (2.9 + 3.4 mm) minus the vane ledges "
        "(b_v x 2.4 mm "
        "each, ledge-core gaps 0.5 / 1.0 mm left under them); columns across the channel in "
        "parallel, each sampled along the axis from the groove arc to the crank-pin bore",
        "vane_width_mm": b_v * 1e3,
        "outlet_area_mm2": {
            "hand_channel_minus_ledges": hand * 1e6,
            "min": float(od["area"].min()) * 1e6,
            "theta_min_deg": float(deg_o[od["area"].argmin()]),
            "max": float(od["area"].max()) * 1e6,
            "theta_max_deg": float(deg_o[od["area"].argmax()]),
            "at_Q_max": float(area_x[i_q]) * 1e6,
        },
        "L_o_mm": {
            "min": float(od["length"].min()) * 1e3,
            "max": float(od["length"].max()) * 1e3,
            "at_Q_max": float(length_x[i_q]) * 1e3,
        },
        "theta_Q_max_deg": float(np.degrees(x[i_q])),
        "gap_centre_line_max_mm": float(od["gap_centre"].max()) * 1e3,
        "outlet_speed_max_m_s": float(speed[i_u]),
        "theta_speed_max_deg": float(np.degrees(x[i_u])),
        "Re_gap_at_speed_max": re_gap,
        "dp_min_kpa": float(dp.min()) / 1e3,
        "dp_max_kpa": float(dp.max()) / 1e3,
        "inertia_max_kpa": float(np.abs(inertia).max()) / 1e3,
        "loss_max_kpa": float(np.abs(loss).max()) / 1e3,
        "laminar_max_kpa": float(np.abs(lam).max()) / 1e3,
        "zeta5_loss_max_kpa": float(np.abs(loss).max()) / 1e3 * 5.0 / ZETA,
        "compressible": compressible,
        "max_compressible_diff_kpa": max(
            c_["max_diff_from_incompressible_kpa"] for c_ in compressible.values()
        ),
        "helmholtz_hz": helm,
        "forcing_harmonic_12_hz": 12 * RPM / 60.0,
        "sound_speed_m_s": {f"K{k / 1e9:.1f}GPa": float(np.sqrt(k / rho)) for k in K_OIL},
    }
    (OUT / "summary.json").write_text(json.dumps(summary, indent=1), encoding="utf-8")

    def figure(stem, xs, ys, labels, ylabel, styles):
        fig, ax = plt.subplots(figsize=(4.8, 3.0), dpi=200)
        for y, lab, st in zip(ys, labels, styles, strict=True):
            ax.plot(xs, y, st, lw=1.6 if st == "k-" else 1.2, label=lab)
        ax.set_xlim(0, 360)
        ax.set_xticks(range(0, 361, 90))
        ax.set_xlabel(r"크랭크각 $\theta$ (°)", fontfamily="Malgun Gothic")
        ax.set_ylabel(ylabel, fontfamily="Malgun Gothic")
        ax.grid(alpha=0.3)
        if len(ys) > 1:
            ax.legend(
                loc="lower center",
                bbox_to_anchor=(0.5, 1.01),
                ncol=2,
                frameon=False,
                prop={"family": "Malgun Gothic", "size": 10},
            )
        fig.tight_layout()
        fig.savefig(OUT / f"{stem}.png")
        plt.close(fig)

    xd = np.degrees(x)
    figure(
        "pocket_volume",
        deg,
        [v * 1e6],
        [""],
        r"오일 공간 부피 $V_o$ (cm³)",
        ["k-"],
    )
    figure("pumping_flow", xd, [q * 1e6], [""], r"펌핑 유량 $Q_o$ (cm³/s)", ["k-"])
    figure(
        "pocket_pressure",
        xd,
        [dp / 1e3, inertia / 1e3, loss / 1e3, lam / 1e3],
        ["합계", "관성", "출입구 손실", "층류 마찰"],
        r"$\Delta p_o$ (kPa)",
        ["k-", "k--", "k:", "k-."],
    )
    figure("outlet_length", deg_o, [od["length"] * 1e3], [""], r"출구 등가 길이 $L_o$ (mm)", ["k-"])
    figure("outlet_area", deg_o, [od["area"] * 1e6], [""], r"출구 최소 단면적 $A_o$ (mm²)", ["k-"])
    write_dat(
        OUT / "outlet_geometry.dat",
        ["theta_deg", "A_o_mm2", "L_o_mm", "L_over_A_1_per_mm", "R_lam_kPa_s_per_cm3",
         "gap_centre_line_mm"],
        [point_zone("outlet_geometry", [deg_o, od["area"] * 1e6, od["length"] * 1e3,
                                        od["l_over_a"] * 1e-3, od["r_lam"] * 1e-9,
                                        od["gap_centre"] * 1e3])],
        title="Pocket outlet per crank angle: crank-side channel (11.31 mm x 2.9 / 3.4 mm) "
        "minus the "
        "vane ledges (ledge-core gaps 0.5 / 1.0 mm under them), columns across the channel in "
        "parallel; A_o narrowest area, L_o = (L/A) x A_o equivalent length, prescribed motion",
    )
    for stale in ("outlet_length.dat",):
        (OUT / stale).unlink(missing_ok=True)
    write_dat(
        OUT / "pumping_flow.dat",
        ["theta_deg", "Q_o_cm3_s"],
        [point_zone("pumping_flow", [xd, q * 1e6])],
        title=f"Plunger pumping out of the pocket at {RPM:g} rpm, 12-harmonic fit",
    )
    write_dat(
        OUT / "pocket_volume.dat",
        ["theta_deg", "V_o_cm3"],
        [point_zone("pocket_volume", [deg, v * 1e6])],
        title="Roller-groove oil pocket volume (vane-width slot), dug vane section 11 mm, "
        "prescribed motion, 1 um columns",
    )
    write_dat(
        OUT / "pocket_pressure.dat",
        ["theta_deg", "dp_kPa", "inertia_kPa", "loss_kPa", "laminar_kPa", "A_o_mm2", "L_o_mm"],
        [point_zone("pocket_pressure", [xd, dp / 1e3, inertia / 1e3, loss / 1e3, lam / 1e3,
                                        area_x * 1e6, length_x * 1e3])],
        title="Pocket pressure minus crank-space pressure, incompressible 1-D line model "
        "(inertia + loss + laminar) through the ledge-core gaps and the open crank-side channel "
        "below the "
        "vane tip, geometric A_o(theta), L_o(theta)",
    )
    print(json.dumps(summary, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
