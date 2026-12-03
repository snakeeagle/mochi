"""Deck: the Daikin-type swing compressor model (Tanaka rig) -- geometry, dimensions, chamber
pressure by crank angle. 2026-10-13, user request.

The model is :mod:`mochi.film9.reference`: the machine of the J08 film-thickness comparison (main deck
p.27). Geometry from Tanaka et al. (2002) Purdue ICEC Table 3 and Tanaka et al. (2008) Trans.
JSRAE Fig.2, operating point from the 2008 standard case; values neither paper gives are flagged
as estimated or fitted (:class:`mochi.film9.reference.SwingReference`, :data:`BEST_FIT`).

Writes

* ``results/reference_rig/{geometry,kinematics,pressure,loads}/*.png`` -- one plot per file;
* ``results/data/reference_rig/{kinematics,chamber_pressure,gas_load}.dat`` -- Tecplot ASCII;
* ``docs/decks/daikin_swing_model.pptx`` -- on the lab template, equations as MathType.

Usage::

    PYTHONPATH=src python scripts/make_daikin_model_deck.py          # figures + data + deck
    PYTHONPATH=src python scripts/make_daikin_model_deck.py figs     # figures + data only
"""

# Slide text is Korean prose kept one sentence per string.
# ruff: noqa: E501

from __future__ import annotations

import sys
import time
from math import cos, pi, sin
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.patches import Circle, Polygon  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "scripts"), str(ROOT / "src")]

from mochi.film9 import reference as R  # noqa: E402
from mochi.film9.io import point_zone, write_dat  # noqa: E402

REF = R.REF
FIG = ROOT / "results" / "reference_rig"
DATA = ROOT / "results" / "data" / "reference_rig"
OUT = ROOT / "docs" / "decks" / "daikin_swing_model.pptx"
MM = 1e3
MPA = 1e-6
SNAP_DEG = (0, 45, 90, 135, 180, 225, 270, 315)
KR = "Malgun Gothic"
P_CMAP = "coolwarm"

# ---- geometry (code frame: cylinder centre at the origin, +x toward the bush pivot) --------------

A_PIVOT = REF.bush_pivot_distance_m * MM
RC, RO, E = REF.cylinder_radius_m * MM, REF.roller_radius_m * MM, REF.eccentricity_m * MM
RB, WB = REF.bush_radius_m * MM, REF.blade_thickness_m * MM
HS = R._H * MM
HALF = R.SEGMENT_HALF_ANGLE_RAD


def disp(p):
    """Code frame -> drawing frame, turned +90 deg so the bush pivot sits at the top."""

    p = np.asarray(p, dtype=float)
    return np.stack([-p[..., 1], p[..., 0]], axis=-1)


def bodies(theta):
    """Roller centre, unit vector roller -> pivot, its normal, in the code frame (mm)."""

    c = np.array([E * cos(theta), E * sin(theta)])
    d = np.array([A_PIVOT, 0.0]) - c
    u = d / np.hypot(*d)
    n = np.array([-u[1], u[0]])
    return c, u, n


def blade_polygon(theta):
    c, u, n = bodies(theta)
    p = np.array([A_PIVOT, 0.0])
    a0 = c + (RO - 1.0) * u
    a1 = p + (RB + 2.5) * u
    h = 0.5 * WB
    return np.array([a0 + h * n, a1 + h * n, a1 - h * n, a0 - h * n])


def piece_polygon(theta, side):
    """Circular segment of radius R_b on the ``side`` (+1 / -1 along n) of the blade."""

    _, u, n = bodies(theta)
    p = np.array([A_PIVOT, 0.0])
    phi = np.linspace(-HALF, HALF, 80)
    arc = p + RB * (np.cos(phi)[:, None] * side * n + np.sin(phi)[:, None] * u)
    return arc


def chamber_field(theta, n=700, half=24.5):
    """Raster of the two chambers in the drawing frame: suction / compression / outside."""

    xs = np.linspace(-half, half, n)
    X, Y = np.meshgrid(xs, xs)
    # drawing (X, Y) -> code (x, y) = (Y, -X)
    x, y = Y, -X
    r = np.hypot(x, y)
    c, _, _ = bodies(theta)
    inside = (r < RC) & (np.hypot(x - c[0], y - c[1]) > RO)
    phi = np.mod(np.arctan2(y, x), 2 * pi)
    suction = inside & (phi < theta)
    comp = inside & ~suction
    return xs, suction, comp


def draw_machine(ax, theta, *, pressure=None):
    """The rig at crank angle theta. ``pressure``: (p_suction, p_compression, p_back) in MPa."""

    if pressure is not None:
        xs, suc, comp = chamber_field(theta)
        field = np.full(suc.shape, np.nan)
        field[suc] = pressure[0]
        field[comp] = pressure[1]
        ext = (xs[0], xs[-1], xs[0], xs[-1])
        im = ax.imshow(
            field, origin="lower", extent=ext, cmap=P_CMAP, vmin=0.4, vmax=1.6, zorder=0
        )
    else:
        im = None
    # cylinder body: annulus with the seat bored into it
    t = np.linspace(0, 2 * pi, 400)
    outer = 34.0
    ring = np.r_[np.c_[outer * np.cos(t), outer * np.sin(t)], np.c_[RC * np.cos(t[::-1]), RC * np.sin(t[::-1])]]
    ax.add_patch(Polygon(ring, closed=True, fc="#e3e3e3", ec="none", zorder=1))
    pv = disp([A_PIVOT, 0.0])
    back = "#f2f2f2" if pressure is None else plt.get_cmap(P_CMAP)((pressure[2] - 0.4) / 1.2)
    ax.add_patch(Circle(pv, RB, fc=back, ec="k", lw=0.9, zorder=2))
    ax.add_patch(Circle((0, 0), RC, fc="none", ec="k", lw=1.0, zorder=3))
    c, u, n = bodies(theta)
    ax.add_patch(Circle(disp(c), RO, fc="#bfbfbf", ec="k", lw=1.0, zorder=4))
    ax.add_patch(Polygon(disp(blade_polygon(theta)), closed=True, fc="#7f7f7f", ec="k", lw=0.8, zorder=5))
    for side in (1.0, -1.0):
        ax.add_patch(Polygon(disp(piece_polygon(theta, side)), closed=True, fc="#9db4cc", ec="#2f4f6f", lw=0.9, zorder=6))
    ax.plot(*disp([0.0, 0.0]), "o", ms=3.5, mfc="w", mec="k", zorder=7)
    ax.plot(*disp(c), "o", ms=3.0, color="k", zorder=7)
    ax.plot(*pv, "o", ms=3.0, color="k", zorder=7)
    ax.set_aspect("equal")
    ax.set_xlim(-25.5, 25.5)
    ax.set_ylim(-25.5, 36.5)
    ax.axis("off")
    return im, c, u, n


def setup():
    plt.rcParams["font.family"] = ["Times New Roman", KR]
    plt.rcParams["mathtext.fontset"] = "custom"
    plt.rcParams["mathtext.rm"] = "Times New Roman"
    plt.rcParams["mathtext.it"] = "Times New Roman:italic"
    plt.rcParams["mathtext.bf"] = "Times New Roman:bold:italic"
    plt.rcParams["axes.unicode_minus"] = False
    plt.rcParams["font.size"] = 14


def save(fig, path):
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=200, bbox_inches="tight")
    plt.close(fig)
    return path


def fig_geometry():
    theta = np.radians(90.0)
    fig, ax = plt.subplots(figsize=(6.2, 7.0))
    _, c, u, n = draw_machine(ax, theta)
    o = disp([0.0, 0.0])
    cd = disp(c)
    pv = disp([A_PIVOT, 0.0])

    def dim(p0, p1, text, at, color="#c0392b"):
        ax.annotate("", xy=p1, xytext=p0, arrowprops=dict(arrowstyle="->", color=color, lw=1.3), zorder=9)
        ax.text(*at, text, color=color, fontsize=16, ha="center", va="center", zorder=9)

    ang = np.radians(-140.0)
    dim(o, o + RC * np.array([cos(ang), sin(ang)]), r"$R_c$", o + 0.6 * RC * np.array([cos(ang), sin(ang)]) + (-1.8, 1.0))
    ang2 = np.radians(-25.0)
    dim(cd, cd + RO * np.array([cos(ang2), sin(ang2)]), r"$R_o$", cd + 0.6 * RO * np.array([cos(ang2), sin(ang2)]) + (0.5, 1.6))
    dim(o, cd, r"$e$", (o + cd) / 2 + (0.0, -1.6), color="#1f5bd8")
    ax.annotate("", xy=pv, xytext=o, arrowprops=dict(arrowstyle="->", color="#2e7d4f", lw=1.3, ls="--"), zorder=8)
    ax.text(1.3, 0.62 * A_PIVOT, r"$a$", color="#2e7d4f", fontsize=16, zorder=9)
    dim(pv, pv + RB * np.array([cos(np.radians(30)), sin(np.radians(30))]), r"$R_b$", pv + (6.8, 3.0))
    ax.text(*(pv + (-6.2, -8.6)), r"$w_b$", fontsize=16, color="#555555", ha="center", zorder=9)
    # crank angle arc, measured from the pivot direction (drawing +y) counter-clockwise
    t = np.linspace(0, theta, 40)
    arc = disp(np.c_[3.2 * np.cos(t), 3.2 * np.sin(t)])
    ax.plot(arc[:, 0], arc[:, 1], color="#1f5bd8", lw=1.0, zorder=9)
    ax.text(2.2, 3.3, r"$\theta$", color="#1f5bd8", fontsize=16, zorder=9)
    ax.text(-9.8, 17.6, "흡입실", fontfamily=KR, fontsize=13, ha="center", va="center", zorder=9)
    ax.text(15.0, -6.0, "압축실", fontfamily=KR, fontsize=14, ha="center", va="center", zorder=9)
    ax.text(*(pv + (0.0, 8.3)), "부시 시트 (배압)", fontfamily=KR, fontsize=13, ha="center")
    ax.set_ylim(-25.5, 39.0)
    return save(fig, FIG / "geometry" / "rig_geometry_theta90.png")


def fig_bush_detail():
    """The bush in the blade frame (blade vertical); clearances exaggerated."""

    fig, ax = plt.subplots(figsize=(5.2, 6.0))
    half = 0.5 * WB
    phi = np.linspace(-HALF, HALF, 80)
    gap = 0.45  # drawn flat clearance, mm (not to scale)
    for side in (1.0, -1.0):
        x = side * (RB * np.cos(phi) + gap)
        y = RB * np.sin(phi)
        ax.add_patch(Polygon(np.c_[x, y], closed=True, fc="#9db4cc", ec="#2f4f6f", lw=1.0))
    ax.add_patch(Polygon([(-half, -11), (half, -11), (half, 9.5), (-half, 9.5)], fc="#7f7f7f", ec="k", lw=0.8))
    t = np.linspace(0, 2 * pi, 300)
    ax.plot((RB + gap + 0.5) * np.cos(t), (RB + gap + 0.5) * np.sin(t), "k-", lw=0.9)
    ax.plot(0, 0, "ko", ms=3)
    chord = RB * sin(HALF)
    ax.annotate("", xy=(-RB - 1.6, chord), xytext=(-RB - 1.6, -chord), arrowprops=dict(arrowstyle="<->", lw=1.1))
    ax.text(-RB - 2.2, 0, r"$L_\mathrm{pad}$", rotation=90, va="center", ha="right", fontsize=15)
    ax.annotate("", xy=(half + gap, -chord - 0.8), xytext=(RB + gap, -chord - 0.8), arrowprops=dict(arrowstyle="<->", lw=1.1))
    ax.text(0.5 * (RB + half) + gap, -chord - 1.9, r"$h_s$", ha="center", fontsize=15)
    ax.annotate("", xy=(RB * cos(0.6) + gap, RB * sin(0.6)), xytext=(0, 0), arrowprops=dict(arrowstyle="->", color="#c0392b", lw=1.1))
    ax.text(2.0, 3.3, r"$R_b$", color="#c0392b", fontsize=15)
    ax.text(half + 0.15, 7.6, r"$c_f$", fontsize=15, color="#1f5bd8")
    ax.text(RB + gap + 1.1, 4.8, r"$c_s$", fontsize=15, color="#1f5bd8")
    for yy, name in ((2.25, "Upper"), (-2.25, "Lower")):
        ax.plot([-half - gap - 0.05], [yy], "s", ms=6, color="#c0392b" if name == "Upper" else "k")
        ax.text(-half - gap - 0.5, yy + (0.7 if name == "Upper" else -1.1), name, ha="right", fontsize=12)
    ax.text(0, 10.3, "배압 쪽", fontfamily=KR, ha="center", fontsize=12)
    ax.text(0, -12.4, "롤러 쪽 (블레이드 뿌리)", fontfamily=KR, ha="center", fontsize=12)
    ax.set_aspect("equal")
    ax.set_xlim(-11, 9.5)
    ax.set_ylim(-13.2, 11.2)
    ax.axis("off")
    return save(fig, FIG / "geometry" / "rig_bush_detail.png")


def series():
    deg = np.arange(0.0, 360.0 + 1e-9, 1.0)
    th = np.radians(deg)
    out = {
        "theta_deg": deg,
        "psi_deg": np.degrees([REF.swing_angle_rad(t) for t in th]),
        "rho_mm": np.array([REF.roller_to_bush_m(t) for t in th]) * MM,
        "ell_mm": np.array([REF.blade_exposure_m(t) for t in th]) * MM,
        "U_m_s": np.array([REF.slide_speed_m_s(t) for t in th]),
        "psidot_rad_s": np.array([REF.swing_rate_rad_s(t) for t in th]),
        "p_c_MPa": np.array([REF.compression_pressure_pa(t) for t in th]) * MPA,
    }
    full = REF.chamber_area_m2(2 * pi)
    out["V_c_cc"] = np.array([REF.chamber_area_m2(2 * pi - t) if t > 0 else full for t in th]) * REF.axial_length_m * 1e6
    out["V_s_cc"] = np.array([REF.chamber_area_m2(t) for t in th]) * REF.axial_length_m * 1e6
    load = np.array([REF.blade_gas_load(t) for t in th])
    out["F_bl_N"], out["M_bl_Nm"] = load[:, 0], load[:, 1]
    ro = np.array([REF.roller_gas_load(t) for t in th])
    out["F_ro_x_N"], out["F_ro_y_N"] = ro[:, 0], ro[:, 1]
    out["F_ro_N"] = np.hypot(ro[:, 0], ro[:, 1])
    return out


def discharge_start_deg(s):
    return float(s["theta_deg"][np.argmax(s["p_c_MPa"] >= REF.discharge_pressure_pa * MPA - 1e-9)])


def export(s):
    write_dat(
        DATA / "kinematics.dat",
        ["theta_deg", "psi_deg", "rho_mm", "ell_mm", "U_m_s", "psidot_rad_s"],
        [point_zone("reference rig kinematics", [s[k] for k in ("theta_deg", "psi_deg", "rho_mm", "ell_mm", "U_m_s", "psidot_rad_s")])],
        title="Tanaka rig (mochi.film9.reference) kinematics",
    )
    write_dat(
        DATA / "chamber_pressure.dat",
        ["theta_deg", "p_c_MPa", "p_s_MPa", "p_d_MPa", "V_c_cc", "V_s_cc"],
        [point_zone(
            "reference rig chamber pressure",
            [s["theta_deg"], s["p_c_MPa"], np.full_like(s["theta_deg"], REF.suction_pressure_pa * MPA),
             np.full_like(s["theta_deg"], REF.discharge_pressure_pa * MPA), s["V_c_cc"], s["V_s_cc"]],
        )],
        title="Tanaka rig (mochi.film9.reference) chamber pressure, polytropic n=1.18 capped at p_d",
    )
    write_dat(
        DATA / "gas_load.dat",
        ["theta_deg", "F_bl_N", "M_bl_Nm", "F_ro_x_N", "F_ro_y_N", "F_ro_N"],
        [point_zone("reference rig gas load", [s[k] for k in ("theta_deg", "F_bl_N", "M_bl_Nm", "F_ro_x_N", "F_ro_y_N", "F_ro_N")])],
        title="Tanaka rig (mochi.film9.reference) gas load; x = cylinder centre -> bush pivot",
    )


def line_plot(x, ys, ylabel, path, *, marks=None, legend=None, hline=None):
    fig, ax = plt.subplots(figsize=(5.6, 3.6))
    for k, y in enumerate(ys):
        ax.plot(x, y, lw=1.8, label=None if legend is None else legend[k])
    if hline is not None:
        for val, style in hline:
            ax.axhline(val, color="grey", lw=0.9, ls=style)
    if marks is not None:
        for m in marks:
            ax.axvline(m, color="grey", lw=0.8, ls=":")
    ax.set_xlim(0, 360)
    ax.set_xticks(range(0, 361, 90))
    ax.set_xlabel(r"$\theta$ (deg)")
    ax.set_ylabel(ylabel, fontfamily=KR)
    ax.grid(alpha=0.3)
    if legend is not None:
        ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1.0), frameon=False, prop={"family": KR, "size": 12})
    return save(fig, path)


def fig_series(s):
    th = s["theta_deg"]
    out = {
        "psi": line_plot(th, [s["psi_deg"]], r"$\psi_\mathrm{ref}$ (deg)", FIG / "kinematics" / "swing_angle.png", hline=[(0, "-")]),
        "ell": line_plot(th, [s["ell_mm"]], r"$\ell$ (mm)", FIG / "kinematics" / "blade_exposure.png"),
        "U": line_plot(th, [s["U_m_s"]], r"$U$ (m/s)", FIG / "kinematics" / "slide_speed.png", hline=[(0, "-")]),
        "p": line_plot(
            th, [s["p_c_MPa"]], r"$p_c$ (MPa)", FIG / "pressure" / "chamber_pressure.png",
            marks=[discharge_start_deg(s)], hline=[(REF.suction_pressure_pa * MPA, "--"), (REF.discharge_pressure_pa * MPA, "--")],
        ),
        "Fbl": line_plot(th, [s["F_bl_N"]], r"$F_\mathrm{bl}$ (N)", FIG / "loads" / "blade_gas_force.png"),
        "Fro": line_plot(
            th, [s["F_ro_N"], s["F_ro_x_N"], s["F_ro_y_N"]], r"$\mathbf{F}_\mathrm{ro}$ (N)", FIG / "loads" / "roller_gas_force.png",
            legend=[r"$|\mathbf{F}_\mathrm{ro}|$", r"$F_{\mathrm{ro},x}$", r"$F_{\mathrm{ro},y}$"], hline=[(0, "-")],
        ),
    }
    return out


def fig_snapshots(s):
    paths = []
    for d in SNAP_DEG:
        th = np.radians(d)
        pc = REF.compression_pressure_pa(th) * MPA
        fig, ax = plt.subplots(figsize=(4.0, 4.6))
        im, *_ = draw_machine(ax, th, pressure=(REF.suction_pressure_pa * MPA, pc, REF.discharge_pressure_pa * MPA))
        ax.set_title(rf"$\theta$ = {d}°,  $p_c$ = {pc:.2f} MPa", fontsize=15)
        paths.append(save(fig, FIG / "pressure" / "snapshots" / f"pressure_theta_{d:03d}.png"))
    # colour bar on its own
    fig, ax = plt.subplots(figsize=(0.9, 4.0))
    fig.colorbar(plt.cm.ScalarMappable(norm=plt.Normalize(0.4, 1.6), cmap=P_CMAP), cax=ax)
    ax.set_ylabel("압력 (MPa, 절대압)", fontfamily=KR)
    cbar = save(fig, FIG / "pressure" / "snapshots" / "pressure_colorbar.png")
    return paths, cbar


def figures():
    setup()
    s = series()
    export(s)
    out = fig_series(s)
    out["geometry"] = fig_geometry()
    out["bush"] = fig_bush_detail()
    out["snaps"], out["cbar"] = fig_snapshots(s)
    return s, out


# ---- deck ---------------------------------------------------------------------------------------

HEAD = '<math xmlns="http://www.w3.org/1998/Math/MathML"><mrow>'
TAIL = "</mrow></math>"


def mi(x, normal=False):
    return f'<mi mathvariant="normal">{x}</mi>' if normal else f"<mi>{x}</mi>"


def mo(x):
    return f"<mo>{x}</mo>"


def mn(x):
    return f"<mn>{x}</mn>"


def msub(b, s):
    return f"<msub>{b}{s}</msub>"


def msup(b, s):
    return f"<msup>{b}{s}</msup>"


def frac(a, b):
    return f"<mfrac><mrow>{a}</mrow><mrow>{b}</mrow></mfrac>"


def par(x):
    return f"<mrow><mo>(</mo>{x}<mo>)</mo></mrow>"


def sqrt_(x):
    return f"<msqrt>{x}</msqrt>"


def row(*xs):
    return "<mrow>" + "".join(xs) + "</mrow>"


MINUS = "&#x2212;"
TH, PSI, RHO, ELL, OMEGA, PHI = (mi(c) for c in ("&#x3B8;", "&#x3C8;", "&#x3C1;", "&#x2113;", "&#x3C9;", "&#x3C6;"))
cos_, sin_, dd = mi("cos", True), mi("sin", True), mi("d", True)
Rc, Ro, Rb = msub(mi("R"), mi("c")), msub(mi("R"), mi("o")), msub(mi("R"), mi("b"))
Lp = msub(mi("L"), mi("p"))
ps, pd, pc = msub(mi("p"), mi("s")), msub(mi("p"), mi("d")), msub(mi("p"), mi("c"))
PSIREF = msub(PSI, mi("ref", True))
Acr = msub(mi("A"), mi("cr", True))
Fbl, Mbl = msub(mi("F"), mi("bl", True)), msub(mi("M"), mi("bl", True))

EQ = {
    "rho": HEAD + RHO + par(TH) + mo("=") + sqrt_(msup(mi("a"), mn(2)) + mo("+") + msup(mi("e"), mn(2)) + mo(MINUS) + mn(2) + mi("a") + mi("e") + cos_ + TH) + TAIL,
    "psi": HEAD + mi("tan", True) + PSIREF + mo("=") + frac(mo(MINUS) + mi("e") + sin_ + TH, mi("a") + mo(MINUS) + mi("e") + cos_ + TH) + TAIL,
    "ell": HEAD + ELL + par(TH) + mo("=") + RHO + mo(MINUS) + Rb + mo(MINUS) + Ro + TAIL,
    "U": HEAD + mi("U") + mo("=") + frac(dd + RHO, dd + mi("t")) + mo("=") + frac(OMEGA + mi("a") + mi("e") + sin_ + TH, RHO) + TAIL,
    "area": HEAD + Acr + par(msub(PHI, mn(1)) + mo(",") + msub(PHI, mn(2))) + mo("=") + frac(mn(1), mn(2))
    + f"<msubsup><mo>&#x222B;</mo>{msub(PHI, mn(1))}{msub(PHI, mn(2))}</msubsup>"
    + par(msup(Rc, mn(2)) + mo(MINUS) + msup(mi("r"), mn(2)) + par(PHI)) + dd + PHI + TAIL,
    "r": HEAD + mi("r") + par(PHI) + mo("=") + mi("e") + cos_ + par(PHI + mo(MINUS) + TH) + mo("+")
    + sqrt_(msup(Ro, mn(2)) + mo(MINUS) + msup(mi("e"), mn(2)) + msup(sin_, mn(2)) + par(PHI + mo(MINUS) + TH)) + TAIL,
    "pc": HEAD + pc + par(TH) + mo("=") + mi("min", True) + "<mrow><mo>[</mo>" + ps
    + msup(par(frac(Acr + par(mn(0) + mo(",") + mn(2) + mi("&#x3C0;")), Acr + par(TH + mo(",") + mn(2) + mi("&#x3C0;")))), mi("n"))
    + mo(",") + pd + "<mo>]</mo></mrow>" + TAIL,
    "Fbl": HEAD + Fbl + mo("=") + par(pc + mo(MINUS) + ps) + ELL + Lp + TAIL,
    "Mbl": HEAD + Mbl + mo("=") + Fbl + par(Rb + mo("+") + frac(ELL, mn(2))) + TAIL,
}


def convert_equations():
    import mathtype_ole as M

    todo = [m for m in EQ.values() if M.cached(m) is None]
    if not todo:
        return 0
    import win32com.client
    import win32com.client.gencache

    dispatch = win32com.client.DispatchEx

    def slow(*a, **k):
        # COM-launched Word rejects calls while MathType loads; late binding then also fails
        # on methods (``Collapse``), so wait and bind early.
        app = dispatch(*a, **k)
        time.sleep(10)
        return win32com.client.gencache.EnsureDispatch(app)

    win32com.client.DispatchEx = slow
    try:
        return M.convert_pending(todo)
    finally:
        win32com.client.DispatchEx = dispatch


def build(s, figs):
    import mathtype_ole as M
    from make_geometry_deck import (
        GREY,
        TEMPLATE,
        WHITE,
        _drop_template_slides,
        _summary,
        _table,
        _title,
        text_box_in,
    )
    from make_model_overview_deck import prose, rich
    from pptx import Presentation
    from pptx.enum.text import PP_ALIGN
    from pptx.util import Inches

    prs = Presentation(str(TEMPLATE))
    _drop_template_slides(prs)
    layout = next(lay for lay in prs.slide_layouts if lay.name == "Title Subtitle Content")

    def slide(title, subtitle):
        sl = prs.slides.add_slide(layout)
        _title(sl, rich(title), rich(subtitle))
        for run in sl.shapes.title.text_frame.paragraphs[0].runs:  # the layout's band is dark
            run.font.bold = True
            run.font.color.rgb = WHITE
        return sl

    def pic(sl, path, x, y, *, w=None, h=None):
        return sl.shapes.add_picture(str(path), Inches(x), Inches(y), width=Inches(w) if w else None, height=Inches(h) if h else None)

    def cap(sl, x, y, w, text, size=14):
        text_box_in(sl, x, y, w, 0.3, [rich(text)], size=size, color=GREY, align=PP_ALIGN.CENTER, name="그림 설명")

    def eq(sl, key, x, y, size=18):
        e = M.cached(EQ[key])
        return M.add_equation(sl, e, x, y, size, name=f"수식 {key}")

    def src(sl, text):
        text_box_in(sl, 6.3, 6.25, 6.85, 0.3, [rich(text)], size=12, color=GREY, align=PP_ALIGN.RIGHT, name="출처")

    def tbl(sl, x, y, widths, header, rows, size=13, row_h=0.31):
        return _table(sl, x, y, widths, [[*map(rich, r)] for r in rows], header=header, size=size, row_h=row_h)

    t_d = discharge_start_deg(s)
    f_bl = s["F_bl_N"].max()
    th_fbl = s["theta_deg"][s["F_bl_N"].argmax()]
    m_bl = s["M_bl_Nm"].max()
    f_ro = s["F_ro_N"].max()
    th_fro = s["theta_deg"][s["F_ro_N"].argmax()]
    u_max = np.abs(s["U_m_s"]).max()
    psi_amp = np.degrees(REF.swing_amplitude_rad)
    v_full = s["V_c_cc"][0]

    # 1. cover ---------------------------------------------------------------------------------
    cover = prs.slides.add_slide(prs.slide_layouts[1])
    pic(cover, figs["snaps"][2], 0.9, 0.25, h=3.45)
    pic(cover, figs["snaps"][5], 4.4, 0.25, h=3.45)
    pic(cover, figs["geometry"], 8.6, 0.15, h=3.6)
    text_box_in(cover, 0.67, 4.12, 12.0, 0.8, [[("다이킨형 스윙 압축기 해석 모델", "ko")]], size=36, name="표지 제목")
    text_box_in(cover, 0.67, 4.95, 12.0, 0.5, [rich("문헌 측정 비교에 쓴 Tanaka 시험기 모델: 형상, 치수, 크랭크 각도별 압력 분포")], size=18, name="표지 부제")
    text_box_in(cover, 0.67, 6.0, 6.5, 0.7, [[("Applied Fluid Mechanics Lab", "en")], [("Mechanical Engineering, KAIST", "en")]], size=16, name="소속")
    text_box_in(cover, 7.17, 6.3, 5.5, 0.5, [[("mochi 참조기 모델 | 2026-10-13", "ko")]], size=16, align=PP_ALIGN.RIGHT, name="행사와 날짜")

    # 2. overview -------------------------------------------------------------------------------
    sl = slide("해석 모델 개요", "문헌 측정 비교(본 덱 p.27)에 쓴 시험기 모델, 코드 mochi.film9.reference")
    prose(sl, 0.5, 1.4, 6.6, 4.7, [
        ("h", "대상 기계"),
        ("b", "다이킨형 스윙 압축기: 블레이드가 롤러와 일체, 부시가 실린더 시트에서 요동"),
        ("b", "우리 기계(고정 베인, 부시가 롤러 홈에서 요동)와 거울 구조"),
        ("h", "입력의 출처"),
        ("b", "형상·치수: Tanaka et al. (2002) Table 3, 부시 도면 Tanaka et al. (2008) Fig.2"),
        ("b", "운전 조건: J08 표준 $p_s$ 0.4 MPa, $p_d$ 1.6 MPa, 28 Hz (1680 rpm), R410A, PVE (VG68)"),
        ("b", "두 논문에 없는 값은 추정 또는 측정 파형 맞춤(피팅)으로 정함 (5쪽)"),
    ], size=16)
    prose(sl, 7.4, 1.4, 5.5, 4.7, [
        ("h", "푸는 것 (자유도 4개)"),
        ("b", "롤러 중심 편심 2: 크랭크 핀 저널 유막(Ocvirk)이 지지"),
        ("b", "흡입측 부시 접근량 $x_b$, 기울기 $γ$: 평면 유막이 지지"),
        ("h", "하중"),
        ("b", "가스: 블레이드와 롤러 외경 (폴리트로픽 압축, 7–9쪽)"),
        ("b", "부시–블레이드 평면 유막: 1-D Reynolds"),
        ("b", "부시–시트 곡면 유막, Greenwood–Tripp 접촉"),
        ("b", "크랭크각 $θ = ωt$ 처방 (등속)"),
    ], size=16)
    _summary(sl, rich("형상과 운전 조건은 문헌 값이고, 간극 3개와 패드 길이는 측정 파형에 맞춘 값이다."))
    src(sl, "src/mochi/film9/reference.py, docs/reference_bush_validation.md")

    # 3. geometry -------------------------------------------------------------------------------
    sl = slide("형상", "실린더 중심 → 부시 피벗을 위로 둔 그림, $θ$ = 90°")
    pic(sl, figs["geometry"], 0.6, 1.3, h=4.95)
    pic(sl, figs["bush"], 5.6, 1.45, h=4.5)
    cap(sl, 0.4, 6.25, 4.9, "기계 단면 ($θ$ = 90°, 축척대로)")
    cap(sl, 5.2, 6.0, 4.0, "부시 상세 (간극은 과장)")
    prose(sl, 9.45, 1.5, 3.6, 4.4, [
        ("b", "롤러 중심이 반지름 $e$ 로 공전, $θ$ = 0 이 상사점"),
        ("b", "블레이드는 롤러 중심에서 피벗 쪽으로 뻗고 부시 슬롯을 미끄러짐"),
        ("b", "부시는 반지름 $R_b$ 원을 블레이드 양쪽 활꼴 두 조각으로 나눈 것"),
        ("b", "간극 측정 센서는 흡입측 조각 평면의 Upper / Lower ($±$2.25 mm)"),
    ], size=14)
    _summary(sl, rich("블레이드가 롤러와 함께 움직이므로 부시는 블레이드를 따라 $±ψ_{ref}$ 만큼 요동한다."))

    # 4. dimensions (sourced) -------------------------------------------------------------------
    sl = slide("치수: 문헌 값", "Tanaka et al. (2002) Table 3과 Tanaka et al. (2008) Fig.2, 표준 조건")
    rows = [
        ("$R_c$", "실린더 반지름", "22.0 mm", "T02 Table 3"),
        ("$R_o$", "롤러(피스톤) 외경 반지름", "16.8 mm", "T02 Table 3"),
        ("$e = R_c − R_o$", "편심", "5.2 mm", "T02 Table 3에서 계산"),
        ("$R_b$", "부시 반지름", "6.0 mm", "T02 Table 3, J08 Fig.2"),
        ("$w_b$", "블레이드 폭 (T02 기호 a)", "4.0 mm", "T02 Table 3"),
        ("$L_p$", "축 방향 길이", "25.0 mm", "T02 Table 3, J08 Fig.2"),
        ("$h_s$", "부시 조각(활꼴) 높이", "4.0 mm", "J08 Fig.2"),
        ("$L_{pad}$", "부시 평면 길이 (도면)", "10.0 mm", "J08 Fig.2"),
        ("—", "센서 간격 (Upper–Lower)", "4.5 mm", "J08 식 (1)"),
        ("$p_s / p_d$", "흡입 / 토출 압력", "0.4 / 1.6 MPa", "J08 표준 조건"),
        ("$f$", "운전 주파수", "28 Hz (1680 rpm)", "J08 표준 조건"),
        ("—", "냉매 / 오일", "R410A / PVE (VG68)", "J08"),
    ]
    tbl(sl, 0.9, 1.45, [1.6, 4.2, 2.4, 3.2], ["기호", "의미", "값", "출처"], rows)
    _summary(sl, rich(f"한 회전 흡입 체적은 {v_full:.2f} cm³이다 (초승달 면적 × $L_p$)."))
    src(sl, "T02: Tanaka et al., Purdue ICEC, 2002 / J08: Tanaka et al., Trans. JSRAE, 2008")

    # 5. dimensions (estimated / fitted / derived) ---------------------------------------------
    sl = slide("치수: 추정·피팅·유도 값", "논문에 없는 값: 추정은 근거, 피팅은 J08 Fig.8 파형 맞춤")
    rows = [
        ("$a$", "실린더 중심 → 부시 피벗", "28.0 mm", "추정: $R_c + R_b$ (부시 안쪽이 보어와 맞닿음)"),
        ("$n$", "폴리트로픽 지수", "1.18", "추정: R410A 전형값"),
        ("$c_f$", "평면 간극 (블레이드–부시)", "20 µm", "피팅"),
        ("$c_s$", "시트 간극 (부시–실린더)", "40 µm", "피팅"),
        ("$c_j$", "크랭크 핀 저널 간극", "20 µm", "피팅"),
        ("$L_{pad}$", "유효 패드 길이", "8.0 mm", "피팅 (도면 10 mm)"),
        ("—", "롤러 보어 반지름", "7.56 mm", "가정: $0.45R_o$, 근거 없음"),
        ("$η$", "오일 점도", "2.8 mPa·s", "T02 Table 2 값 차용 (냉매 용해)"),
        ("$μ$", "마찰계수 (블레이드, 시트)", "0.15", "T02 Table 2"),
        ("$σ$, $E'$", "합성 거칠기, 등가 탄성계수", "0.53 µm, 115 GPa", "우리 모델 기본값 차용"),
        ("—", "부시 조각 질량 / 관성 ($O_p$) / 질량중심 거리", f"{R.M_B * 1e3:.2f} g / {R.I_B:.3e} kg·m² / {R.CM_OFFSET_M * MM:.2f} mm", "유도: 활꼴 형상, 강 7850 kg/m³"),
        ("—", "롤러 질량", f"{R.M_R * 1e3:.1f} g", "유도: 위 보어 가정"),
    ]
    tbl(sl, 0.45, 1.4, [1.2, 4.0, 3.55, 3.7], ["기호", "의미", "값", "근거"], rows, size=12, row_h=0.32)
    _summary(sl, rich("피벗 거리 $a$ 와 롤러 보어는 근거가 없어, 결과를 해석할 때 가장 먼저 의심할 값이다."))
    src(sl, "mochi.film9.reference.SwingReference, BEST_FIT, docs/reference_bush_validation.md §4")

    # 6. kinematics ---------------------------------------------------------------------------
    sl = slide("기구학", "크랭크각 $θ$ 만의 함수로 처방: 피벗 거리, 스윙각, 블레이드 노출 길이, 미끄럼 속도")
    yy = 1.45
    for key in ("rho", "psi", "ell", "U"):
        _, h = eq(sl, key, 0.55, yy, size=18)
        yy += h + 0.18
    prose(sl, 0.55, yy + 0.1, 4.6, 1.8, [
        ("b", f"스윙 진폭 $\\r{{asin}}(e/a)$ = {psi_amp:.1f}°"),
        ("b", "$\\ell$: 상사점 0 → 하사점 $2e$ = 10.4 mm"),
        ("b", f"최대 미끄럼 속도 {u_max:.2f} m/s"),
    ], size=15)
    pic(sl, figs["psi"], 5.3, 1.35, h=2.45)
    pic(sl, figs["U"], 9.2, 1.35, h=2.45)
    pic(sl, figs["ell"], 5.3, 3.85, h=2.45)
    _summary(sl, rich("부시는 블레이드를 따라 요동하고, 블레이드는 부시 슬롯을 최대 0.9 m/s로 미끄러진다."))

    # 7. chamber pressure ---------------------------------------------------------------------
    sl = slide("챔버 압력 모델", "초승달 면적으로 체적을 구하고, 압축실은 폴리트로픽 압축 후 토출 압력에서 상한")
    yy = 1.45
    for key in ("area", "r", "pc"):
        _, h = eq(sl, key, 0.5, yy, size=17)
        yy += h + 0.2
    prose(sl, 0.5, yy + 0.05, 6.0, 2.4, [
        ("b", "방위각 $φ$ 는 피벗 방향에서 반시계로, 접촉점은 $φ = θ$"),
        ("b", "흡입실 $0 < φ < θ$ 는 $p_s$ 일정 (흡입 손실 없음)"),
        ("b", f"압축실 $θ < φ < 2π$: $p_d$ 에 닿는 $θ$ ≈ {t_d:.0f}° 부터 토출 (밸브 동역학, 과압축 없음)"),
        ("b", "부시 시트와 배압 공간은 $p_d$ (부시가 토출 압력에 잠김, J08 §2)"),
    ], size=15)
    pic(sl, figs["p"], 6.9, 1.45, w=5.9)
    cap(sl, 6.9, 5.35, 5.9, f"압축실 압력, 점선: $p_s$, $p_d$, 세로 점선: 토출 시작 {t_d:.0f}°")
    _summary(sl, rich("압축실 압력은 폴리트로픽 지수 $n$ = 1.18(추정)에만 의존하고 측정 압력선도는 쓰지 않았다."))

    # 8. pressure snapshots -------------------------------------------------------------------
    sl = slide("크랭크 각도별 압력 분포", "흡입실 $p_s$, 압축실 $p_c(θ)$ (절대압, 45° 간격); 부시 시트·배압 공간은 $p_d$")
    w_s = 2.72
    for k, path in enumerate(figs["snaps"]):
        pic(sl, path, 0.35 + (k % 4) * (w_s + 0.12), 1.3 + (k // 4) * 2.55, h=2.5)
    pic(sl, figs["cbar"], 11.75, 2.0, h=3.3)
    _summary(sl, rich(f"블레이드 양쪽 압력차는 토출 시작({t_d:.0f}°) 이후 1.2 MPa로 가장 크고, 상사점을 지나며 사라진다."))

    # 9. gas loads ----------------------------------------------------------------------------
    sl = slide("가스 하중", "블레이드 노출 면과 롤러 외경에 걸리는 가스력")
    yy = 1.45
    for key in ("Fbl", "Mbl"):
        _, h = eq(sl, key, 0.5, yy, size=18)
        yy += h + 0.18
    prose(sl, 0.5, yy + 0.1, 4.3, 3.0, [
        ("b", f"$F_{{bl}}$ 최대 {f_bl:.0f} N ($θ$ = {th_fbl:.0f}°), $M_{{bl}}$ 최대 {m_bl:.2f} N·m"),
        ("b", "롤러 외경: 흡입실·압축실 원호에 각 절대압 적분 (블레이드 뿌리 13.7° 제외)"),
        ("b", f"$|\\b{{F}}_{{ro}}|$ 최대 {f_ro:.0f} N ($θ$ = {th_fro:.0f}°), $x$: 실린더 중심 → 피벗"),
    ], size=15)
    pic(sl, figs["Fbl"], 4.9, 1.4, w=4.0)
    pic(sl, figs["Fro"], 8.95, 1.4, w=4.25)
    _summary(sl, rich("롤러 외경 가스력이 블레이드 가스력보다 약 3배 커서, 롤러 궤적과 평면 간극을 함께 좌우한다."))
    src(sl, "results/data/reference_rig/{kinematics,chamber_pressure,gas_load}.dat")

    # 10. what p.27 used ----------------------------------------------------------------------
    sl = slide("p.27 그림에 쓴 모델과 현재 코드", "같은 형상·치수·피팅 값, 이후 여섯 가지 수정이 코드에 들어감")
    rows = [
        ("부시 질량 관성·곡면 범위", "원판 $MR^2/2$, ±90°", "활꼴 실제 형상, ±70.5°"),
        ("평면 간극 방향", "블레이드 미끄럼 방향", "패드 법선 방향"),
        ("캐비테이션 하한", "패드 $p_s$, 시트 없음", "절대압 0"),
        ("롤러 외경 가스력", "없음", "포함"),
        ("Greenwood–Tripp 접촉", "없음", "평면·시트 모두"),
        ("부시 기울기", "한계값으로 고정 (포화)", "모멘트 평형으로 풀이"),
    ]
    tbl(sl, 0.9, 1.5, [3.8, 3.8, 3.8], ["항목", "p.27 그림 (2026-08-14 하네스)", "현재 하네스 (BEST_FIT)"], rows, size=14, row_h=0.42)
    prose(sl, 0.9, 4.75, 11.5, 1.3, [
        ("b", "형상·치수·압력 모델(2–9쪽)은 두 경우가 같음"),
        ("b", "p.27 잔차 RMS 5.34 / 1.62 µm는 왼쪽 열 모델의 결과"),
    ], size=16)
    _summary(sl, rich("이 덱의 압력 분포와 가스 하중은 두 하네스에 공통인 입력이다."))
    src(sl, "mochi.film9.reference.LEGACY_2026_08_14, FIX_LADDER")

    OUT.parent.mkdir(parents=True, exist_ok=True)
    try:
        prs.save(str(OUT))
        return OUT
    except PermissionError:
        alt = OUT.with_name(OUT.stem + "_new.pptx")
        prs.save(str(alt))
        return alt


def main(argv=None) -> int:
    args = sys.argv[1:] if argv is None else argv
    s, figs = figures()
    print("figures and data written")
    if args[:1] == ["figs"]:
        return 0
    print("converted", convert_equations(), "equations")
    print("wrote", build(s, figs))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
