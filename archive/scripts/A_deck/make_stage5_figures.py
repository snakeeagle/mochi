"""Figures for the stage-5 (visualisation test) slides and the pre-test prediction.

* Camera view through the observation window (centre (0, 29) mm, R 11 mm) at
  theta = 0/90/180/270 deg, with body labels, a 1 mm scale bar and the patch candidates -- the
  part of each bush piece that stays inside the window over the whole cycle (R2).
* Visible fraction of each piece, and of the window covered by the roller end face, over the
  cycle.
* Speed sweep (scripts/predict_speed_sweep.py must have run): separations and piece
  eccentricity against crank angle, losses against speed (R5).

One plot per file under ``results/stage5/``; the numbers behind each go to
``results/data/stage5/*.dat`` (docs/data_export.md).

Usage::

    python scripts/make_stage5_figures.py
"""

from __future__ import annotations

import csv
import sys
from math import cos, sin
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.path import Path as MplPath  # noqa: E402

from mochi.common.geometry import RotaryGeometry, bush_piece_outline_mm  # noqa: E402
from mochi.film9.animation import (  # noqa: E402
    ObservationWindow,
    _frame_state,
    compute_orbit_data,
    draw_window,
    frame_at_angle,
    frame_parts,
)
from mochi.film9.io import point_zone, write_dat  # noqa: E402

FIG = ROOT / "results" / "stage5"
DAT = ROOT / "results" / "data" / "stage5"
WINDOW = ObservationWindow(0.0, 29.0, 11.0)
ANGLES = (0, 90, 180, 270)
RPMS = (1800, 3600, 5400, 7200)
RPM_COLOURS = {1800: "#1f4e79", 3600: "#2e86c1", 5400: "#e67e22", 7200: "#a93226"}
CONTACT_UM = 4.0 * 0.53  # Greenwood-Tripp load is non-zero below 4 sigma
# Piece labels: IN = +x = suction side (B_S), OUT = -x = discharge side (B_D).
KR = "Malgun Gothic"  # for labels that mix Hangul and $...$
PIECE_LABEL = {"in": "$B_S$ (IN)", "out": "$B_D$ (OUT)"}


def _style() -> None:
    plt.rcParams["font.family"] = ["Times New Roman", "Malgun Gothic"]
    # A label that holds $...$ is laid out by mathtext as a whole and gets no font fallback,
    # so such labels carry fontfamily=KR (Malgun Gothic; Batang drops syllables); math is Times.
    plt.rcParams["mathtext.fontset"] = "custom"
    plt.rcParams["mathtext.rm"] = "Times New Roman"
    plt.rcParams["mathtext.it"] = "Times New Roman:italic"
    plt.rcParams["mathtext.bf"] = "Times New Roman:bold:italic"
    plt.rcParams["axes.unicode_minus"] = False
    plt.rcParams["font.size"] = 13


# ---- window geometry ------------------------------------------------------------------------


def _piece_local_samples(side: float, step_mm: float = 0.04) -> np.ndarray:
    """Points filling the piece outline in its own frame (centre at the origin)."""

    bx, by = bush_piece_outline_mm(0.0, 0.0, side)
    outline = MplPath(np.column_stack([bx, by]))
    xs = np.arange(min(bx), max(bx), step_mm)
    ys = np.arange(min(by), max(by), step_mm)
    grid = np.array([(x, y) for x in xs for y in ys])
    return grid[outline.contains_points(grid)]


def _to_world(local: np.ndarray, phi: float, centre) -> np.ndarray:
    c, s = cos(phi), sin(phi)
    rot = np.array([[c, -s], [s, c]])
    return local @ rot.T + np.asarray(centre)


def _in_window(points: np.ndarray) -> np.ndarray:
    d = points - np.array([WINDOW.x_mm, WINDOW.y_mm])
    return np.hypot(d[:, 0], d[:, 1]) <= WINDOW.radius_mm


def visibility(geometry, data):
    """Per frame: visible fraction of each piece and of the window covered by the roller;
    and per piece the local points visible in every frame (patch candidates)."""

    local = {"in": _piece_local_samples(1.0), "out": _piece_local_samples(-1.0)}
    always = {k: np.ones(len(v), bool) for k, v in local.items()}
    # Window samples for the roller-coverage fraction.
    r = WINDOW.radius_mm
    wx = np.arange(-r, r, 0.08)
    wgrid = np.array([(x, y) for x in wx for y in wx if x * x + y * y <= r * r]) + [
        WINDOW.x_mm,
        WINDOW.y_mm,
    ]
    rows = []
    for j in range(data.frames):
        s = _frame_state(geometry, data, j)
        parts = frame_parts(geometry, data, j)
        row = [float(parts["theta_deg"]) % 360.0]
        for name in ("in", "out"):
            seen = _in_window(_to_world(local[name], s[f"{name}_phi"], s[f"{name}_op"]))
            always[name] &= seen
            row.append(seen.mean())
        rotor = MplPath(parts["rotor"]).contains_points(wgrid)
        row.append(rotor.mean())
        rows.append(row)
    order = np.argsort([r[0] for r in rows])
    return np.asarray(rows)[order], {k: local[k][always[k]] for k in local}


def window_view(geometry, data, angle: int, candidates) -> Path:
    j = frame_at_angle(data, angle)
    fig, ax = plt.subplots(figsize=(6.2, 6.2))
    draw_window(ax, geometry, data, j, WINDOW)
    s = _frame_state(geometry, data, j)
    parts = frame_parts(geometry, data, j)
    r = WINDOW.radius_mm
    # Patch candidates: the always-visible part of each piece, drawn at this frame's pose.
    for name in ("in", "out"):
        pts = _to_world(candidates[name], s[f"{name}_phi"], s[f"{name}_op"])
        ax.scatter(
            pts[::5, 0], pts[::5, 1], s=0.5, color="#145a32", alpha=0.35, zorder=9, linewidths=0
        )
        cx, cy = pts.mean(axis=0)
        ax.text(
            cx,
            cy,
            PIECE_LABEL[name],
            ha="center",
            va="center",
            fontsize=14,
            zorder=10,
            bbox={"fc": "white", "ec": "none", "alpha": 0.85, "pad": 1.5},
        )
    ax.text(
        WINDOW.x_mm,
        WINDOW.y_mm + 0.55 * r,
        "$F$ (베인)",
        fontfamily=KR,
        ha="center",
        fontsize=14,
        color="white",
        zorder=10,
    )
    # The roller end face: the part of the window the roller material covers, on the left.
    wx = np.arange(-r, r, 0.25)
    wgrid = np.array([(x, y) for x in wx for y in wx if x * x + y * y <= r * r]) + [
        WINDOW.x_mm,
        WINDOW.y_mm,
    ]
    on_rotor = wgrid[MplPath(parts["rotor"]).contains_points(wgrid)]
    left = on_rotor[on_rotor[:, 0] < WINDOW.x_mm - 0.55 * r]
    if len(left):
        lx, ly = left.mean(axis=0)
        ax.text(
            lx,
            ly,
            "$C$\n(로터)",
            fontfamily=KR,
            ha="center",
            va="center",
            fontsize=13,
            zorder=10,
            bbox={"fc": "white", "ec": "none", "alpha": 0.85, "pad": 1.5},
        )
    ax.text(
        WINDOW.x_mm + 0.97 * r,
        WINDOW.y_mm + 0.97 * r,
        "$H$",
        ha="center",
        fontsize=14,
        color="black",
        zorder=10,
    )
    # 1 mm scale bar, lower left inside the frame.
    x0, y0 = WINDOW.x_mm - 1.0 * r, WINDOW.y_mm - 1.02 * r
    ax.plot([x0, x0 + 1.0], [y0, y0], color="black", lw=3, zorder=10, clip_on=False)
    ax.text(x0 + 0.5, y0 + 0.35, "1 mm", ha="center", fontsize=12, zorder=10)
    ax.set_title(f"관측창 (0, 29) mm, R 11 mm,  $\\theta$ = {angle}°", fontsize=14, fontfamily=KR)
    FIG.mkdir(parents=True, exist_ok=True)
    out = FIG / f"window_view_theta{angle:03d}.png"
    fig.savefig(out, dpi=150, bbox_inches="tight")
    plt.close(fig)
    return out


def visibility_plot(rows: np.ndarray) -> list[Path]:
    outs = []
    for col, name, label in ((1, "in", PIECE_LABEL["in"]), (2, "out", PIECE_LABEL["out"])):
        fig, ax = plt.subplots(figsize=(7.2, 4.0))
        ax.plot(rows[:, 0], 100 * rows[:, col], color="black", lw=1.6)
        k = int(np.argmin(rows[:, col]))
        ax.set_xlabel("크랭크각 $\\theta$ (°)", fontfamily=KR)
        ax.set_ylabel(f"창 안에 보이는 {label} 면적 (%)", fontfamily=KR)
        ax.set_xlim(0, 360)
        ax.set_xticks(range(0, 361, 60))
        ax.set_ylim(0, 105)
        ax.grid(color="#e6e6e6", lw=0.6)
        ax.annotate(
            f"최소 {100 * rows[k, col]:.0f} %  ($\\theta$ = {rows[k, 0]:.0f}°)",
            xy=(rows[k, 0], 100 * rows[k, col]),
            xytext=(rows[k, 0], 20),
            fontfamily=KR,
            ha="center",
            arrowprops={"arrowstyle": "-", "color": "#5c6068", "lw": 0.8},
        )
        out = FIG / f"window_visible_fraction_{name}.png"
        fig.savefig(out, dpi=150, bbox_inches="tight")
        plt.close(fig)
        outs.append(out)
    write_dat(
        DAT / "window_visibility.dat",
        ["theta_deg", "in_visible_frac", "out_visible_frac", "window_rotor_frac"],
        [point_zone("window (0,29) R11", [rows[:, k] for k in range(4)])],
        title="Observation window visibility, production orbit 1800 rpm",
    )
    return outs


# ---- speed sweep ----------------------------------------------------------------------------


def _sweep():
    out = {}
    for rpm in RPMS:
        path = ROOT / "results" / "data" / "speed_sweep" / f"prediction_{rpm}rpm.csv"
        with open(path, encoding="utf-8") as handle:
            handle.readline()
            reader = csv.DictReader(handle)
            rows = list(reader)
        out[rpm] = {k: np.array([float(r[k]) for r in rows]) for k in rows[0]}
    return out


def _legend_above(ax) -> None:
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.01), ncol=4, frameon=False, fontsize=12)


def sweep_theta_plot(sweep, column: str, ylabel: str, name: str, *, threshold=False) -> Path:
    fig, ax = plt.subplots(figsize=(7.6, 4.2))
    for rpm in RPMS:
        d = sweep[rpm]
        ax.plot(d["theta_deg"], d[column], color=RPM_COLOURS[rpm], lw=1.4, label=f"{rpm} rpm")
    if threshold:
        ax.axhline(CONTACT_UM, color="#5c6068", lw=0.9, ls="--")
        ax.axhline(0.0, color="#5c6068", lw=0.6)
        ax.text(362, CONTACT_UM, " $4\\sigma$", va="center", fontsize=12, color="#5c6068")
    ax.set_xlabel("크랭크각 $\\theta$ (°)", fontfamily=KR)
    ax.set_ylabel(ylabel, fontfamily=KR)
    ax.set_xlim(0, 360)
    ax.set_xticks(range(0, 361, 60))
    ax.grid(color="#e6e6e6", lw=0.6)
    _legend_above(ax)
    out = FIG / f"{name}.png"
    fig.savefig(out, dpi=150, bbox_inches="tight")
    plt.close(fig)
    return out


def losses_plot() -> Path:
    channels = (
        ("curved_friction_power_w", "부시 곡면막"),
        ("flat_friction_power_w", "부시 평면막"),
        ("seal_contact_friction_power_w", "로터–실린더 시일"),
        ("journal_friction_power_w", "크랭크핀 저널"),
    )
    values = {}
    for rpm in RPMS:
        z = np.load(ROOT / "results" / "cache" / "speed_sweep" / f"orbit_{rpm}rpm.npz")
        values[rpm] = [float(z[key]) for key, _ in channels]
    fig, ax = plt.subplots(figsize=(7.6, 4.4))
    width = 0.2
    colours = ("#2b6cb0", "#7fb3e6", "#b03a2e", "#5c6068")
    for k, ((_, label), colour) in enumerate(zip(channels, colours, strict=True)):
        xs = np.arange(len(RPMS)) + (k - 1.5) * width
        ax.bar(xs, [values[r][k] for r in RPMS], width, color=colour, label=label)
    ax.set_xticks(range(len(RPMS)), [f"{r}" for r in RPMS])
    ax.set_xlabel("회전수 (rpm)")
    ax.set_ylabel("마찰 손실 (W)")
    ax.grid(axis="y", color="#e6e6e6", lw=0.6)
    ax.set_axisbelow(True)
    ax.legend(
        loc="lower center",
        bbox_to_anchor=(0.5, 1.01),
        ncol=2,
        frameon=False,
        prop={"family": KR, "size": 12},
    )
    out = FIG / "losses_vs_speed.png"
    fig.savefig(out, dpi=150, bbox_inches="tight")
    plt.close(fig)
    write_dat(
        DAT / "losses_vs_speed.dat",
        ["rpm", "curved_w", "flat_w", "seal_w", "journal_w"],
        [
            point_zone(
                "speed sweep", [list(RPMS)] + [[values[r][k] for r in RPMS] for k in range(4)]
            )
        ],
        title="Friction loss by channel against speed, production orbit",
    )
    return out


def chamber_pressure_plot() -> Path:
    """p_s(theta), p_c(theta) from the port-timed rule, and the recess pressure."""

    from mochi.common.chamber import RECESS_PRESSURE_PA, build_cycle_trace, port_timed_pressures

    geometry = RotaryGeometry.default()
    trace = build_cycle_trace(geometry)
    theta = np.linspace(0.0, 2.0 * np.pi, 721)[:-1]
    ps, pc = [], []
    for t in theta:
        r = port_timed_pressures(geometry, float(t), trace)
        ps.append(r.suction_pressure_pa / 1e6)
        pc.append(r.compression_pressure_pa / 1e6)
    deg = np.degrees(theta)
    fig, ax = plt.subplots(figsize=(7.6, 4.2))
    ax.plot(deg, pc, color="#a93226", lw=1.6, label="압축(토출)실 $p_c$")
    ax.plot(deg, ps, color="#1f4e79", lw=1.6, label="흡입실 $p_s$")
    ax.axhline(
        RECESS_PRESSURE_PA / 1e6, color="#5c6068", lw=1.0, ls="--", label="리세스(배면) $p_{rec}$"
    )
    ax.set_xlabel("크랭크각 $\\theta$ (°)", fontfamily=KR)
    ax.set_ylabel("압력 (MPa abs)")
    ax.set_xlim(0, 360)
    ax.set_xticks(range(0, 361, 60))
    ax.grid(color="#e6e6e6", lw=0.6)
    ax.legend(
        loc="lower center",
        bbox_to_anchor=(0.5, 1.01),
        ncol=3,
        frameon=False,
        prop={"family": KR, "size": 12},
    )
    out = FIG / "chamber_pressure.png"
    fig.savefig(out, dpi=150, bbox_inches="tight")
    plt.close(fig)
    write_dat(
        DAT / "chamber_pressure.dat",
        ["theta_deg", "p_suction_MPa", "p_compression_MPa"],
        [point_zone("port-timed rule", [deg, ps, pc])],
        title="Port-timed chamber pressures (absolute)",
    )
    return out


def trajectory_plot() -> Path:
    """O, O_c, O_h over one revolution: snapshots every 30 deg joined O -> O_c -> O_h."""

    from mochi.common.geometry import prescribed_state

    geometry = RotaryGeometry.default()
    mm = 1e3
    fig, ax = plt.subplots(figsize=(5.6, 6.0))
    full = np.linspace(0.0, 2.0 * np.pi, 361)
    pins = np.array([prescribed_state(geometry, t).rotor_center_m for t in full]) * mm
    grooves = np.array([prescribed_state(geometry, t).cutout_center_m for t in full]) * mm
    ax.plot(pins[:, 0], pins[:, 1], color="#9ec5e8", lw=1.2)
    ax.plot(grooves[:, 0], grooves[:, 1], color="#9ec5e8", lw=3.0, solid_capstyle="round")
    angles = range(0, 360, 30)
    cmap = plt.get_cmap("Blues")
    rows = []
    for k, a in enumerate(angles):
        st = prescribed_state(geometry, np.radians(a))
        pj = np.array(st.rotor_center_m) * mm
        pg = np.array(st.cutout_center_m) * mm
        colour = cmap(0.35 + 0.6 * k / (len(angles) - 1))
        ax.plot([0, pj[0], pg[0]], [0, pj[1], pg[1]], color=colour, lw=1.1)
        # point colours as on every slide: O black, O_c green, O_h gold
        ax.plot(*pj, "o", color="#2e7d4f", ms=4)
        ax.plot(*pg, "o", color="#c98a1c", ms=4)
        rows.append([a, pj[0], pj[1], pg[0], pg[1], np.degrees(st.rotor_orientation_rad)])
        if a in (0, 90, 180, 270):
            out_dir = pj / np.hypot(*pj)
            ax.text(
                *(pj + 2.4 * out_dir),
                f"{a}°",
                fontsize=11,
                color="#1f4e79",
                ha="center",
                va="center",
            )
    ax.plot([0], [0], "o", color="black", ms=5)
    ax.text(-1.6, -1.6, "$O$", fontsize=13)
    ax.text(4.0, -6.3, "$O_c$ 궤적: 반지름 $e$ 원", fontsize=12, color="#2e7d4f", fontfamily=KR)
    ax.text(
        1.2,
        25.5,
        "$O_h$ 궤적:\n베인 중선 위 왕복 $2e$",
        fontsize=12,
        color="#c98a1c",
        fontfamily=KR,
    )
    ax.set_aspect("equal")
    ax.set_xlim(-12, 14)
    ax.set_ylim(-7, 33)
    ax.set_xlabel("$x$ (mm)")
    ax.set_ylabel("$y$ (mm)")
    ax.grid(color="#e6e6e6", lw=0.6)
    out = FIG / "reference_point_trajectory.png"
    fig.savefig(out, dpi=150, bbox_inches="tight")
    plt.close(fig)
    rows = np.asarray(rows)
    write_dat(
        DAT / "reference_point_trajectory.dat",
        ["theta_deg", "Oj_x_mm", "Oj_y_mm", "Og_x_mm", "Og_y_mm", "phi_ref_deg"],
        [point_zone("prescribed, 30 deg", [rows[:, k] for k in range(6)])],
        title="Prescribed reference points over one revolution",
    )
    return out


def work_power_plots() -> list[Path]:
    """Per-cycle work and power, indicated and mechanical loss, against speed."""

    from dataclasses import replace

    from mochi.common.chamber import build_cycle_trace, indicated_work_j

    geometry = RotaryGeometry.default()
    trace = build_cycle_trace(geometry)
    rows = []
    for rpm in RPMS:
        f = rpm / 60.0
        wi = indicated_work_j(replace(geometry, frequency_hz=f), trace=trace)
        z = np.load(ROOT / "results" / "cache" / "speed_sweep" / f"orbit_{rpm}rpm.npz")
        loss = float(
            z["bush_friction_power_w"]
            + z["seal_contact_friction_power_w"]
            + z["journal_friction_power_w"]
        )
        rows.append([rpm, wi.net_work_j, loss / f, wi.power_w, loss])
    rows = np.asarray(rows)
    outs = []
    for name, cols, ylabel in (
        ("work_per_cycle_vs_speed", (1, 2), "사이클당 일 (J)"),
        ("power_vs_speed", (3, 4), "동력 (W)"),
    ):
        fig, ax = plt.subplots(figsize=(6.2, 4.0))
        xs = np.arange(len(RPMS))
        ax.bar(xs - 0.18, rows[:, cols[0]], 0.36, color="#1f4e79", label="지시 (P–V)")
        ax.bar(xs + 0.18, rows[:, cols[1]], 0.36, color="#a93226", label="기계 손실 (마찰 합)")
        for x, a, b in zip(xs, rows[:, cols[0]], rows[:, cols[1]], strict=True):
            ax.text(
                x - 0.18,
                a,
                f"{a:.1f}" if a < 100 else f"{a:.0f}",
                ha="center",
                va="bottom",
                fontsize=10,
            )
            ax.text(
                x + 0.18,
                b,
                f"{b:.1f}" if b < 100 else f"{b:.0f}",
                ha="center",
                va="bottom",
                fontsize=10,
            )
        ax.set_xticks(xs, [str(r) for r in RPMS])
        ax.set_xlabel("회전수 (rpm)")
        ax.set_ylabel(ylabel)
        ax.set_ylim(0, rows[:, cols].max() * 1.15)
        ax.grid(axis="y", color="#e6e6e6", lw=0.6)
        ax.set_axisbelow(True)
        ax.legend(
            loc="lower center",
            bbox_to_anchor=(0.5, 1.01),
            ncol=2,
            frameon=False,
            prop={"family": KR, "size": 12},
        )
        out = FIG / f"{name}.png"
        fig.savefig(out, dpi=150, bbox_inches="tight")
        plt.close(fig)
        outs.append(out)
    write_dat(
        DAT / "work_power_vs_speed.dat",
        ["rpm", "indicated_J_per_cycle", "loss_J_per_cycle", "indicated_W", "loss_W"],
        [point_zone("speed sweep", [rows[:, k] for k in range(5)])],
        title="Indicated and mechanical-loss work per cycle and power",
    )
    return outs


def main() -> int:
    _style()
    geometry = RotaryGeometry.default()
    data = compute_orbit_data(geometry, cache_path=ROOT / "results" / "cache" / "orbit_window.npz")
    rows, candidates = visibility(geometry, data)
    written = [window_view(geometry, data, a, candidates) for a in ANGLES]
    written += visibility_plot(rows)
    sweep = _sweep()
    written += [
        sweep_theta_plot(
            sweep,
            "out_curved_sep_um",
            "$B_D$ 곡면 최소 분리 (µm)",
            "sweep_out_curved_separation",
            threshold=True,
        ),
        sweep_theta_plot(
            sweep,
            "in_curved_sep_um",
            "$B_S$ 곡면 최소 분리 (µm)",
            "sweep_in_curved_separation",
            threshold=True,
        ),
        sweep_theta_plot(
            sweep,
            "out_flat_sep_um",
            "$B_D$ 평면 최소 분리 (µm)",
            "sweep_out_flat_separation",
            threshold=True,
        ),
        sweep_theta_plot(
            sweep, "out_ec_um", "$B_D$ 편심 $|\\mathbf{e}_h|$ (µm)", "sweep_out_eccentricity"
        ),
        losses_plot(),
        chamber_pressure_plot(),
        trajectory_plot(),
        *work_power_plots(),
    ]
    k_min = {n: int(np.argmin(rows[:, c])) for n, c in (("in", 1), ("out", 2))}
    print(
        "min visible:",
        {n: (round(100 * rows[k, 1 + (n == "out")]), rows[k, 0]) for n, k in k_min.items()},
    )
    print("roller covers window:", f"{100 * rows[:, 3].min():.0f}-{100 * rows[:, 3].max():.0f} %")
    print(
        "patch candidate area (mm2):",
        {n: round(len(v) * 0.04**2, 2) for n, v in candidates.items()},
    )
    for p in written:
        print("wrote", p.relative_to(ROOT))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
