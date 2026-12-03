"""Figures and Tecplot data for the BDF-versus-explicit integrator study.

Inputs are the ``.npz`` runs in ``results/data/integrator/`` (``explicit_integrator_study.py``
for RK4/RKC, the BDF references beside them). Outputs, one plot per file::

    results/integrator/prod_piece_position_difference.png   |BDF - RKC|, piece centres
    results/integrator/prod_piece_attitude_difference.png   |BDF - RKC|, piece attitudes
    results/integrator/prod_roller_difference.png           |BDF - RKC|, journal eccentricity
    results/integrator/prod_piece_x_in.png / _out.png        piece centre across the vane
    results/integrator/rig_seat_separation.png              suction seat film until it closes
    results/integrator/rig_film_upper.png / _lower.png      sensor films vs J08 Fig. 8
    results/data/integrator/prod_bdf_vs_rkc.dat             every state, both integrators
    results/data/integrator/rig_runs.dat                    rig films and seat separation
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

from mochi.film9.io import point_zone, write_dat  # noqa: E402

DATA = ROOT / "results" / "data" / "integrator"
FIGS = ROOT / "results" / "integrator"
INK, BLUE, ORANGE, GREEN, GREY = "#1b2530", "#3d7fc1", "#e8752a", "#5aae61", "#8a9099"

STATE_NAMES = ("e_jx", "e_jy", "dphi_r", "x_IN", "y_IN", "phi_IN", "x_OUT", "y_OUT", "phi_OUT")
STATE_LABELS = (
    r"$e_{cx}$",
    r"$e_{cy}$",
    r"$\delta\varphi_r$",
    r"$x_{p,\mathrm{IN}}$",
    r"$y_{p,\mathrm{IN}}$",
    r"$\varphi_\mathrm{IN}$",
    r"$x_{p,\mathrm{OUT}}$",
    r"$y_{p,\mathrm{OUT}}$",
    r"$\varphi_\mathrm{OUT}$",
)
SCALE = np.array([1e6, 1e6, 180 / np.pi] * 3)
UNIT = ("um", "um", "deg") * 3


def _style():
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams["font.family"] = ["Times New Roman", "Malgun Gothic"]
    plt.rcParams["mathtext.fontset"] = "stix"
    plt.rcParams["axes.unicode_minus"] = False
    return plt


def _legend_above(ax, ncol):
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.02), ncol=ncol, fontsize=9, frameon=False)


def _bdf_on(grid_t, bdf):
    return np.vstack(
        [np.interp(grid_t, bdf["t"], bdf["y"][i], left=np.nan, right=np.nan) for i in range(18)]
    )


def production_films(t, y) -> np.ndarray:
    """Minimum solved film (µm) of IN curved, IN flat, OUT curved, OUT flat at each sample.

    Read from the film solvers inside one rhs call, in the order the rhs calls them.
    """

    from explicit_capture import capture_production

    import mochi.film9.dynamics as rbd

    log: list[float] = []
    flat, arc = rbd.flat_slider_film, rbd.arc_film_force

    def flat_probe(*a, **k):
        out = flat(*a, **k)
        log.append(out.min_film_thickness_m)
        return out

    def arc_probe(*a, **k):
        out = arc(*a, **k)
        log.append(out.min_film_thickness_m)
        return out

    rhs = capture_production(4)["rhs"]
    rbd.flat_slider_film, rbd.arc_film_force = flat_probe, arc_probe
    try:
        rows = []
        for k in range(t.size):
            log.clear()
            rhs(t[k], y[:, k])
            rows.append(log[:4])
    finally:
        rbd.flat_slider_film, rbd.arc_film_force = flat, arc
    return np.array(rows).T * 1e6


def production(plt, tag: str, fine_tag: str | None):
    run = np.load(DATA / f"prod_{tag}.npz")
    bdf = np.load(DATA / "prod_bdf.npz")
    omega = float(run["omega"])
    t, y = run["t"], run["y"]
    ok = np.all(np.isfinite(y), axis=0)
    t, y = t[ok], y[:, ok]
    yb = _bdf_on(t, bdf)
    theta = np.degrees(omega * t) % 360.0
    order = np.argsort(theta)
    diff = (y[:9] - yb[:9]) * SCALE[:, None]

    fine = None
    if fine_tag and (DATA / f"prod_{fine_tag}.npz").exists():
        f = np.load(DATA / f"prod_{fine_tag}.npz")
        common = np.intersect1d(np.round(f["t"], 12), np.round(t, 12))
        if common.size > 1:
            fi = np.isin(np.round(f["t"], 12), common) & np.all(np.isfinite(f["y"]), axis=0)
            ci = np.isin(np.round(t, 12), np.round(f["t"][fi], 12))
            fine = (ci, (f["y"][:9, fi] - y[:9, ci]) * SCALE[:, None])

    print(
        f"production: {tag}, dt {float(run['dt']):.3g} s, status {run['status']}, "
        f"{t.size} samples, swept {np.degrees(omega * (t[-1] - t[0])):.2f} deg"
    )
    print(
        f"  {'state':<9}{'BDF range':>12}{'max|BDF-RKC|':>14}{'RMS':>11}"
        + (f"{'max|RKC dt/2 - RKC dt|':>24}" if fine else "")
        + "  unit"
    )
    stats = []
    for i in range(9):
        rng = np.ptp(yb[i] * SCALE[i])
        row = [rng, np.abs(diff[i]).max(), np.sqrt(np.mean(diff[i] ** 2))]
        if fine:
            row.append(np.abs(fine[1][i]).max())
        stats.append(row)
        print(
            f"  {STATE_NAMES[i]:<9}"
            + "".join(
                f"{v:12.4g}"
                if k == 0
                else f"{v:14.4g}"
                if k == 1
                else f"{v:11.4g}"
                if k == 2
                else f"{v:24.4g}"
                for k, v in enumerate(row)
            )
            + f"  {UNIT[i]}"
        )

    film_names = ("h_curved_IN", "h_flat_IN", "h_curved_OUT", "h_flat_OUT")
    film_labels = (
        r"$h_{c,\mathrm{IN}}$",
        r"$h_{f,\mathrm{IN}}$",
        r"$h_{c,\mathrm{OUT}}$",
        r"$h_{f,\mathrm{OUT}}$",
    )
    films_b = production_films(t, yb)
    films_r = production_films(t, y)
    film_diff = films_r - films_b
    print(f"  {'film':<13}{'BDF min':>9}{'BDF max':>9}{'max|BDF-RKC|':>14}{'RMS':>10}  um")
    for k in range(4):
        print(
            f"  {film_names[k]:<13}{films_b[k].min():9.3f}{films_b[k].max():9.3f}"
            f"{np.abs(film_diff[k]).max():14.4g}{np.sqrt(np.mean(film_diff[k] ** 2)):10.4g}"
        )

    names = ["theta_deg"]
    cols = [theta[order]]
    for k in range(4):
        names += [f"{film_names[k]}_um_bdf", f"{film_names[k]}_um_rkc", f"{film_names[k]}_um_diff"]
        cols += [films_b[k][order], films_r[k][order], film_diff[k][order]]
    for i in range(9):
        base = f"{STATE_NAMES[i]}_{UNIT[i]}"
        names += [f"{base}_bdf", f"{base}_rkc", f"{base}_diff"]
        cols += [(yb[i] * SCALE[i])[order], (y[i] * SCALE[i])[order], diff[i][order]]
    write_dat(
        DATA / "prod_bdf_vs_rkc.dat",
        names,
        [point_zone(f"production, BDF rtol 1e-5 vs RKC dt {float(run['dt']):.3g} s", cols)],
        title="Production 9-DOF states over one revolution: BDF vs explicit RKC",
    )

    FIGS.mkdir(parents=True, exist_ok=True)
    groups = (
        ("prod_piece_position_difference.png", (3, 4, 6, 7), "조각 중심 |BDF − RKC| (µm)"),
        ("prod_piece_attitude_difference.png", (5, 8), "조각 자세 |BDF − RKC| (deg)"),
        ("prod_roller_difference.png", (0, 1), "저널 편심 |BDF − RKC| (µm)"),
    )
    colours = (BLUE, ORANGE, GREEN, INK)
    for name, idx, ylabel in groups:
        fig, ax = plt.subplots(figsize=(8.0, 4.4), dpi=140)
        for c, i in zip(colours, idx, strict=False):
            ax.semilogy(
                theta[order],
                np.maximum(np.abs(diff[i][order]), 1e-12),
                color=c,
                lw=1.2,
                label=STATE_LABELS[i],
            )
        ax.set_xlim(0, 360)
        ax.set_xticks(range(0, 361, 60))
        ax.set_xlabel("크랭크각 θ (deg)")
        ax.set_ylabel(ylabel)
        ax.grid(True, which="both", color="#eef0f3")
        _legend_above(ax, len(idx))
        fig.tight_layout()
        fig.savefig(FIGS / name)
        plt.close(fig)

    fig, ax = plt.subplots(figsize=(8.0, 4.4), dpi=140)
    for c, k in zip(colours, range(4), strict=True):
        ax.semilogy(
            theta[order],
            np.maximum(np.abs(film_diff[k][order]), 1e-9),
            color=c,
            lw=1.2,
            label=film_labels[k],
        )
    ax.set_xlim(0, 360)
    ax.set_xticks(range(0, 361, 60))
    ax.set_xlabel("크랭크각 θ (deg)")
    ax.set_ylabel("최소 유막 |BDF − RKC| (µm)")
    ax.grid(True, which="both", color="#eef0f3")
    _legend_above(ax, 4)
    fig.tight_layout()
    fig.savefig(FIGS / "prod_film_difference.png")
    plt.close(fig)

    # The pieces slide ~9 mm along the vane, so the motion that matters is across it: x_p,
    # the flat-film direction, which moves only tenths of a micrometre.
    for k, side in ((3, "in"), (6, "out")):
        fig, ax = plt.subplots(figsize=(8.0, 4.4), dpi=140)
        ax.plot(theta[order], (yb[k] * 1e6)[order], color=GREY, lw=3.0, label="BDF, rtol 1e-5")
        ax.plot(
            theta[order], (y[k] * 1e6)[order], color=ORANGE, lw=1.1, ls="--", label="RKC, Δt = 2 µs"
        )
        ax.set_xlim(0, 360)
        ax.set_xticks(range(0, 361, 60))
        ax.set_xlabel("크랭크각 θ (deg)")
        sub = r"\mathrm{IN}" if side == "in" else r"\mathrm{OUT}"
        ax.set_ylabel(rf"$x_{{p,{sub}}}$ (µm)")
        ax.ticklabel_format(axis="y", useOffset=False)
        ax.grid(True, color="#eef0f3")
        _legend_above(ax, 2)
        fig.tight_layout()
        fig.savefig(FIGS / f"prod_piece_x_{side}.png")
        plt.close(fig)
    return stats


def film_overlays(plt):
    """Curved films over one revolution from every production run, and their Tecplot file."""

    runs = {}
    base = np.load(DATA / "prod_rkc_dt2e-6.npz")
    t = base["t"]
    omega = float(base["omega"])
    theta = np.degrees(omega * t) % 360.0
    order = np.argsort(theta)
    sources = (
        ("BDF, rtol 1e-5", "bdf_rtol1e5", DATA / "prod_bdf.npz", GREY, 3.0, "-"),
        ("BDF, rtol 1e-7", "bdf_rtol1e7", DATA / "prod_bdf_tight.npz", GREEN, 1.6, "-"),
        ("RKC, Δt = 2 µs", "rkc_dt2us", DATA / "prod_rkc_dt2e-6.npz", ORANGE, 1.2, "--"),
        ("RKC, Δt = 1 µs", "rkc_dt1us", DATA / "prod_rkc_dt1e-6.npz", INK, 1.0, ":"),
    )
    for label, key, path, colour, width, style in sources:
        if not path.exists():
            continue
        run = np.load(path)
        y = _bdf_on(t, run) if "bdf" in path.name else run["y"]
        runs[label] = (production_films(t, y), colour, width, style, key)

    names = ["theta_deg"]
    cols = [theta[order]]
    for films, *_style, key in runs.values():
        for k, film in enumerate(("hc_in", "hf_in", "hc_out", "hf_out")):
            names.append(f"{film}_um_{key}")
            cols.append(films[k][order])
    write_dat(
        DATA / "prod_films_by_integrator.dat",
        names,
        [point_zone("production minimum films, every integrator run", cols)],
        title="Production minimum film thickness over one revolution, by integrator",
    )

    for k, name, label in (
        (0, "in", r"$h_{c,\mathrm{IN}}$ (µm)"),
        (2, "out", r"$h_{c,\mathrm{OUT}}$ (µm)"),
    ):
        fig, ax = plt.subplots(figsize=(8.0, 4.4), dpi=140)
        for run_label, (films, colour, width, style, _key) in runs.items():
            ax.plot(
                theta[order], films[k][order], color=colour, lw=width, ls=style, label=run_label
            )
        ax.set_xlim(0, 360)
        ax.set_xticks(range(0, 361, 60))
        ax.set_xlabel("크랭크각 θ (deg)")
        ax.set_ylabel(label)
        if k == 2:
            ax.set_yscale("log")
        ax.grid(True, which="both", color="#eef0f3")
        _legend_above(ax, len(runs))
        fig.tight_layout()
        fig.savefig(FIGS / f"prod_film_curved_{name}.png")
        plt.close(fig)


def rig(plt):
    import _film_probe as probe
    from explicit_capture import capture_rig

    import mochi.film9.reference as R
    from mochi.film9.reference import load_measurement

    geo = R.RigGeometry()
    ref = geo.reference
    omega = ref.angular_speed_rad_s
    sensor = 0.5 * ref.sensor_spacing_m
    blade_half = 0.5 * ref.blade_thickness_m
    chord = geo.chord_offset_m

    def films(t, y):
        th = omega * t
        psi = ref.swing_angle_rad(th) + y[2]
        _, n = R._unit(psi)
        pin = ref.eccentricity_m * np.array([np.cos(th), np.sin(th)])
        gap = float((y[3:5] - (pin + y[0:2])) @ n) + chord - blade_half
        tilt = y[5] - psi
        return (gap + sensor * tilt) * 1e6, (gap - sensor * tilt) * 1e6

    rhs = capture_rig(1)["rhs"]

    def seat_sep(t, y):
        probe.LOG.clear()
        rhs(t, y)
        return probe.LOG[1][1] * 1e6

    runs = {}
    bdf = np.load(DATA / "rig_bdf.npz")
    tb = bdf["t"][:: max(1, bdf["t"].size // 3000)]
    yb = bdf["y"][:, :: max(1, bdf["t"].size // 3000)]
    runs["BDF, 90° 시작"] = (tb, yb, GREY)
    rk = np.load(DATA / "rig_rk4_dt1e-8.npz")
    ok = np.all(np.isfinite(rk["y"]), axis=0)
    tail = np.load(DATA / "rig_rk4_tail.npy") if (DATA / "rig_rk4_tail.npy").exists() else None
    runs["RK4, 90° 시작"] = (rk["t"][ok], rk["y"][:, ok], BLUE)
    for start, colour in ((90, INK), (180, GREEN), (270, ORANGE)):
        path = DATA / f"rig_rkc_start{start}.npz"
        if start == 270 and (DATA / "rig_rkc_auto270.npz").exists():
            path = DATA / "rig_rkc_auto270.npz"
        if path.exists():
            r = np.load(path)
            ok = np.all(np.isfinite(r["y"]), axis=0)
            if ok.sum() > 1:
                runs[f"RKC, {start}° 시작"] = (r["t"][ok], r["y"][:, ok], colour)

    zones = []
    fig, ax = plt.subplots(figsize=(8.0, 4.4), dpi=140)
    for label, (t, y, colour) in runs.items():
        theta = np.degrees(omega * t)
        sep = np.array([seat_sep(t[k], y[:, k]) for k in range(t.size)])
        keep = theta <= theta[0] + 40.0
        ax.plot(theta[keep], np.clip(sep[keep], -20, None), color=colour, lw=1.4, label=label)
        hu, hl = np.array([films(t[k], y[:, k]) for k in range(t.size)]).T
        zones.append(
            point_zone(label.replace("°", " deg").replace("시작", "start"), [theta, sep, hu, hl])
        )
    if tail is not None:
        zones.append(
            point_zone(
                "RK4 90 deg start, last 1.7 deg before overflow",
                [tail[:, 0], tail[:, 2], np.full(len(tail), np.nan), np.full(len(tail), np.nan)],
            )
        )
    ax.axhline(0.0, color="#c0392b", lw=1.0, ls=":")
    ax.set_xlabel("크랭크각 θ (deg)")
    ax.set_ylabel("흡입측 조각 시트 최소 간극 (µm)")
    ax.grid(True, color="#eef0f3")
    _legend_above(ax, 3)
    fig.tight_layout()
    FIGS.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIGS / "rig_seat_separation.png")
    plt.close(fig)
    write_dat(
        DATA / "rig_runs.dat",
        ["theta_deg", "seat_sep_um", "h_upper_um", "h_lower_um"],
        zones,
        title="Reference rig: suction seat separation and sensor films per run",
    )

    angles, hu_m, hl_m = load_measurement()
    for edge, meas, name in ((0, hu_m, "upper"), (1, hl_m, "lower")):
        fig, ax = plt.subplots(figsize=(8.0, 4.4), dpi=140)
        ax.plot(angles, meas, "o", color=INK, ms=3.5, label="J08 측정")
        for label in ("BDF, 90° 시작", "RK4, 90° 시작"):
            t, y, colour = runs[label]
            theta = np.degrees(omega * t)
            val = np.array([films(t[k], y[:, k])[edge] for k in range(t.size)])
            keep = theta <= 105.0  # past here the suction piece is inside its seat
            ax.plot(
                theta[keep],
                val[keep],
                color=colour,
                lw=2.0 if "BDF" in label else 1.0,
                ls="-" if "BDF" in label else "--",
                label=label + " (≤105°)",
            )
        ax.axvspan(105.0, 360.0, color="#f3d9d4", alpha=0.5, lw=0, label="모델 해 없음")
        ax.set_xlim(0, 360)
        ax.set_xticks(range(0, 361, 60))
        ax.set_xlabel("크랭크각 θ (deg)")
        ax.set_ylabel(rf"$h_{{{'u' if edge == 0 else 'l'}}}$ (µm)")
        ax.grid(True, color="#eef0f3")
        _legend_above(ax, 4)
        fig.tight_layout()
        fig.savefig(FIGS / f"rig_film_{name}.png")
        plt.close(fig)


def main(argv=None) -> int:
    plt = _style()
    tag = argv[0] if argv else "rkc_dt2e-6"
    fine = argv[1] if argv and len(argv) > 1 else "rkc_dt1e-6"
    production(plt, tag, fine)
    film_overlays(plt)
    rig(plt)
    print(f"wrote figures to {FIGS} and data to {DATA}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
