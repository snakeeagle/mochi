"""Film-grid convergence of the end flows for the dug-bush cases.

    PYTHONPATH=src python scripts/clearance_flow_field.py probe <case> <n_s> <n_beta>   # each grid
    PYTHONPATH=src python scripts/clearance_grid_convergence.py <case> [<case> ...]

Each grid is a full orbit (``mochi.film9.io.PRODUCTION`` with the flat grid ``n_s`` and the curved
grid ``n_beta`` overridden) probed by ``scripts/clearance_flow_field.py``; the production grid
(81 / 121) is that script's own probe of the case. For every grid the films are re-solved at
the 180 sampled crank angles of the last revolution and the oil mass flow rho q H at both ends
of the four films is taken (mg/s, + toward the piece's chamber).

Measure: at each crank angle the flow difference between two grids, and its RMS over the
cycle -- the mean change per crank angle,

    E(a, b) = sqrt( mean_theta mean_ends (mdot_a(theta) - mdot_b(theta))^2 ),

between successive grids and against the finest. Also over the frames where the gap flow is
lubrication-valid in both grids (Re_q = |q| / nu < 1000), and the cycle scalars (bush loss,
cycle-mean end flows, discharge curved contact share) per grid.

Outputs: ``results/clearance_study/grid_convergence/`` (figures one per file, .dat, summary).
"""

from __future__ import annotations

import json
import pickle
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "scripts"), str(ROOT)]

import clearance_flow_field as cff  # noqa: E402

from mochi.common.oil import OIL, OIL_TEMPERATURE_C, density_kg_m3  # noqa: E402
from mochi.film9.io import physics_fingerprint, point_zone, write_dat  # noqa: E402

OUT = ROOT / "results" / "clearance_study" / "grid_convergence"
RHO = density_kg_m3(OIL_TEMPERATURE_C, OIL)
NU = cff.fff.LUBRICANT_VISCOSITY_PA_S / RHO
FILMS = [n for n, *_ in cff.FILMS]
CONTACT_M = 4 * 0.53e-6


def grid_runs(case: str) -> dict[tuple[int, int], Path]:
    """(n_s, n_beta) -> probe folder, coarse to fine. Every grid (81 / 121 included) has its
    own folder under ``flow_field/grid``; the study's own probe is not mixed in."""

    runs = {}
    for d in (cff.OUT / "grid").glob(f"{case}_ns*_nb*"):
        if (d / "probe.pkl").exists():
            n_s, n_b = d.name[len(case) + 3 :].split("_nb")
            runs[(int(n_s), int(n_b))] = d
    return dict(sorted(runs.items(), key=lambda kv: kv[0][1]))


def load(folder: Path) -> dict:
    blob = pickle.loads((folder / "probe.pkl").read_bytes())
    if blob["fingerprint"] != physics_fingerprint():
        raise SystemExit(f"{folder.name}: probe from physics {blob['fingerprint']}")
    th, fl, height = cff._fields(blob["records"])
    flow = np.stack(  # (film-end, theta), mg/s
        [
            np.array([f["q"][end] for f in fl[n]]) * RHO * height[n] * 1e6
            for n in FILMS
            for end in (0, -1)
        ]
    )
    re_q = np.max([[np.abs(f["q"]).max() / NU for f in fl[n]] for n in FILMS], axis=0)
    z = np.load(folder / "probe_orbit.npz")
    order = np.argsort(np.mod(z["crank_angle_rad"], 2 * np.pi))
    sep = z["out_curved_separation_m"][order]
    return {
        "theta": th,
        "flow": flow,
        "valid": re_q < 1000.0,
        "loss_w": float(z["bush_friction_power_w"]),
        "out_contact_pct": float(np.mean(sep < CONTACT_M) * 100),
        "out_sep_um": sep * 1e6,
        "mean_flow": flow.mean(axis=1),
    }


def rms(a: dict, b: dict, valid_only: bool = False) -> float:
    d = a["flow"] - b["flow"]
    if valid_only:
        d = d[:, a["valid"] & b["valid"]]
    return float(np.sqrt(np.mean(d**2)))


def analyse(case: str) -> dict:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams["font.family"] = ["Times New Roman", "Malgun Gothic"]
    plt.rcParams["mathtext.fontset"] = "stix"
    plt.rcParams["axes.unicode_minus"] = False
    runs = grid_runs(case)
    grids = list(runs)
    data = {g: load(runs[g]) for g in grids}
    for g in grids[1:]:
        assert np.allclose(data[g]["theta"], data[grids[0]]["theta"]), g
    fine = data[grids[-1]]
    rows = []
    for k, g in enumerate(grids):
        d = data[g]
        prev = data[grids[k - 1]] if k else None
        rows.append(
            {
                "n_s": g[0],
                "n_beta": g[1],
                "E_successive_mg_s": rms(d, prev) if prev else float("nan"),
                "E_successive_valid_mg_s": rms(d, prev, True) if prev else float("nan"),
                "E_vs_finest_mg_s": rms(d, fine) if g != grids[-1] else float("nan"),
                "E_vs_finest_valid_mg_s": rms(d, fine, True) if g != grids[-1] else float("nan"),
                "sep_rms_successive_um": float(
                    np.sqrt(np.mean((d["out_sep_um"] - prev["out_sep_um"]) ** 2))
                )
                if prev
                else float("nan"),
                "flow_rms_mg_s": float(np.sqrt(np.mean(d["flow"] ** 2))),
                "flow_rms_valid_mg_s": float(np.sqrt(np.mean(d["flow"][:, d["valid"]] ** 2))),
                "invalid_frames": int((~d["valid"]).sum()),
                **{  # per film, both ends: the smooth flat films vs the rattling curved ones
                    f"E_successive_{n}_mg_s": float(
                        np.sqrt(np.mean((d["flow"] - prev["flow"])[2 * i : 2 * i + 2] ** 2))
                    )
                    if prev
                    else float("nan")
                    for i, n in enumerate(FILMS)
                },
                "loss_w": d["loss_w"],
                "out_contact_pct": d["out_contact_pct"],
                **{
                    f"mean_{n}_{e}_mg_s": float(d["mean_flow"][2 * i + j])
                    for i, n in enumerate(FILMS)
                    for j, e in enumerate(("recess", "chamber"))
                },
            }
        )
    out = OUT / case
    out.mkdir(parents=True, exist_ok=True)
    (out / "summary.json").write_text(json.dumps(rows, indent=1), encoding="utf-8")
    cols = list(rows[0])
    write_dat(
        out / "grid_convergence.dat",
        cols,
        [point_zone(case, [np.array([r[c] for r in rows], dtype=float) for c in cols])],
        title=f"{case}: end-flow change between film grids (RMS over the 180 crank angles of "
        f"the last revolution, all 8 film ends), physics {physics_fingerprint()}",
    )

    nb = np.array([r["n_beta"] for r in rows], dtype=float)
    figs = (
        ("successive_change", "E_successive", "인접 격자 간 변화 (RMS, mg/s)"),
        ("change_vs_finest", "E_vs_finest", "최세 격자 대비 차이 (RMS, mg/s)"),
    )
    for stem, key, ylabel in figs:
        fig, ax = plt.subplots(figsize=(5.6, 3.8), dpi=150)
        for suffix, style, lab in (
            ("", "o-", "전 프레임"),
            ("_valid", "s--", "$Re_q<1000$ 프레임"),
        ):
            y = np.array([r[f"{key}{suffix}_mg_s"] for r in rows])
            ok = np.isfinite(y)
            ax.loglog(nb[ok], y[ok], style, lw=1.4, ms=5, label=lab)
        ax.set_xlabel(r"격자: 평면 $N_s$ / 곡면 $N_\beta$ 절점", fontfamily="Malgun Gothic")
        ax.set_ylabel(ylabel, fontfamily="Malgun Gothic")
        ax.set_xticks(nb)
        ax.set_xticklabels([f"{r['n_s']}/{r['n_beta']}" for r in rows], fontsize=8)
        ax.minorticks_off()
        ax.grid(alpha=0.3, which="both")
        ax.legend(
            loc="lower center",
            bbox_to_anchor=(0.5, 1.01),
            ncol=2,
            frameon=False,
            prop={"family": "Malgun Gothic", "size": 9},
        )
        fig.tight_layout()
        fig.savefig(out / f"{stem}.png")
        plt.close(fig)
    return {"case": case, "rows": rows}


def window_traces(case: str, lo: float = 0.0, hi: float = 150.0) -> None:
    """Discharge-piece curved separation and recess-end flow against crank angle for every
    grid inside the rattling window, one plot per file, with the .dat beside them."""

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams["font.family"] = ["Times New Roman", "Malgun Gothic"]
    plt.rcParams["mathtext.fontset"] = "stix"
    plt.rcParams["axes.unicode_minus"] = False
    runs = grid_runs(case)
    data = {g: load(runs[g]) for g in runs}
    th = next(iter(data.values()))["theta"]
    sel = (th >= lo) & (th <= hi)
    out = OUT / case
    k_rec = 2 * FILMS.index("out_curved")
    cmap = plt.get_cmap("viridis")
    panels = (
        (
            "out_curved_separation_window",
            lambda d: d["out_sep_um"],
            "토출 곡면 최소 간극 (µm)",
            False,
        ),
        (
            "out_curved_recess_flow_window",
            lambda d: d["flow"][k_rec],
            "토출 곡면 리세스 끝 유량 (mg/s)",
            True,
        ),
    )
    for stem, get, ylabel, symlog in panels:
        fig, ax = plt.subplots(figsize=(6.4, 3.8), dpi=150)
        for i, (g, d) in enumerate(data.items()):
            ax.plot(
                th[sel],
                get(d)[sel],
                lw=1.2,
                color=cmap(i / max(len(data) - 1, 1)),
                label=f"{g[0]}/{g[1]}",
            )
        if symlog:
            ax.set_yscale("symlog", linthresh=100.0)
        ax.set_xlim(lo, hi)
        ax.set_xlabel(r"크랭크각 $\theta$ (°)", fontfamily="Malgun Gothic")
        ax.set_ylabel(ylabel, fontfamily="Malgun Gothic")
        ax.grid(alpha=0.3)
        ax.legend(
            loc="lower center",
            bbox_to_anchor=(0.5, 1.01),
            ncol=5,
            frameon=False,
            fontsize=8.5,
            title="격자 (평면 / 곡면 절점)",
            title_fontproperties={"family": "Malgun Gothic", "size": 9},
        )
        fig.tight_layout()
        fig.savefig(out / f"{stem}.png")
        plt.close(fig)
    names = ["theta_deg"]
    cols = [th[sel]]
    for g, d in data.items():
        names += [f"sep_um_ns{g[0]}_nb{g[1]}", f"mdot_rec_mg_s_ns{g[0]}_nb{g[1]}"]
        cols += [d["out_sep_um"][sel], d["flow"][k_rec][sel]]
    write_dat(
        out / "out_curved_window.dat",
        names,
        [point_zone(case, cols)],
        title=f"{case}: discharge curved film, minimum separation and recess-end mass flow "
        f"(+ toward the chamber) per film grid, {lo:g}-{hi:g} deg, physics {physics_fingerprint()}",
    )


if __name__ == "__main__":
    for c in sys.argv[1:]:
        res = analyse(c)
        window_traces(c)
        print(f"== {c}")
        for r in res["rows"]:
            print(
                f"  ns {r['n_s']:4d} nb {r['n_beta']:4d} | E_succ {r['E_successive_mg_s']:10.1f} "
                f"(valid {r['E_successive_valid_mg_s']:8.2f}) | E_fine "
                f"{r['E_vs_finest_mg_s']:10.1f}"
                f" (valid {r['E_vs_finest_valid_mg_s']:8.2f}) | flow rms "
                f"{r['flow_rms_mg_s']:9.1f} (valid {r['flow_rms_valid_mg_s']:6.2f}) | bad "
                f"{r['invalid_frames']:3d} | loss {r['loss_w']:6.1f} W | out contact "
                f"{r['out_contact_pct']:4.1f}% | sep d {r['sep_rms_successive_um']:7.2f} um"
            )
            print(
                "      per film E_succ: "
                + "  ".join(f"{n} {r[f'E_successive_{n}_mg_s']:9.2f}" for n in FILMS)
            )
