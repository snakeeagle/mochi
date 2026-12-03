"""Chamber pressures against crank angle for one operating condition (SEER A, PC 2).

Redraw of make_stage5_figures.chamber_pressure_plot (which used the chamber.py constants
6.3 / 15.2 / 16.0 kgf/cm2A) with the conditions of run_clearance_study.CONDITIONS and the
2026-11-30 colour convention (scripts/chamber_pressure_gif.py): suction side (흡입부) blue,
discharge side (토출부) red, crank side = crank-pin colour (crank-space pressure).

p_s, p_c: port-timed five-phase rule (mochi.common.chamber.port_timed_pressures), the same call
the 유막 9 자유도 runs make, with that condition's port pressures and polytropic exponent.

Run:  PYTHONPATH=src python -X utf8 scripts/chamber_pressure_plot.py [seer_a pc2]
Out:  results/chamber_pressure/<condition>/chamber_pressure.{png,dat}
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

from run_clearance_study import CONDITIONS  # noqa: E402

from mochi.common.chamber import build_cycle_trace, port_timed_pressures  # noqa: E402
from mochi.common.geometry import RotaryGeometry  # noqa: E402

OUT = ROOT / "results" / "chamber_pressure"
P_SUC, P_DIS, P_REC = "#2f6fd0", "#d9352b", "#8a939e"  # crank side: crank-pin hue, darkened to read as a line
KR = "Malgun Gothic"


def _style() -> None:
    plt.rcParams["font.family"] = ["Times New Roman", KR]
    plt.rcParams["mathtext.fontset"] = "custom"
    plt.rcParams["mathtext.rm"] = "Times New Roman"
    plt.rcParams["mathtext.it"] = "Times New Roman:italic"
    plt.rcParams["axes.unicode_minus"] = False
    plt.rcParams["font.size"] = 13


def run(key: str, trace, geometry) -> Path:
    cond = CONDITIONS[key]
    theta = np.linspace(0.0, 2.0 * np.pi, 721)[:-1]
    ps, pc = [], []
    for t in theta:
        r = port_timed_pressures(
            geometry,
            float(t),
            trace,
            suction_port_pressure_pa=cond.suction_pa,
            discharge_port_pressure_pa=cond.discharge_pa,
            polytropic_exponent=cond.polytropic_exponent,
        )
        ps.append(r.suction_pressure_pa / 1e6)
        pc.append(r.compression_pressure_pa / 1e6)
    deg = np.degrees(theta)
    ps, pc = np.array(ps), np.array(pc)
    rec = cond.recess_pa / 1e6

    folder = OUT / key
    folder.mkdir(parents=True, exist_ok=True)
    fig, ax = plt.subplots(figsize=(7.6, 4.2))
    ax.plot(deg, pc, color=P_DIS, lw=1.8, label="토출부 $p_c$")
    ax.plot(deg, ps, color=P_SUC, lw=1.8, label="흡입부 $p_s$")
    ax.axhline(rec, color=P_REC, lw=1.6, ls="--", label="크랭크 쪽(배면) $p_{rec}$")
    ax.set_xlabel("크랭크각 $\\theta$ (°)", fontfamily=KR)
    ax.set_ylabel("압력 (MPa abs)")  # rcParams: Times New Roman, Hangul falls back to Malgun Gothic
    ax.set_xlim(0, 360)
    ax.set_xticks(range(0, 361, 60))
    ax.set_ylim(0, None)
    ax.grid(color="#e6e6e6", lw=0.6)
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.01), ncol=3, frameon=False, prop={"family": KR, "size": 12})
    png = folder / "chamber_pressure.png"
    fig.savefig(png, dpi=150, bbox_inches="tight")
    plt.close(fig)

    with open(folder / "chamber_pressure.dat", "w", encoding="utf-8") as fh:
        fh.write(
            f'TITLE = "{cond.label}: port-timed chamber pressures, absolute; suction port {cond.suction_pa / 1e6:.4f} MPa, '
            f'discharge port {cond.discharge_pa / 1e6:.4f} MPa, crank side {rec:.4f} MPa, n = {cond.polytropic_exponent}"\n'
        )
        fh.write('VARIABLES = "theta_deg" "p_s_MPa" "p_c_MPa" "p_rec_MPa"\n')
        fh.write(f'ZONE T="{cond.label}", I={len(deg)}, F=POINT\n')
        for row in zip(deg, ps, pc):
            fh.write(f"{row[0]:8.2f} {row[1]:12.6f} {row[2]:12.6f} {rec:12.6f}\n")
    print(f"{key}: suction {cond.suction_pa / 1e6:.4f}, discharge {cond.discharge_pa / 1e6:.4f}, crank side {rec:.4f} MPa; "
          f"p_c max {pc.max():.3f} at {deg[pc.argmax()]:.1f} deg, p_s max {ps.max():.3f} at {deg[ps.argmax()]:.1f} deg; "
          f"p_c first reaches the delivery level at {deg[np.argmax((pc >= 1.05 * cond.discharge_pa / 1e6 - 1e-6) & (deg > 90))]:.1f} deg; "
          f"p_c at 200/250/300 deg {pc[400]:.3f}/{pc[500]:.3f}/{pc[600]:.3f}")
    return png


def main(argv: list[str]) -> int:
    _style()
    geometry = RotaryGeometry.default()
    trace = build_cycle_trace(geometry)
    for key in argv or ["seer_a", "pc2"]:
        run(key, trace, geometry)
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
