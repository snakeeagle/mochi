"""Helmholtz check of the oil pocket against the plunger forcing spectrum (2026-11-09).

    PYTHONPATH=src python scripts/oil_pocket_helmholtz.py

Reads ``results/oil_pocket/pocket_volume_1um.dat`` (V_o every 0.5 deg, prescribed motion) and
``results/oil_pocket/summary.json`` (lowest Helmholtz frequency over the cycle, from
``oil_pocket_pumping.py``). The plunger flow Q_o = -omega dV_o/dtheta is split into crank
harmonics n * 60 Hz by a discrete Fourier transform of the volume itself (no 12-harmonic fit);
f_95 / f_99 are the frequencies below which 95 / 99 % of the forcing energy sum |Q_n|^2 lies.

Outputs ``results/oil_pocket/``: ``forcing_spectrum.png`` and ``.dat`` (harmonic amplitude and
cumulative energy fraction against frequency), ``helmholtz.json``.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from mochi.film9.io import point_zone, write_dat  # noqa: E402

OUT = ROOT / "results" / "oil_pocket"
RPM = 3600.0


def read_volume() -> tuple[np.ndarray, np.ndarray]:
    rows = []
    for line in (OUT / "pocket_volume_1um.dat").read_text(encoding="utf-8").splitlines():
        parts = line.split()
        try:
            rows.append([float(parts[0]), float(parts[1])])
        except (ValueError, IndexError):
            continue
    a = np.array(rows)
    return a[:, 0], a[:, 1] * 1e-6  # deg, m3


def main() -> int:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams["font.family"] = ["Times New Roman", "Malgun Gothic"]
    plt.rcParams["mathtext.fontset"] = "stix"
    plt.rcParams["axes.unicode_minus"] = False
    plt.rcParams["font.size"] = 13

    deg, v = read_volume()
    if not np.allclose(np.diff(deg), deg[1] - deg[0]) or deg[0] != 0.0:
        raise ValueError("V_o must be on a uniform crank-angle grid starting at 0 deg")
    f_rot = RPM / 60.0
    omega = 2.0 * np.pi * f_rot
    c = np.fft.rfft(v) / v.size  # V_o = sum c_n exp(i n theta)
    n = np.arange(c.size)[1:]
    if v.size % 2 == 0:
        n = n[:-1]  # drop the Nyquist bin
    q_amp = 2.0 * n * omega * np.abs(c[n])  # one-sided amplitude of Q_o (m3/s)
    energy = q_amp**2
    cum = np.cumsum(energy) / energy.sum()
    freq = n * f_rot

    def f_at(level: float) -> float:
        return float(freq[np.searchsorted(cum, level)])

    s = json.loads((OUT / "summary.json").read_text(encoding="utf-8"))
    helm = s["helmholtz_hz"]
    f_h = {"K1.5GPa": helm["K1.5GPa_min_over_cycle"], "K0.2GPa": helm["K0.2GPa_min_over_cycle"]}
    f95, f99 = f_at(0.95), f_at(0.99)
    out = {
        "source": "pocket_volume_1um.dat (0.5 deg, prescribed motion); DFT of V_o",
        "rotation_hz": f_rot,
        "harmonics": int(n.size),
        "energy_fraction_first_harmonic": float(cum[0]),
        "f95_hz": f95,
        "f99_hz": f99,
        "f_H_min_hz": f_h,
        "ratio_fH_min_to_f95": {k: val / f95 for k, val in f_h.items()},
        "ratio_fH_min_to_f99": {k: val / f99 for k, val in f_h.items()},
        "Q_amp_at_fH_K0.2GPa_cm3_s": float(np.interp(f_h["K0.2GPa"], freq, q_amp)) * 1e6,
        "Q_amp_first_harmonic_cm3_s": float(q_amp[0]) * 1e6,
        "max_compressible_diff_kpa": s["max_compressible_diff_kpa"],
    }
    (OUT / "helmholtz.json").write_text(json.dumps(out, indent=1), encoding="utf-8")

    fig, ax = plt.subplots(figsize=(4.8, 3.0), dpi=200)
    ax.vlines(freq, 1e-6, q_amp * 1e6, color="k", lw=0.8)
    ax.plot(freq, q_amp * 1e6, "k.", ms=2.5)
    ax.axvline(f95, color="0.45", ls=":", lw=1.6, label=r"$f_{95}$")
    ax.axvline(f_h["K0.2GPa"], color="k", ls="--", lw=1.3, label=r"$f_{H,\min}$ (0.2 GPa)")
    ax.axvline(f_h["K1.5GPa"], color="k", ls="-.", lw=1.3, label=r"$f_{H,\min}$ (1.5 GPa)")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(40.0, 3.0e4)
    ax.set_ylim(1e-3, 3e2)
    ax.set_xlabel(r"주파수 $f$ (Hz)", fontfamily="Malgun Gothic")
    ax.set_ylabel(r"$|Q_{o,n}|$ (cm³/s)", fontfamily="Malgun Gothic")
    ax.grid(alpha=0.3, which="major")
    ax.legend(
        loc="lower center",
        bbox_to_anchor=(0.5, 1.01),
        ncol=3,
        frameon=False,
        prop={"family": "Times New Roman", "size": 11},
        handlelength=1.6,
        columnspacing=1.0,
    )
    fig.tight_layout()
    fig.savefig(OUT / "forcing_spectrum.png")
    plt.close(fig)
    write_dat(
        OUT / "forcing_spectrum.dat",
        ["harmonic", "f_hz", "Q_amp_cm3_s", "energy_cumulative_fraction"],
        [point_zone("plunger_forcing", [n, freq, q_amp * 1e6, cum])],
        title=f"Plunger flow harmonics, 3600 rpm; f95 {f95:.0f} Hz, f_H,min "
        f"{f_h['K0.2GPa']:.0f} Hz (K_o 0.2 GPa) / {f_h['K1.5GPa']:.0f} Hz (1.5 GPa)",
    )
    print(json.dumps(out, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
