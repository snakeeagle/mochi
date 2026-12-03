"""Crank-pin journal: finite-length 2-D Reynolds vs the Ocvirk short bearing, checked against
Raimondi & Boyd (1958).

Steady, journal rotating at omega, sleeve still. Nondimensional Reynolds with
p_bar = p c^2 / (mu omega R^2), alpha from the maximum film, z_bar = z / (L/2):

    d/da (h^3 dp/da) + (D/L)^2 d/dz (h^3 dp/dz) = 6 dh/da,     h = 1 + eps cos a

Reynolds (Swift-Stieber) cavitation, p >= 0 with p = dp/da = 0 at rupture -- the "Type 2"
condition of Raimondi & Boyd III, solved as a linear complementarity problem (active set).
The short bearing drops the first term (Ocvirk; Gumbel cut). With W the load and N = omega/2pi,
the Raimondi & Boyd Sommerfeld number S = (R/C)^2 mu N / P, P = W / 2RL, is 1 / (pi W_bar_half),
W_bar_half the load integral over half the length.

Checks: (1) against Raimondi & Boyd III Table 2 (printed p. 200) at L/D = 1 and 1/2; (2) at the
crank-pin L/D = 0.744 against their L/D interpolation formula (II, Appendix Eq. [2], printed
p. 178) over the tabulated L/D = inf, 1, 1/2, 1/4. Writes one plot per file to
``results/journal_2d/`` and the numbers to ``results/data/journal_2d/finite_vs_short.dat``.

Usage::

    python scripts/journal_finite_vs_short.py
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from mochi.common.journal import JOURNAL_LENGTH_M, JOURNAL_RADIUS_M  # noqa: E402
from mochi.film9.io import point_zone, write_dat  # noqa: E402

OUT = ROOT / "results" / "journal_2d"
DAT = ROOT / "results" / "data" / "journal_2d"
KR = "Malgun Gothic"
NA, NZ = 360, 61
LD_PIN = JOURNAL_LENGTH_M / (2.0 * JOURNAL_RADIUS_M)

#: Raimondi & Boyd III, Table 2 (full journal bearing, Reynolds condition), printed p. 200:
#: eps -> (S, phi deg) for each tabulated L/D.
RB_TABLE = {
    np.inf: {0.1: (0.240, 69.10), 0.2: (0.123, 67.26), 0.4: (0.0626, 61.94), 0.6: (0.0389, 54.31),
             0.8: (0.0210, 42.22), 0.9: (0.0115, 31.62)},
    1.0: {0.1: (1.33, 79.5), 0.2: (0.631, 74.02), 0.4: (0.264, 63.10), 0.6: (0.121, 50.58),
          0.8: (0.0446, 36.24), 0.9: (0.0188, 26.45)},
    0.5: {0.1: (4.31, 81.62), 0.2: (2.03, 74.94), 0.4: (0.779, 61.45), 0.6: (0.319, 48.14),
          0.8: (0.0923, 33.31), 0.9: (0.0313, 23.66)},
    0.25: {0.1: (16.2, 82.31), 0.2: (7.57, 75.18), 0.4: (2.83, 60.86), 0.6: (1.07, 46.72),
           0.8: (0.261, 31.04), 0.9: (0.0736, 21.85)},
}  # fmt: skip


def rb_interpolate(ld: float, y_inf: float, y1: float, y_half: float, y_quarter: float) -> float:
    """Raimondi & Boyd II, Appendix Eq. [2]: performance variable at L/D between 1/4 and inf."""

    a, b, c = 1.0 - ld, 1.0 - 2.0 * ld, 1.0 - 4.0 * ld
    return (
        -a * b * c * y_inf / 8.0
        + b * c * y1 / 3.0
        - a * c * y_half / 4.0
        + a * b * y_quarter / 24.0
    ) / ld**3


def _system(eps: float, ld: float, circumferential: bool):
    a = np.linspace(0.0, 2.0 * np.pi, NA, endpoint=False)
    da = a[1] - a[0]
    dz = 1.0 / (NZ - 1)
    h = 1.0 + eps * np.cos(a)
    hp = 1.0 + eps * np.cos(a + 0.5 * da)
    hm = 1.0 + eps * np.cos(a - 0.5 * da)
    dl2 = (1.0 / ld) ** 2
    rows, cols, vals = [], [], []
    rhs = np.zeros(NA * NZ)

    def k(i, j):
        return j * NA + (i % NA)

    for j in range(NZ):
        for i in range(NA):
            n = k(i, j)
            if j == NZ - 1:  # p = 0 at the bearing end
                rows.append(n), cols.append(n), vals.append(1.0)
                continue
            diag = 0.0
            if circumferential:
                cp, cm = hp[i] ** 3 / da**2, hm[i] ** 3 / da**2
                rows += [n, n]
                cols += [k(i + 1, j), k(i - 1, j)]
                vals += [cp, cm]
                diag -= cp + cm
            cz = dl2 * h[i] ** 3 / dz**2
            rows += [n, n]
            cols += [k(i, j + 1), k(i, j - 1) if j > 0 else k(i, j + 1)]  # mirror at mid-length
            vals += [cz, cz]
            diag -= 2.0 * cz
            rows.append(n), cols.append(n), vals.append(diag)
            rhs[n] = 6.0 * (hp[i] - hm[i]) / da
    return a, dz, sp.csr_matrix((vals, (rows, cols)), shape=(NA * NZ, NA * NZ)), rhs


def solve(eps: float, ld: float, circumferential: bool = True) -> tuple[float, float]:
    """(S, attitude deg). Finite length: Reynolds condition (active set); short: Gumbel cut."""

    a, dz, matrix, rhs = _system(eps, ld, circumferential)
    if circumferential:
        m, q = (-matrix).tocsr(), -rhs
        free = np.ones(NA * NZ, dtype=bool)
        for _ in range(300):
            keep, drop = sp.diags(free.astype(float)), sp.diags((~free).astype(float))
            p = spla.spsolve((keep @ m + drop).tocsc(), np.where(free, q, 0.0))
            residual = m @ p - q
            new = (free & (p > 0.0)) | (~free & (residual < -1e-10))
            if np.array_equal(new, free):
                break
            free = new
        p = np.maximum(p, 0.0)
    else:
        p = np.maximum(spla.spsolve(matrix.tocsc(), rhs), 0.0)
    field = p.reshape(NZ, NA)
    weight = np.full(NZ, dz)
    weight[0] = weight[-1] = 0.5 * dz
    da = a[1] - a[0]
    fc = float((field * np.cos(a)).sum(axis=1) @ weight * da)
    fs = float((field * np.sin(a)).sum(axis=1) @ weight * da)
    load = np.hypot(fc, fs)
    return 1.0 / (np.pi * load), float(np.degrees(np.arctan2(fs, -fc)))


def main() -> int:
    plt.rcParams["font.family"] = ["Times New Roman", KR]
    plt.rcParams["mathtext.fontset"] = "stix"
    OUT.mkdir(parents=True, exist_ok=True)
    eps_tab = [0.1, 0.2, 0.4, 0.6, 0.8, 0.9]

    print("check vs Raimondi & Boyd III Table 2 (S, phi):")
    for ld in (1.0, 0.5):
        for e in (0.2, 0.4, 0.6, 0.8):
            s, phi = solve(e, ld)
            s_rb, phi_rb = RB_TABLE[ld][e]
            print(
                f"  L/D {ld:4.2f} eps {e:.1f}: S {s:.4f} vs {s_rb} ({(s / s_rb - 1) * 100:+.1f} %),"
                f" phi {phi:.2f} vs {phi_rb} ({phi - phi_rb:+.2f} deg)"
            )

    eps_grid = np.linspace(0.1, 0.9, 17)
    s_fin, phi_fin, s_short, phi_short = [], [], [], []
    for e in eps_grid:
        s, phi = solve(float(e), LD_PIN)
        s_fin.append(s), phi_fin.append(phi)
        s, phi = solve(float(e), LD_PIN, circumferential=False)
        s_short.append(s), phi_short.append(phi)
    s_fin, phi_fin = np.array(s_fin), np.array(phi_fin)
    s_short, phi_short = np.array(s_short), np.array(phi_short)
    tab = (np.inf, 1.0, 0.5, 0.25)
    s_rb = np.array([rb_interpolate(LD_PIN, *(RB_TABLE[k][e][0] for k in tab)) for e in eps_tab])
    phi_rb = np.array([rb_interpolate(LD_PIN, *(RB_TABLE[k][e][1] for k in tab)) for e in eps_tab])
    print(f"L/D = {LD_PIN:.3f}: 2-D vs R&B interpolation")
    for e, s, phi in zip(eps_tab, s_rb, phi_rb, strict=True):
        sf = float(np.interp(e, eps_grid, s_fin))
        pf = float(np.interp(e, eps_grid, phi_fin))
        ss = float(np.interp(e, eps_grid, s_short))
        print(
            f"  eps {e:.1f}: S 2-D {sf:.4f} / R&B {s:.4f} ({(sf / s - 1) * 100:+.1f} %), "
            f"phi {pf:.1f} / {phi:.1f}; Ocvirk S {ss:.4f} (load x{sf / ss:.2f})"
        )

    # load ratio Ocvirk / finite = S_finite / S_short (S is inverse load)
    ratio = s_fin / s_short
    fig, ax = plt.subplots(figsize=(6.0, 3.6))
    ax.plot(eps_grid, ratio, color="#c0392b", lw=1.8)
    ax.axhline(1.0, color="#000000", lw=0.6)
    ax.set_xlabel(r"편심비 $\varepsilon$", fontfamily=KR)
    ax.set_ylabel("하중 비 (Ocvirk / 2-D 유한 길이)", fontfamily=KR)
    ax.set_xlim(0.1, 0.9)
    ax.grid(color="#e6e6e6", lw=0.6)
    fig.tight_layout()
    fig.savefig(OUT / "load_ratio_ocvirk_vs_finite.png", dpi=200)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(6.0, 3.6))
    ax.semilogy(
        eps_grid, s_fin, color="#1f4e79", lw=1.8, label=f"2-D 유한 길이 (L/D = {LD_PIN:.3f})"
    )
    ax.semilogy(eps_grid, s_short, color="#c0392b", lw=1.4, ls="--", label="Ocvirk 짧은 베어링")
    ax.semilogy(eps_tab, s_rb, "o", color="#000000", ms=5, mfc="none",
                label="Raimondi & Boyd (1958) 보간")  # fmt: skip
    ax.set_xlabel(r"편심비 $\varepsilon$", fontfamily=KR)
    ax.set_ylabel(r"Sommerfeld 수 $S$", fontfamily=KR)
    ax.set_xlim(0.05, 0.95)
    ax.grid(color="#e6e6e6", lw=0.6, which="both")
    ax.legend(frameon=False, prop={"family": KR, "size": 9})
    fig.tight_layout()
    fig.savefig(OUT / "sommerfeld_vs_eps.png", dpi=200)
    plt.close(fig)

    write_dat(
        DAT / "finite_vs_short.dat",
        ["eps", "S_finite_2d", "phi_finite_2d_deg", "S_ocvirk", "phi_ocvirk_deg", "load_ratio"],
        [
            point_zone(
                f"L/D = {LD_PIN:.4f}, 2-D Reynolds (Swift-Stieber) vs Ocvirk (Gumbel)",
                [eps_grid, s_fin, phi_fin, s_short, phi_short, ratio],
            )
        ],  # fmt: skip
        title="Crank-pin journal, steady load: finite-length vs short bearing",
    )
    write_dat(
        DAT / "raimondi_boyd_interpolated.dat",
        ["eps", "S_rb", "phi_rb_deg"],
        [
            point_zone(
                f"Raimondi & Boyd 1958 Eq. [2] at L/D = {LD_PIN:.4f}",
                [np.array(eps_tab), s_rb, phi_rb],
            )
        ],  # fmt: skip
        title="Raimondi & Boyd (1958) III Table 2 interpolated with II Eq. [2]",
    )
    print("wrote", OUT)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
