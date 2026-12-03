"""Figures for the BDF / stiffness slide: a textbook stiff ODE and the 9-DOF compressor model.

Test problem (Byrne & Hindmarsh, ACM TOMS 1(1), 1975, eq. 1.4 -- the reference SciPy's
``BDF`` cites):

    Y' = [[998, 1998], [-999, -1999]] Y,  Y(0) = (1, 0),
    Y(t) = (2 e^{-t} - e^{-1000 t},  -e^{-t} + e^{-1000 t}),

Jacobian eigenvalues -1 and -1000, so the stiffness ratio max|Re lambda| / min|Re lambda| is
1000. The e^{-1000 t} term is gone after ~5 ms, yet it still limits an explicit method's
step for the whole run.

Figures (one plot per file, ``results/integrator_stiffness/``), each with a Tecplot .dat:

- ``toy_fixed_step_error``: fixed step h = 3 ms (just above the explicit stability limits,
  2/1000 for Euler and 2.785/1000 for RK4), error vs t for explicit Euler, RK4, BDF1, BDF2;
- ``toy_adaptive_step_size``: SciPy ``solve_ivp`` RK45 vs BDF at the same tolerance, step
  size vs t;
- ``compressor_kick_response`` / ``compressor_orbit_9dof``: from the cache written by
  ``scripts/bdf_stiffness_compressor.py`` (skipped if it is absent).

Usage: PYTHONPATH=src python scripts/make_bdf_stiffness_figures.py
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from scipy.integrate import solve_ivp  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from mochi.film9.io import point_zone, write_dat  # noqa: E402

OUT = ROOT / "results" / "integrator_stiffness"
CACHE = ROOT / "results" / "cache" / "integrator_stiffness"
A = np.array([[998.0, 1998.0], [-999.0, -1999.0]])
Y0 = np.array([1.0, 0.0])
COLORS = {"Euler": "#d62728", "RK4": "#ff7f0e", "BDF1": "#1f77b4", "BDF2": "#2ca02c"}


def exact(t):
    t = np.asarray(t, float)
    return np.array([2.0 * np.exp(-t) - np.exp(-1000.0 * t), -np.exp(-t) + np.exp(-1000.0 * t)])


def _style():
    plt.rcParams["font.family"] = ["Times New Roman", "Malgun Gothic"]
    plt.rcParams["mathtext.fontset"] = "stix"
    plt.rcParams["axes.unicode_minus"] = False
    plt.rcParams["font.size"] = 11


def _legend_above(ax, ncol):
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=ncol, fontsize=10, frameon=False)


def fixed_step(h: float, t_end: float) -> dict[str, tuple[np.ndarray, np.ndarray]]:
    """March the linear test problem with four fixed-step schemes (implicit ones solved exactly)."""

    n = int(round(t_end / h))
    t = h * np.arange(n + 1)
    eye = np.eye(2)
    runs = {}
    y = np.empty((n + 1, 2))

    y[0] = Y0
    for i in range(n):
        y[i + 1] = y[i] + h * A @ y[i]
    runs["Euler"] = y.copy()

    for i in range(n):
        k1 = A @ y[i]
        k2 = A @ (y[i] + 0.5 * h * k1)
        k3 = A @ (y[i] + 0.5 * h * k2)
        k4 = A @ (y[i] + h * k3)
        y[i + 1] = y[i] + h / 6.0 * (k1 + 2 * k2 + 2 * k3 + k4)
    runs["RK4"] = y.copy()

    m1 = np.linalg.inv(eye - h * A)
    for i in range(n):
        y[i + 1] = m1 @ y[i]
    runs["BDF1"] = y.copy()

    # BDF2: (3/2) y_{n+1} - 2 y_n + (1/2) y_{n-1} = h A y_{n+1}; first step by BDF1.
    m2 = np.linalg.inv(1.5 * eye - h * A)
    y[1] = m1 @ y[0]
    for i in range(1, n):
        y[i + 1] = m2 @ (2.0 * y[i] - 0.5 * y[i - 1])
    runs["BDF2"] = y.copy()

    ref = exact(t).T
    return {k: (t, np.max(np.abs(v - ref), axis=1)) for k, v in runs.items()}


def toy_fixed_step_figure() -> None:
    h, t_end = 3.0e-3, 0.15
    runs = fixed_step(h, t_end)
    labels = {
        "Euler": "Explicit Euler",
        "RK4": "Explicit RK4",
        "BDF1": "BDF1 (implicit Euler)",
        "BDF2": "BDF2",
    }
    fig, ax = plt.subplots(figsize=(5.2, 3.6))
    for key, (t, err) in runs.items():
        ax.semilogy(t[1:] * 1e3, err[1:], color=COLORS[key], lw=1.6, label=labels[key])
    ax.text(
        0.97 * t_end * 1e3,
        1e-9,
        r"fixed $\Delta t$ = 3 ms;  $\lambda$ = $-1$, $-1000$",
        fontsize=9,
        color="0.3",
        ha="right",
    )
    ax.set_xlabel(r"$t$ (ms)")
    ax.set_ylabel(r"Error $\|\mathbf{y}_n-\mathbf{Y}(t_n)\|_\infty$")
    ax.set_xlim(0, t_end * 1e3)
    ax.set_ylim(1e-11, 1e17)
    ax.grid(True, which="major", alpha=0.3)
    _legend_above(ax, ncol=2)
    fig.tight_layout()
    fig.savefig(OUT / "toy_fixed_step_error.png", dpi=200)
    plt.close(fig)

    zones = [point_zone(labels[k], [t, err]) for k, (t, err) in runs.items()]
    write_dat(
        OUT / "toy_fixed_step_error.dat",
        ["t_s", "max_abs_error"],
        zones,
        title=f"Byrne-Hindmarsh (1.4), fixed step h = {h} s",
        stamp=False,
    )
    for k, (_t, err) in runs.items():
        print(f"fixed h={h}: {k:5s} final error {err[-1]:.3e}")


def toy_adaptive_figure() -> None:
    t_end, rtol, atol = 10.0, 1.0e-6, 1.0e-9
    fig, ax = plt.subplots(figsize=(5.2, 3.6))
    zones = []
    for method, color in (("RK45", COLORS["Euler"]), ("BDF", COLORS["BDF1"])):
        sol = solve_ivp(lambda t, y: A @ y, (0.0, t_end), Y0, method=method, rtol=rtol, atol=atol)
        dt = np.diff(sol.t)
        err = np.max(np.abs(sol.y - exact(sol.t)), axis=0).max()
        label = f"{method}: {dt.size} steps, {sol.nfev} $f$ evals"
        ax.loglog(sol.t[1:], dt, color=color, lw=1.6, label=label)
        zones.append(point_zone(method, [sol.t[1:], dt]))
        print(f"adaptive {method}: steps {dt.size}, nfev {sol.nfev}, max error {err:.2e}")
    # Real-axis stability bound of the Dormand-Prince pair RK45 uses: |R(z)| = 1 at z = -3.31.
    ax.axhline(3.307e-3, color="0.4", ls="--", lw=1.0)
    ax.text(
        8.0,
        2.0e-6,
        "dashed: RK45 stability limit\n" + r"$\Delta t = 3.31/|\lambda_{\max}| = 3.3$ ms",
        fontsize=9,
        color="0.3",
        ha="right",
    )
    ax.set_xlabel(r"$t$ (s)")
    ax.set_ylabel(r"Step size $\Delta t$ (s)")
    ax.set_xlim(1e-5, t_end)
    ax.set_ylim(1e-6, 1.0)
    ax.grid(True, which="major", alpha=0.3)
    _legend_above(ax, ncol=1)
    fig.tight_layout()
    fig.savefig(OUT / "toy_adaptive_step_size.png", dpi=200)
    plt.close(fig)
    write_dat(
        OUT / "toy_adaptive_step_size.dat",
        ["t_s", "step_s"],
        zones,
        title=f"Byrne-Hindmarsh (1.4), solve_ivp rtol={rtol} atol={atol}",
        stamp=False,
    )


#: The 9 DOF in state order (docs/notation.md): journal eccentricity, rotor attitude
#: deviation, suction piece s and discharge piece d centre and attitude.
DOF_LABELS = [
    r"$e_{cx}$",
    r"$e_{cy}$",
    r"$\delta\varphi_r$",
    r"$x_{p,s}$",
    r"$y_{p,s}$",
    r"$\varphi_s$",
    r"$x_{p,d}$",
    r"$y_{p,d}$",
    r"$\varphi_d$",
]
DOF_COLUMNS = ["ejx", "ejy", "dphi_r", "x_ps", "y_ps", "phi_s", "x_pd", "y_pd", "phi_d"]
DOF_COLORS = plt.get_cmap("tab10").colors[:9]


def compressor_kick_figure(z) -> dict:
    """Velocity kick from a state on the converged orbit: decay of the 9 DOF rates, log time."""

    t = z["kick_t"][1:]
    dv = (z["kick_y"][9:18, 1:] - z["kick_base"][9:18, 1:]) / z["kick"][9:18, None]
    fig, ax = plt.subplots(figsize=(5.2, 3.6))
    for i in range(9):
        ax.semilogx(t, dv[i], color=DOF_COLORS[i], lw=1.4, label=DOF_LABELS[i])
    period = float(z["period"])
    ax.axvline(period, color="0.4", ls="--", lw=1.0)
    ax.text(period / 1.3, 6.0, "1 rev\n" + r"$T$ = 33 ms", ha="right", fontsize=9, color="0.3")
    ax.set_xlabel(r"$t - t_0$ (s)")
    ax.set_ylabel(r"$\Delta\dot{q}_i(t)\,/\,\Delta\dot{q}_i(t_0)$")
    ax.set_xlim(t[0], period * 1.5)
    ax.grid(True, which="major", alpha=0.3)
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=5, fontsize=9, frameon=False)
    fig.tight_layout()
    fig.savefig(OUT / "compressor_kick_response.png", dpi=200)
    plt.close(fig)
    write_dat(
        OUT / "compressor_kick_response.dat",
        ["t_minus_t0_s"] + [f"dv_{c}_norm" for c in DOF_COLUMNS],
        [point_zone("velocity kick, 1800 rpm", [t, *dv])],
        title="9-DOF velocity kick from the converged orbit (BDF), normalised by the kick",
    )
    return {"kick_period": period}


def compressor_step_figure(z) -> dict:
    """Step size from the same orbit state: explicit RK45 (evaluation-capped) vs BDF."""

    rk_t, bdf_t = z["rk_t"], z["bdf_win_t"]
    fast = float(np.abs(z["eig"].real).max())
    fig, ax = plt.subplots(figsize=(5.2, 3.6))
    zones = []
    for name, t, color, n_f in (
        ("RK45", rk_t, COLORS["Euler"], int(z["rk_evals"])),
        ("BDF", bdf_t, COLORS["BDF1"], int(z["bdf_win_nfev"])),
    ):
        if t.size < 2:
            continue
        dt = np.diff(t)
        reach = f"{t[-1] * 1e6:.3g}" if t[-1] < 1e-4 else f"{t[-1] * 1e6:.0f}"
        label = f"{name}: {dt.size} steps, {n_f} $f$ evals, reached {reach} µs"
        ax.loglog(t[1:], dt, color=color, lw=1.6, label=label)
        zones.append(point_zone(name, [t[1:], dt]))
    # Dormand-Prince real-axis bound against the fastest Jacobian eigenvalue.
    ax.axhline(3.307 / fast, color="0.4", ls="--", lw=1.0)
    ax.text(
        1.5e-4,
        9.0e-10,
        "dashed: RK45 stability limit\n"
        + rf"$3.31/|\lambda|_{{\max}}$ = {3.307 / fast * 1e9:.2f} ns",
        fontsize=9,
        color="0.3",
        ha="right",
        va="bottom",
    )
    ax.set_xlabel(r"$t - t_0$ (s)")
    ax.set_ylabel(r"Step size $\Delta t$ (s)")
    ax.set_xlim(1e-10, float(z["rk_span"]))
    ax.set_ylim(1e-10, 1e-5)
    ax.grid(True, which="major", alpha=0.3)
    _legend_above(ax, ncol=1)
    fig.tight_layout()
    fig.savefig(OUT / "compressor_step_size.png", dpi=200)
    plt.close(fig)
    write_dat(
        OUT / "compressor_step_size.dat",
        ["t_minus_t0_s", "step_s"],
        zones,
        title="Same orbit state (1800 rpm), explicit RK45 vs BDF step size",
    )
    return {"rk_limit_dt": 3.307 / fast}


def compressor_numbers(z) -> dict:
    eig = z["eig"]
    re = np.abs(eig.real)
    stable = eig.real < 0
    fast, slow = re.max(), re[stable].min()
    rk_t = z["rk_t"]
    return {
        "lambda_fast": float(fast),
        "lambda_slow": float(slow),
        "stiffness_ratio": float(fast / slow),
        "period": float(z["period"]),
        "rk_steps": int(rk_t.size - 1),
        "rk_reached": float(rk_t[-1]),
        "rk_mean_dt": float(rk_t[-1] / max(rk_t.size - 1, 1)),
        "rk_failure": str(z["rk_failure"]),
        "rk_evals": int(z["rk_evals"]),
        "bdf_win_steps": int(z["bdf_win_t"].size - 1),
        "bdf_win_nfev": int(z["bdf_win_nfev"]),
        "rk_span": float(z["rk_span"]),
    }


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    _style()
    toy_fixed_step_figure()
    toy_adaptive_figure()
    cache = CACHE / "compressor_1800rpm.npz"
    if cache.exists():
        z = np.load(cache)
        numbers = compressor_numbers(z)
        numbers.update(compressor_kick_figure(z))
        numbers.update(compressor_step_figure(z))
        (OUT / "compressor_numbers.json").write_text(json.dumps(numbers, indent=1))
        print(json.dumps(numbers, indent=1))
    else:
        print(f"no {cache.name}: run scripts/bdf_stiffness_compressor.py first")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
