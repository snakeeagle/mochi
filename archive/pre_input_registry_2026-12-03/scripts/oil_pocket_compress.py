# ruff: noqa: E501  (Korean labels and table headers)
"""Oil-pocket compressibility with the bush curved-film leak, both conditions (2026-11-10).

docs/OIL_POCKET_COMPRESSIBILITY_CHECK_SPEC.md. Extends the A2 model of ``oil_pocket_pumping.py``
(same V_o, outlet A_o / L_o / G_lam, zeta = 1.5, oil constants) with the leak Q_L of the two
curved films through their recess-side end, read from the stored 14-revolution diagnosis runs.
Nothing in ``src/`` is changed and the solver is not integrated again: the only solver call is
the frame replay of the 80 um runs (``replay80``), which passes each stored state once through
the solver's ``evaluate`` exactly as ``inertia_map_q.replay_run`` does for 0 / 50 / 100 um.

    python scripts/oil_pocket_compress.py check      # sections 5.2 and 5.3 (no data written)
    python scripts/oil_pocket_compress.py replay80   # 80 um frames (pressure part, h_th, dp_film)
    python scripts/oil_pocket_compress.py run        # the ODE integrations, resumes per case
    python scripts/oil_pocket_compress.py analyse    # sections 5.1 and 5.4, tables, figures

Model (spec 3.1), Q_o and Q_L positive out of the pocket, dp = p_o - p_r:

    V_o / K_o(p_o) d(dp)/dt = -dV_o/dt - Q_o - Q_L(t)
    rho (L_o / A_o) dQ_o/dt = dp - zeta rho Q_o |Q_o| / (2 A_o^2) - Q_o / G_lam

Incompressible reference: Q_o = -dV_o/dt - Q_L and dp follows algebraically. Q_L(t) is the
stored 720-per-revolution sample series, linearly interpolated (the solver's own steps were not
stored), so its derivative is piecewise constant and the incompressible reference is evaluated
on the same interpolant as the ODE. Fixed-step RK4 with dt = min(T_H(t) / 40, 4 us), plus, for
the frozen-gas model, dt <= 0.05 p_o / |dp_o/dt|.

Crank angle everywhere: theta = 360 (f t mod 1) deg, the true angle from t.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import replace
from pathlib import Path

for _name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_name, "1")

import numpy as np  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "scripts")]

from oil_pocket_pumping import HARMONICS, OUTLET_STEP_DEG, ZETA, fourier, outlet  # noqa: E402

from mochi.common.films import LUBRICANT_VISCOSITY_PA_S  # noqa: E402
from mochi.common.geometry import RotaryGeometry  # noqa: E402
from mochi.common.oil import OIL, OIL_TEMPERATURE_C, density_kg_m3  # noqa: E402
from mochi.film9.io import point_zone, write_dat  # noqa: E402

OUT = ROOT / "results" / "oil_pocket_compress"
FIG = OUT / "fig"
CASES_DIR = OUT / "cases"
FRAMES80 = OUT / "frames"
POCKET = ROOT / "results" / "oil_pocket"
DIAG_RUNS = ROOT / "results" / "fluctuation_diag" / "runs"
JET_RUNS = ROOT / "results" / "jet_direction" / "runs"
IMQ_FRAMES = ROOT / "results" / "inertia_map_q" / "frames"

RPM = 3600.0
F_ROT = RPM / 60.0
OMEGA = 2.0 * math.pi * F_ROT
PERIOD = 1.0 / F_ROT
RHO = float(density_kg_m3(OIL_TEMPERATURE_C, OIL))  # 949.2 kg/m3
MU = LUBRICANT_VISCOSITY_PA_S
BETA_L = 1.5e9  # liquid bulk modulus (spec 2)
KAPPA = 1.1  # gas polytropic index in Wood's equation (spec 3.3)
K_REF = 0.2e9
ALPHA0 = 0.02
P_FLOOR = 1.0e3  # absolute floor of the frozen-gas model (decisions.md 10)
DT_CAP = 4.0e-6
REVS = 10
SKIP_REVS = 2

CONDITIONS = {
    # recess (crank space) pressure p_r and sump saturation (= discharge) pressure p_sat, absolute
    "pc2": {"label": "제품압력", "dir": "product", "p_r": 4.0e6, "p_sat": 2.349e6},
    "seer_a": {"label": "SEER A", "dir": "SEER_A", "p_r": 1.670e6, "p_sat": 1.676e6},
}
DIGS = (0, 50, 80, 100)
LEAKS = ("QL0", "QLlub", "QLcap")
COMPRESS = ("incomp", "K0.2", "frozen")
COMPRESS_LABEL = {"incomp": "비압축", "K0.2": r"$K_o$ = 0.2 GPa", "frozen": r"frozen $\alpha_0$ = 2 %"}
# Spec 3.4 thresholds: fixed, not tuned on the results.
RATIO_OK, RATIO_BAD = 3.0, 1.5
DP_ABS_OK, DP_REL_OK, DP_REL_BAD = 10.0e3, 0.10, 0.30
VERDICT_RANK = {"무시 가능": 0, "경계": 1, "고려 필요": 2}


# ---------------------------------------------------------------- definitions (spec 3.3, 3.4)


def wood_modulus(alpha: float, p: float, beta_l: float = BETA_L, kappa: float = KAPPA) -> float:
    """Wood's homogeneous-mixture bulk modulus, 1/K = (1 - alpha)/beta_l + alpha/(kappa p)."""

    return 1.0 / ((1.0 - alpha) / beta_l + alpha / (kappa * p))


def wood_alpha(k: float, p: float, beta_l: float = BETA_L, kappa: float = KAPPA) -> float:
    """Gas fraction giving bulk modulus k at pressure p (Wood inverted); NaN when k >= beta_l."""

    if k >= beta_l:
        return float("nan")
    return (1.0 / k - 1.0 / beta_l) / (1.0 / (kappa * p) - 1.0 / beta_l)


def helmholtz_hz(k: float, area: float, rho: float, length: float, volume: float) -> float:
    """f_H = sqrt(K_o A_o / (rho L_o V_o)) / (2 pi)."""

    return math.sqrt(k * area / (rho * length * volume)) / (2.0 * math.pi)


def frozen_alpha(p: float, p_r: float, alpha0: float = ALPHA0, kappa: float = KAPPA) -> float:
    """Gas fraction with the gas mass frozen: gas volume ~ (p_r / p)^(1/kappa), liquid fixed."""

    g = alpha0 * (p_r / p) ** (1.0 / kappa)
    return g / (g + 1.0 - alpha0)


def unit_tests() -> list[tuple[str, float, float, bool]]:
    """Spec 5.3, relative tolerance 1e-3 on the quoted digits."""

    cases = [
        ("Wood: alpha 2 %, p 4 MPa -> K_o (MPa)", wood_modulus(0.02, 4.0e6) / 1e6, 192.4),
        ("Wood: alpha 2 %, p 1.67 MPa -> K_o (MPa)", wood_modulus(0.02, 1.67e6) / 1e6, 87.0),
        ("Wood inverse: K_o 0.2 GPa, p 1.67 MPa -> alpha (%)", wood_alpha(0.2e9, 1.67e6) * 100, 0.797),
        ("Wood inverse: K_o 21.4 MPa, p 4 MPa -> alpha (%)", wood_alpha(21.4e6, 4.0e6) * 100, 20.3),
        ("f_H: 0.2 GPa, 31.1 mm2, 949, 4 mm, 1.535 cm3 -> kHz", helmholtz_hz(0.2e9, 31.1e-6, 949.0, 4e-3, 1.535e-6) / 1e3, 5.200),
        # Diagnostic, not in the spec: the same Wood case at p_sat = 1.676 MPa (see the report).
        ("(diagnostic) Wood: alpha 2 %, p 1.676 MPa -> K_o (MPa)", wood_modulus(0.02, 1.676e6) / 1e6, 87.0),
    ]
    return [(name, got, want, abs(got / want - 1.0) <= 1.0e-3) for name, got, want in cases]


# ---------------------------------------------------------------- inputs (spec 2)


def theta_deg(t: np.ndarray) -> np.ndarray:
    return 360.0 * np.mod(F_ROT * np.asarray(t), 1.0)


def read_volume() -> tuple[np.ndarray, np.ndarray]:
    """V_o every 0.5 deg (1 um columns, prescribed motion), deg and m3."""

    rows = []
    for line in (POCKET / "pocket_volume_1um.dat").read_text(encoding="utf-8").splitlines():
        parts = line.split()
        try:
            rows.append([float(parts[0]), float(parts[1])])
        except (ValueError, IndexError):
            continue
    a = np.array(rows)
    return a[:, 0], a[:, 1] * 1e-6


def volume_derivatives() -> dict:
    """Spec 5.2: 12-harmonic Fourier derivative against the direct central difference."""

    deg, v = read_volume()
    th = np.radians(deg)
    f = fourier(th, v, HARMONICS)
    step = th[1] - th[0]
    dv_direct = (np.roll(v, -1) - np.roll(v, 1)) / (2.0 * step)
    dv_fourier = f(th, 1)
    q_max = float(np.abs(OMEGA * dv_fourier).max())
    diff = float(np.abs(OMEGA * (dv_fourier - dv_direct)).max())
    use_direct = diff > 0.05 * q_max
    return {
        "deg": deg,
        "v": v,
        "f": f,
        "dv_direct": dv_direct,
        "q_max_fourier_m3_s": q_max,
        "q_max_direct_m3_s": float(np.abs(OMEGA * dv_direct).max()),
        "max_diff_m3_s": diff,
        "diff_share_of_q_max": diff / q_max,
        "use_direct": bool(use_direct),
    }


def tables() -> dict:
    """Periodic crank-angle tables on the 0.25 deg outlet grid: V, dV/dtheta, d2V/dtheta2, A_o,
    L_o/A_o, laminar resistance. Cached in cases/tables.npz."""

    path = CASES_DIR / "tables.npz"
    if path.exists():
        with np.load(path) as z:
            return {k: z[k] for k in z.files}
    vd = volume_derivatives()
    geometry = replace(RotaryGeometry.default(), frequency_hz=F_ROT)
    deg_o = np.arange(0.0, 360.0, OUTLET_STEP_DEG)
    th_o = np.radians(deg_o)
    rows = [outlet(geometry, float(t), MU) for t in th_o]
    f = vd["f"]
    if vd["use_direct"]:
        th_v = np.radians(vd["deg"])
        ext = np.append(th_v, 2.0 * np.pi)
        dv = np.interp(th_o, ext, np.append(vd["dv_direct"], vd["dv_direct"][0]))
        step = th_v[1] - th_v[0]
        d2 = (np.roll(vd["dv_direct"], -1) - np.roll(vd["dv_direct"], 1)) / (2.0 * step)
        d2v = np.interp(th_o, ext, np.append(d2, d2[0]))
        v = np.interp(th_o, ext, np.append(vd["v"], vd["v"][0]))
    else:
        v, dv, d2v = f(th_o), f(th_o, 1), f(th_o, 2)
    out = {
        "deg": deg_o,
        "v": v,
        "dv": dv,
        "d2v": d2v,
        "area": np.array([r["area"] for r in rows]),
        "l_over_a": np.array([r["l_over_a"] for r in rows]),
        "r_lam": np.array([r["r_lam"] for r in rows]),
        "length": np.array([r["length"] for r in rows]),
        "use_direct": np.array(vd["use_direct"]),
    }
    CASES_DIR.mkdir(parents=True, exist_ok=True)
    np.savez(path, **out)
    return out


def run_path(condition: str, dig: int) -> Path:
    name = f"{condition}_dig{dig:03d}_base.npz"
    return (JET_RUNS if dig == 80 else DIAG_RUNS) / name


def frames_path(condition: str, dig: int) -> Path:
    name = f"{condition}_dig{dig:03d}_base.npz"
    return (FRAMES80 if dig == 80 else IMQ_FRAMES) / name


def leak_series(condition: str, dig: int) -> dict:
    """Q_L,S and Q_L,D (m3/s, out of the pocket +) for QLlub and QLcap, and their film data."""

    with np.load(run_path(condition, dig), allow_pickle=True) as z:
        t = z["t"].astype(float)
        q_s = z["in_curved_recess"] * 1e-6 / RHO  # mg/s -> kg/s -> m3/s
        q_d = z["out_curved_recess"] * 1e-6 / RHO
        fingerprint = str(z["fingerprint"])
    with np.load(frames_path(condition, dig)) as z:
        fr = {k: z[k] for k in z.files}
    if not np.allclose(fr["t"], t, rtol=0.0, atol=1e-12):
        raise RuntimeError("frames and run sample times differ")
    b = float(fr["height_m"])
    out = {"t": t, "fingerprint": fingerprint, "B": b}
    for tag, q in (("S", q_s), ("D", q_d)):
        film = f"{tag}_arc"
        q_p = fr[f"{film}__recess_mdot_pressure"] / RHO
        q_frames = fr[f"{film}__recess_mdot"] / RHO
        dp = fr[f"{film}__dp_film"]
        h_th = fr[f"{film}__h_throat"]
        q_max = h_th * b * np.sqrt(2.0 * np.abs(dp) / RHO)  # C_d = 1
        capped = np.where(np.isfinite(q_max), np.sign(q_p) * np.minimum(np.abs(q_p), q_max), q_p)
        out[f"lub_{tag}"] = q
        out[f"cap_{tag}"] = q - q_p + capped
        out[f"dp_film_{tag}"] = dp
        out[f"frames_vs_run_{tag}"] = float(np.max(np.abs(q_frames - q)) / max(np.max(np.abs(q)), 1e-30))
        out[f"cap_active_share_{tag}"] = float(np.mean(np.abs(capped) < np.abs(q_p) * (1 - 1e-12)))
        out[f"nan_throat_share_{tag}"] = float(np.mean(~np.isfinite(q_max)))
        out[f"loss_poiseuille_{tag}"] = fr[f"{film}__loss_poiseuille"]
    return out


# ---------------------------------------------------------------- the integration (spec 3.1, 4)


class Forcing:
    """Periodic crank-angle tables and the sampled leak, with fast scalar linear interpolation."""

    def __init__(self, tab: dict, t_samples: np.ndarray, q_leak: np.ndarray):
        self.n = tab["deg"].size
        self.step = math.radians(OUTLET_STEP_DEG)
        cols = ("v", "dv", "d2v", "area", "l_over_a", "r_lam")
        self.tab = {k: np.append(tab[k], tab[k][0]).tolist() for k in cols}
        self.t0 = float(t_samples[0])
        self.ts = float(t_samples[1] - t_samples[0])
        self.ql = np.asarray(q_leak, dtype=float).tolist()
        self.dql = (np.diff(q_leak) / self.ts).tolist() + [0.0]
        self.m = len(self.ql)

    def geometry(self, t: float) -> tuple[float, float, float, float, float, float]:
        th = (OMEGA * t) % (2.0 * math.pi)
        x = th / self.step
        i = int(x)
        if i >= self.n:
            i = self.n - 1
        w = x - i
        tb = self.tab
        v = tb["v"][i] + w * (tb["v"][i + 1] - tb["v"][i])
        dv = tb["dv"][i] + w * (tb["dv"][i + 1] - tb["dv"][i])
        d2v = tb["d2v"][i] + w * (tb["d2v"][i + 1] - tb["d2v"][i])
        a = tb["area"][i] + w * (tb["area"][i + 1] - tb["area"][i])
        loa = tb["l_over_a"][i] + w * (tb["l_over_a"][i + 1] - tb["l_over_a"][i])
        rl = tb["r_lam"][i] + w * (tb["r_lam"][i + 1] - tb["r_lam"][i])
        return v, dv, d2v, a, loa, rl

    def leak(self, t: float) -> tuple[float, float]:
        x = (t - self.t0) / self.ts
        i = int(x) if x > 0.0 else 0
        if i >= self.m - 1:
            return self.ql[-1], 0.0
        w = x - i
        return self.ql[i] + w * (self.ql[i + 1] - self.ql[i]), self.dql[i]


def modulus(model: str, p_abs: float, p_r: float) -> float:
    if model == "K0.2":
        return K_REF
    if model == "K1.5":  # supplementary reference only: gas-free liquid, never in the verdict
        return BETA_L
    p = max(p_abs, P_FLOOR)
    return wood_modulus(frozen_alpha(p, p_r), p)


def incompressible(fc: Forcing, t: float) -> tuple[float, float]:
    """dp and Q_o of the incompressible reference at time t."""

    v, dv, d2v, a, loa, rl = fc.geometry(t)
    ql, dql = fc.leak(t)
    q = -OMEGA * dv - ql
    dq = -(OMEGA**2) * d2v - dql
    dp = RHO * loa * dq + ZETA * RHO * q * abs(q) / (2.0 * a * a) + rl * q
    return dp, q


def integrate(fc: Forcing, model: str, p_r: float) -> dict:
    """10 revolutions from the incompressible state at t0 (fixed-step RK4, adaptive dt)."""

    def rhs(t, dp, q):
        v, dv, _, a, loa, rl = fc.geometry(t)
        ql, _ = fc.leak(t)
        k = modulus(model, p_r + dp, p_r)
        ddp = k / v * (-OMEGA * dv - q - ql)
        dq = (dp - ZETA * RHO * q * abs(q) / (2.0 * a * a) - rl * q) / (RHO * loa)
        return ddp, dq, k, v, a, loa

    t = fc.t0
    t_end = fc.t0 + REVS * PERIOD
    dp, q = incompressible(fc, t)
    ts, dps, qs, ks, fhs, floor = [t], [dp], [q], [], [], []
    while t < t_end:
        d1p, d1q, k, v, a, loa = rhs(t, dp, q)
        f_h = math.sqrt(k / (RHO * loa * v)) / (2.0 * math.pi)
        ks.append(k)
        fhs.append(f_h)
        h = min(1.0 / (40.0 * f_h), DT_CAP, t_end - t)
        if model == "frozen" and d1p != 0.0:
            h = min(h, 0.05 * max(p_r + dp, P_FLOOR) / abs(d1p))
        h = max(h, 1.0e-9)
        d2p, d2q, *_ = rhs(t + 0.5 * h, dp + 0.5 * h * d1p, q + 0.5 * h * d1q)
        d3p, d3q, *_ = rhs(t + 0.5 * h, dp + 0.5 * h * d2p, q + 0.5 * h * d2q)
        d4p, d4q, *_ = rhs(t + h, dp + h * d3p, q + h * d3q)
        dp += h / 6.0 * (d1p + 2.0 * d2p + 2.0 * d3p + d4p)
        q += h / 6.0 * (d1q + 2.0 * d2q + 2.0 * d3q + d4q)
        hit = False
        if model == "frozen" and p_r + dp < P_FLOOR:
            dp = P_FLOOR - p_r
            hit = True
        t += h
        ts.append(t)
        dps.append(dp)
        qs.append(q)
        floor.append(hit)
    d1p, d1q, k, v, a, loa = rhs(t, dp, q)
    ks.append(k)
    fhs.append(math.sqrt(k / (RHO * loa * v)) / (2.0 * math.pi))
    return {
        "t": np.array(ts),
        "dp": np.array(dps),
        "q": np.array(qs),
        "k": np.array(ks),
        "f_h": np.array(fhs),
        "floor": np.array([False, *floor]),
    }


def case_names() -> list[tuple[str, int, str, str]]:
    return [(c, d, lk, m) for c in CONDITIONS for d in DIGS for lk in LEAKS for m in COMPRESS]


def case_file(condition: str, dig: int, leak: str, model: str) -> Path:
    return CASES_DIR / f"{condition}_d{dig:03d}_{leak}_{model}.npz"


def leak_for(condition: str, dig: int, leak: str) -> tuple[np.ndarray, np.ndarray, dict]:
    ls = leak_series(condition, dig)
    if leak == "QL0":
        q = np.zeros_like(ls["t"])
    elif leak == "QLlub":
        q = ls["lub_S"] + ls["lub_D"]
    else:
        q = ls["cap_S"] + ls["cap_D"]
    return ls["t"], q, ls


def run_case(condition: str, dig: int, leak: str, model: str) -> str:
    path = case_file(condition, dig, leak, model)
    if path.exists():
        return f"{path.name}: cached"
    tab = tables()
    t_s, q_l, _ = leak_for(condition, dig, leak)
    fc = Forcing(tab, t_s, q_l)
    p_r = CONDITIONS[condition]["p_r"]
    if model == "incomp":
        # Evaluated on a fixed 1 us grid (the reference has no time constant of its own).
        tt = fc.t0 + np.arange(int(REVS * PERIOD / 1.0e-6) + 1) * 1.0e-6
        res = np.array([incompressible(fc, float(x)) for x in tt])
        np.savez_compressed(path, t=tt, dp=res[:, 0], q=res[:, 1])
        return f"{path.name}: {tt.size} points"
    sol = integrate(fc, model, p_r)
    dp_inc = np.array([incompressible(fc, float(x))[0] for x in sol["t"]])
    np.savez_compressed(path, dp_inc=dp_inc, **sol)
    return f"{path.name}: {sol['t'].size} steps"


def supplementary_names() -> list[tuple[str, int, str, str]]:
    """Gas-free liquid (K_o = beta_l), not part of spec 4: tells whether the dp criterion fails
    even with no gas at all. Reported separately, never used in the verdict."""

    return [(c, d, lk, "K1.5") for c in CONDITIONS for d in DIGS for lk in LEAKS]


def run_all(workers: int) -> None:
    tables()
    jobs_in = [c for c in case_names() + supplementary_names() if not case_file(*c).exists()]
    print(f"{len(jobs_in)} cases to run", flush=True)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        jobs = {pool.submit(run_case, *c): c for c in jobs_in}
        for job in as_completed(jobs):
            try:
                print(job.result(), flush=True)
            except Exception as err:
                print(f"{jobs[job]}: FAILED {type(err).__name__}: {err}", flush=True)


# ---------------------------------------------------------------- 80 um frame replay


def _replay80(condition: str) -> str:
    import fluctuation_diag as fd
    import inertia_map_q as imq

    fd.RUNS = JET_RUNS
    imq.FRAMES = FRAMES80
    FRAMES80.mkdir(parents=True, exist_ok=True)
    return imq.replay_run(f"{condition}_dig080_base", False)


def replay80() -> None:
    with ProcessPoolExecutor(max_workers=2) as pool:
        for line in pool.map(_replay80, list(CONDITIONS)):
            print(line, flush=True)


# ---------------------------------------------------------------- analysis


def spectrum(t_s: np.ndarray, signal: np.ndarray) -> dict:
    """One-sided amplitude and cumulative energy of a sampled signal, mean removed; f_95."""

    x = signal - signal.mean()
    c = np.fft.rfft(x) / x.size
    amp = 2.0 * np.abs(c[1:])
    freq = np.fft.rfftfreq(x.size, d=float(t_s[1] - t_s[0]))[1:]
    energy = amp**2
    cum = np.cumsum(energy) / energy.sum()
    return {"freq": freq, "amp": amp, "cum": cum, "f95": float(freq[np.searchsorted(cum, 0.95)])}


def forcing_signal(tab: dict, t_s: np.ndarray, q_l: np.ndarray) -> np.ndarray:
    th = np.radians(theta_deg(t_s))
    ext = np.append(np.radians(tab["deg"]), 2.0 * np.pi)
    dv = np.interp(th, ext, np.append(tab["dv"], tab["dv"][0]))
    return -OMEGA * dv - q_l


def analysis_mask(t: np.ndarray, t0: float) -> np.ndarray:
    return t >= t0 + SKIP_REVS * PERIOD - 1e-12


def verdict(ratio: float, diff: float, dp_inc_abs: float) -> str:
    if ratio < RATIO_BAD or diff >= DP_REL_BAD * dp_inc_abs:
        return "고려 필요"
    if ratio >= RATIO_OK and diff < max(DP_ABS_OK, DP_REL_OK * dp_inc_abs):
        return "무시 가능"
    return "경계"


def _setup_plot():
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams["font.family"] = ["Times New Roman", "Malgun Gothic"]
    plt.rcParams["mathtext.fontset"] = "stix"
    plt.rcParams["axes.unicode_minus"] = False
    plt.rcParams["font.size"] = 12
    # Tick labels through mathtext, so a negative tick carries the mathtext minus sign.
    plt.rcParams["axes.formatter.use_mathtext"] = True
    return plt


def _legend_above(ax, ncol=3):
    # mathtext strings do not use the font fallback, so labels mixing Hangul and $...$ name the
    # Hangul face explicitly (as oil_pocket_pumping.py does); the math stays in stix.
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.01), ncol=ncol, frameon=False,
              prop={"family": "Malgun Gothic", "size": 9.5})


def analyse() -> dict:
    plt = _setup_plot()
    FIG.mkdir(parents=True, exist_ok=True)
    tab = tables()
    rows, alpha_rows, summary = [], [], {"validation": {}, "cases": {}}
    spectra: dict = {}
    dpo_store: dict = {}
    f_h_ref = None
    for condition, cinfo in CONDITIONS.items():
        p_r, p_sat = cinfo["p_r"], cinfo["p_sat"]
        for dig in DIGS:
            ls = leak_series(condition, dig)
            for leak in LEAKS:
                t_s, q_l, _ = leak_for(condition, dig, leak)
                win_s = analysis_mask(t_s, t_s[0])
                sp = spectrum(t_s[win_s], forcing_signal(tab, t_s[win_s], q_l[win_s]))
                spectra[(condition, dig, leak)] = sp
                inc = np.load(case_file(condition, dig, leak, "incomp"))
                win_i = analysis_mask(inc["t"], t_s[0])
                dp_inc_abs = float(np.max(np.abs(inc["dp"][win_i])))
                fh_k02 = None
                verdicts = {}
                for model in COMPRESS:
                    z = np.load(case_file(condition, dig, leak, model))
                    if model == "incomp":
                        tt, dp = z["t"], z["dp"]
                        diff = 0.0
                        k_min = float("inf")
                        f_h_min = float("inf")
                        floor_share = 0.0
                    else:
                        tt, dp = z["t"], z["dp"]
                        w = analysis_mask(tt, t_s[0])
                        diff = float(np.max(np.abs(dp[w] - z["dp_inc"][w])))
                        k_min = float(z["k"][w].min())
                        f_h_min = float(z["f_h"][w].min())
                        floor_share = float(np.mean(z["floor"][w]))
                        if model == "K0.2":
                            fh_k02 = f_h_min
                    w = analysis_mask(tt, t_s[0])
                    dtw = np.diff(tt[w], append=tt[w][-1])
                    p_o = p_r + dp[w]
                    below = float(np.sum(dtw[p_o < p_sat]) / np.sum(dtw))
                    # R_c during leak pulses (decisions.md 9)
                    if leak == "QL0":
                        rc_max = rc_p95 = float("nan")
                    else:
                        qs = ls["cap_S" if leak == "QLcap" else "lub_S"]
                        qd = ls["cap_D" if leak == "QLcap" else "lub_D"]
                        qa = np.abs(qs + qd)
                        pulse = win_s & (qa >= 0.1 * qa[win_s].max())
                        dpf = np.where(np.abs(qd) >= np.abs(qs), ls["dp_film_D"], ls["dp_film_S"])
                        dpo_s = np.interp(t_s, tt, dp)
                        with np.errstate(divide="ignore", invalid="ignore"):
                            rc = np.abs(dpo_s[pulse]) / np.abs(dpf[pulse])
                        fin = rc[np.isfinite(rc)]
                        rc_max = float(fin.max()) if fin.size else float("nan")
                        rc_p95 = float(np.percentile(fin, 95)) if fin.size else float("nan")
                    ratio = f_h_min / sp["f95"]
                    v = "기준해" if model == "incomp" else verdict(ratio, diff, dp_inc_abs)
                    verdicts[model] = v
                    rows.append(
                        {
                            "condition": cinfo["label"],
                            "condition_key": condition,
                            "delta_um": dig,
                            "leak": leak,
                            "compressibility": model,
                            "dpo_min_kPa": float(dp[w].min()) / 1e3,
                            "dpo_max_kPa": float(dp[w].max()) / 1e3,
                            "po_min_MPa": float(p_o.min()) / 1e6,
                            "share_po_below_psat": below,
                            "po_min_minus_psat_kPa": float(p_o.min() - p_sat) / 1e3,
                            "Ko_min_MPa": k_min / 1e6,
                            "fH_min_Hz": f_h_min,
                            "f95_Hz": sp["f95"],
                            "fH_min_over_f95": ratio,
                            "dpo_diff_vs_incomp_kPa": diff / 1e3,
                            "dpo_incomp_absmax_kPa": dp_inc_abs / 1e3,
                            "verdict": v,
                            "Rc_max_reference": rc_max,
                            "Rc_p95_reference": rc_p95,
                            "floor_share": floor_share,
                        }
                    )
                    # One revolution (the last) for the dp figures, on the sample times.
                    last = tt >= t_s[0] + (REVS - 1) * PERIOD
                    dpo_store[(condition, dig, leak, model)] = (theta_deg(tt[last]), dp[last])
                if f_h_ref is None:
                    f_h_ref = fh_k02
                overall = max((verdicts["K0.2"], verdicts["frozen"]), key=VERDICT_RANK.get)
                k_crit = K_REF * (3.0 * sp["f95"] / fh_k02) ** 2
                a_crit = wood_alpha(k_crit, p_r)
                sat_row = [r for r in rows if r["condition_key"] == condition and r["delta_um"] == dig and r["leak"] == leak and r["compressibility"] == "frozen"][0]
                alpha_rows.append(
                    {
                        "condition": cinfo["label"],
                        "condition_key": condition,
                        "delta_um": dig,
                        "leak": leak,
                        "f95_Hz": sp["f95"],
                        "fH_min_Kref_Hz": fh_k02,
                        "K_crit_MPa": k_crit / 1e6,
                        "alpha_crit_percent": a_crit * 100.0,
                        "alpha_crit_note": (
                            "기체가 전혀 없어도 고려 필요" if not np.isfinite(a_crit)
                            else "100 % 초과: 기체만 차 있어도 주파수 기준은 뒤집히지 않음" if a_crit > 1.0
                            else ""
                        ),
                        "verdict_K0.2": verdicts["K0.2"],
                        "verdict_frozen": verdicts["frozen"],
                        "verdict_overall": overall,
                        "frozen_share_po_below_psat": sat_row["share_po_below_psat"],
                        "frozen_po_min_MPa": sat_row["po_min_MPa"],
                        "frozen_po_min_minus_psat_kPa": sat_row["po_min_minus_psat_kPa"],
                    }
                )
            summary["cases"][f"{condition}_d{dig:03d}"] = {
                "fingerprint": ls["fingerprint"],
                "frames_vs_run_max_rel": max(ls["frames_vs_run_S"], ls["frames_vs_run_D"]),
                "cap_active_share": {"S": ls["cap_active_share_S"], "D": ls["cap_active_share_D"]},
                "nan_throat_share": {"S": ls["nan_throat_share_S"], "D": ls["nan_throat_share_D"]},
            }

    # ---------------- section 5.1 (product, QL0)
    vd = volume_derivatives()
    inc = np.load(case_file("pc2", 0, "QL0", "incomp"))
    t0 = leak_series("pc2", 0)["t"][0]
    w = analysis_mask(inc["t"], t0)
    k02 = np.load(case_file("pc2", 0, "QL0", "K0.2"))
    wk = analysis_mask(k02["t"], t0)
    loa = tab["l_over_a"]
    f_h_15 = float(np.sqrt(BETA_L / (RHO * loa * tab["v"])).min() / (2 * np.pi))
    f_h_02 = float(np.sqrt(K_REF / (RHO * loa * tab["v"])).min() / (2 * np.pi))
    q_o_max = float(np.abs(inc["q"][w]).max())
    val = {
        "V_min_cm3": (float(vd["v"].min()) * 1e6, 0.344, 1e-3, "abs"),
        "V_max_cm3": (float(vd["v"].max()) * 1e6, 1.535, 1e-3, "abs"),
        "Q_o_max_cm3_s": (q_o_max * 1e6, 224.0, 0.01, "rel"),
        "dpo_min_kPa": (float(inc["dp"][w].min()) / 1e3, -38.9, 1.0, "abs"),
        "dpo_max_kPa": (float(inc["dp"][w].max()) / 1e3, 38.1, 1.0, "abs"),
        "diff_K0.2_kPa": (float(np.max(np.abs(k02["dp"][wk] - k02["dp_inc"][wk]))) / 1e3, 0.9, 1.5, "max"),
        "fH_min_0.2GPa_kHz": (f_h_02 / 1e3, 6.6, 0.03, "rel"),
        "fH_min_1.5GPa_kHz": (f_h_15 / 1e3, 18.0, 0.03, "rel"),
    }
    v51 = {}
    for k, (got, want, tol, kind) in val.items():
        if kind == "abs":
            ok = abs(got - want) <= tol
        elif kind == "rel":
            ok = abs(got / want - 1.0) <= tol
        else:
            ok = got <= tol
        v51[k] = {"value": got, "ppt": want, "tolerance": tol, "kind": kind, "pass": bool(ok)}
    summary["validation"]["5.1"] = v51
    summary["validation"]["5.2"] = {
        "q_max_fourier_cm3_s": vd["q_max_fourier_m3_s"] * 1e6,
        "q_max_direct_cm3_s": vd["q_max_direct_m3_s"] * 1e6,
        "max_diff_cm3_s": vd["max_diff_m3_s"] * 1e6,
        "diff_share_of_q_max": vd["diff_share_of_q_max"],
        "use_direct": vd["use_direct"],
    }
    summary["validation"]["5.3"] = [
        {"case": n, "value": g, "expected": e, "pass": bool(p)} for n, g, e, p in unit_tests()
    ]
    summary["validation"]["5.4"] = check_54()

    # ---------------- tables
    OUT.mkdir(parents=True, exist_ok=True)
    with open(OUT / "compare.csv", "w", newline="", encoding="utf-8-sig") as h:
        w_ = csv.DictWriter(h, fieldnames=list(rows[0]))
        w_.writeheader()
        for r in rows:
            w_.writerow({k: (f"{v:.6g}" if isinstance(v, float) else v) for k, v in r.items()})
    with open(OUT / "alpha_crit.csv", "w", newline="", encoding="utf-8-sig") as h:
        w_ = csv.DictWriter(h, fieldnames=list(alpha_rows[0]))
        w_.writeheader()
        for r in alpha_rows:
            w_.writerow({k: (f"{v:.6g}" if isinstance(v, float) else v) for k, v in r.items()})
    # Supplementary, outside spec 4 (decisions.md): gas-free liquid, dp difference only.
    liquid = []
    for condition, cinfo in CONDITIONS.items():
        for dig in DIGS:
            for leak in LEAKS:
                path = case_file(condition, dig, leak, "K1.5")
                if not path.exists():
                    continue
                z = np.load(path)
                t0_ = leak_series(condition, dig)["t"][0]
                wl = analysis_mask(z["t"], t0_)
                inc_ = np.load(case_file(condition, dig, leak, "incomp"))
                wi = analysis_mask(inc_["t"], t0_)
                dp_abs = float(np.max(np.abs(inc_["dp"][wi])))
                diff = float(np.max(np.abs(z["dp"][wl] - z["dp_inc"][wl])))
                liquid.append({
                    "condition": cinfo["label"], "delta_um": dig, "leak": leak,
                    "fH_min_Hz": float(z["f_h"][wl].min()),
                    "dpo_diff_vs_incomp_kPa": diff / 1e3,
                    "dpo_incomp_absmax_kPa": dp_abs / 1e3,
                    "diff_over_incomp": diff / dp_abs,
                })
    if liquid:
        with open(OUT / "compare_liquid_reference.csv", "w", newline="", encoding="utf-8-sig") as h:
            w_ = csv.DictWriter(h, fieldnames=list(liquid[0]))
            w_.writeheader()
            for r in liquid:
                w_.writerow({k: (f"{v:.6g}" if isinstance(v, float) else v) for k, v in r.items()})
    summary["fH_min_Kref_Hz"] = f_h_ref
    (OUT / "summary.json").write_text(json.dumps(summary, indent=1, ensure_ascii=False), encoding="utf-8")

    # ---------------- figures
    styles = {("pc2", "QL0"): ("k", "-", "o"), ("pc2", "QLlub"): ("k", "--", "s"), ("pc2", "QLcap"): ("k", ":", "^"),
              ("seer_a", "QL0"): ("#C0392B", "-", "o"), ("seer_a", "QLlub"): ("#C0392B", "--", "s"), ("seer_a", "QLcap"): ("#C0392B", ":", "^")}
    leak_label = {"QL0": r"$Q_L = 0$", "QLlub": r"$Q_L$ 윤활 해 (상한)", "QLcap": r"$Q_L$ 오리피스 상한"}

    def by(cond, leak, key):
        return [next(r[key] for r in alpha_rows if r["condition_key"] == cond and r["delta_um"] == d and r["leak"] == leak) for d in DIGS]

    fig, ax = plt.subplots(figsize=(5.6, 4.0), dpi=200)
    cols, names = [np.array(DIGS, float)], ["delta_um"]
    for (cond, leak), (c, ls_, mk) in styles.items():
        ratio = np.array(by(cond, leak, "fH_min_Kref_Hz")) / np.array(by(cond, leak, "f95_Hz"))
        ax.plot(DIGS, ratio, color=c, ls=ls_, marker=mk, ms=4.5, lw=1.3, label=f"{CONDITIONS[cond]['label']}, {leak_label[leak]}")
        cols.append(ratio)
        names.append(f"ratio_{cond}_{leak}")
    ax.axhline(RATIO_OK, color="0.35", lw=1.0, ls="-.")
    ax.axhline(RATIO_BAD, color="0.35", lw=1.0, ls=(0, (1, 1)))
    ax.set_yscale("log")
    ax.set_xlabel(r"판 깊이 $\delta$ (µm)", fontfamily="Malgun Gothic")
    ax.set_ylabel(r"$f_{H,\min}/f_{95}$  ($K_o$ = 0.2 GPa)")
    ax.set_xticks(DIGS)
    ax.grid(alpha=0.3, which="both")
    ax.text(1.01, RATIO_OK, "3", transform=ax.get_yaxis_transform(), va="center", fontsize=9)
    ax.text(1.01, RATIO_BAD, "1.5", transform=ax.get_yaxis_transform(), va="center", fontsize=9)
    _legend_above(ax, ncol=2)
    fig.tight_layout()
    fig.savefig(FIG / "fH_over_f95.png")
    plt.close(fig)
    write_dat(FIG / "fH_over_f95.dat", names, [point_zone("fH_over_f95", cols)],
              title="f_H,min (K_o 0.2 GPa) / f_95 against plate depth delta, per condition and leak case")

    fig, ax = plt.subplots(figsize=(5.6, 4.0), dpi=200)
    cols, names = [np.array(DIGS, float)], ["delta_um"]
    for (cond, leak), (c, ls_, mk) in styles.items():
        a = np.array(by(cond, leak, "alpha_crit_percent"), float)
        # Above 100 % no gas fraction flips the frequency criterion: drawn at the 100 % line.
        ax.plot(DIGS, np.minimum(a, 100.0), color=c, ls=ls_, marker=mk, ms=4.5, lw=1.3, label=f"{CONDITIONS[cond]['label']}, {leak_label[leak]}")
        cols.append(np.nan_to_num(a, nan=-1.0))
        names.append(f"alpha_crit_pct_{cond}_{leak}")
    ax.set_yscale("log")
    ax.set_xlabel(r"판 깊이 $\delta$ (µm)", fontfamily="Malgun Gothic")
    ax.set_ylabel(r"$\alpha_\mathrm{crit}$ (%)")
    ax.axhline(100.0, color="0.35", lw=1.0, ls="-.")
    ax.text(1.01, 100.0, "100 %\n이상", transform=ax.get_yaxis_transform(), va="center", fontsize=8.5)
    ax.set_xticks(DIGS)
    ax.grid(alpha=0.3, which="both")
    _legend_above(ax, ncol=2)
    fig.tight_layout()
    fig.savefig(FIG / "alpha_crit.png")
    plt.close(fig)
    write_dat(FIG / "alpha_crit.dat", names, [point_zone("alpha_crit", cols)],
              title="alpha_crit (percent) at p_r against delta; -1 = no alpha_crit (K_crit >= beta_l)")

    dp_styles = {"incomp": ("k", "-", 1.4), "K0.2": ("#1F5BD8", "--", 1.1), "frozen": ("#E8400C", ":", 1.3)}
    for condition, cinfo in CONDITIONS.items():
        for dig in DIGS:
            for leak in LEAKS:
                suffix = "" if leak == "QLcap" else f"_{leak}"
                stem = f"dpo_{cinfo['dir']}_d{dig:03d}{suffix}"
                fig, ax = plt.subplots(figsize=(5.6, 3.6), dpi=200)
                zones = []
                for model in COMPRESS:
                    th, dp = dpo_store[(condition, dig, leak, model)]
                    order = np.argsort(th)
                    c, ls_, lw = dp_styles[model]
                    ax.plot(th[order], dp[order] / 1e3, color=c, ls=ls_, lw=lw, label=COMPRESS_LABEL[model])
                    step = max(1, th.size // 7200)
                    zones.append(point_zone(model, [th[order][::step], dp[order][::step] / 1e3]))
                ax.axhline((cinfo["p_sat"] - cinfo["p_r"]) / 1e3, color="0.4", lw=1.0, ls="-.", label=r"$p_\mathrm{sat}-p_r$")
                ax.set_xlim(0, 360)
                ax.set_xticks(range(0, 361, 90))
                ax.set_xlabel(r"크랭크각 $\theta$ (°)", fontfamily="Malgun Gothic")
                ax.set_ylabel(r"$\Delta p_o$ (kPa)")
                ax.grid(alpha=0.3)
                _legend_above(ax, ncol=4)
                fig.tight_layout()
                fig.savefig(FIG / f"{stem}.png")
                plt.close(fig)
                write_dat(FIG / f"{stem}.dat", ["theta_deg", "dp_o_kPa"], zones,
                          title=f"{condition} delta {dig} um {leak}: dp_o = p_o - p_r over the last revolution "
                          f"(true crank angle); zones incompressible, K_o 0.2 GPa, frozen alpha_0 2 %; "
                          f"p_sat - p_r = {(cinfo['p_sat'] - cinfo['p_r']) / 1e3:.1f} kPa")

    def spectrum_figure(condition, dig, stem):
        fig, ax = plt.subplots(figsize=(5.6, 3.8), dpi=200)
        zones = []
        for leak, c, ls_ in (("QL0", "k", "-"), ("QLcap", "#E8400C", "-")):
            sp = spectra[(condition, dig, leak)]
            ax.plot(sp["freq"], sp["amp"] * 1e6, color=c, ls=ls_, lw=0.8, label=f"{leak_label[leak]} ($f_{{95}}$ = {sp['f95']:.0f} Hz)")
            zones.append(point_zone(leak, [sp["freq"], sp["amp"] * 1e6, sp["cum"]]))
        ax.axvline(f_h_ref, color="#1F5BD8", ls="--", lw=1.2, label=r"$f_{H,\min}$ ($K_o$ = 0.2 GPa)")
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlim(30.0, 2.5e4)
        ax.set_xlabel(r"주파수 $f$ (Hz)", fontfamily="Malgun Gothic")
        ax.set_ylabel(r"구동 신호 진폭 (cm³/s)")
        ax.grid(alpha=0.3)
        _legend_above(ax, ncol=2)
        fig.tight_layout()
        fig.savefig(FIG / f"{stem}.png")
        plt.close(fig)
        write_dat(FIG / f"{stem}.dat", ["f_hz", "amp_cm3_s", "energy_cumulative_fraction"], zones,
                  title=f"Driving signal -dV_o/dt - Q_L spectrum, {condition} delta {dig} um, revolutions 3-10, "
                  f"mean removed; f_H,min (0.2 GPa) = {f_h_ref:.0f} Hz")

    spectrum_figure("pc2", 100, "forcing_spectrum")
    for condition, cinfo in CONDITIONS.items():
        for dig in DIGS:
            spectrum_figure(condition, dig, f"forcing_spectrum_{cinfo['dir']}_d{dig:03d}")
    return summary


def check_54() -> dict:
    """Spec 5.4: crank-angle alignment and the Q_L x dp_film against the curved Poiseuille loss."""

    out = {}
    for condition in CONDITIONS:
        for dig in DIGS:
            ls = leak_series(condition, dig)
            with np.load(frames_path(condition, dig)) as z:
                dpf = z["D_arc__dp_film"]
                qch = z["D_arc__chamber_mdot"]
            th = theta_deg(ls["t"])
            rev = np.floor((ls["t"] - ls["t"][0]) / PERIOD + 1e-9).astype(int)
            peaks_p, peaks_q = [], []
            for r in range(REVS):
                m = rev == r
                peaks_p.append(float(th[m][np.argmin(dpf[m])]))  # chamber pressure peak = most negative dp
                peaks_q.append(float(th[m][np.argmax(np.abs(qch[m]))]))
            row = {"pressure_peak_deg_median": float(np.median(peaks_p)),
                   "pressure_peak_deg_range": [min(peaks_p), max(peaks_p)],
                   "chamber_flow_peak_deg_median": float(np.median(peaks_q)),
                   "chamber_flow_peak_deg_range": [min(peaks_q), max(peaks_q)]}
            row["alignment_pass"] = bool(353.5 <= row["pressure_peak_deg_median"] <= 356.5)
            row["flow_peak_in_window"] = bool(353.5 <= row["chamber_flow_peak_deg_median"] <= 356.5)
            for tag in ("S", "D"):
                power = float(np.mean(ls[f"lub_{tag}"] * ls[f"dp_film_{tag}"]))
                loss = float(np.mean(ls[f"loss_poiseuille_{tag}"]))
                row[f"{tag}_QLxdp_W"] = power
                row[f"{tag}_poiseuille_W"] = loss
                row[f"{tag}_ratio"] = power / loss if loss else float("nan")
            tot_p = row["S_QLxdp_W"] + row["D_QLxdp_W"]
            tot_l = row["S_poiseuille_W"] + row["D_poiseuille_W"]
            row["total_ratio"] = tot_p / tot_l
            row["energy_pass_30pct"] = bool(abs(row["total_ratio"] - 1.0) <= 0.30)
            out[f"{condition}_d{dig:03d}"] = row
    return out


def check() -> int:
    vd = volume_derivatives()
    print(json.dumps({k: v for k, v in vd.items() if not isinstance(v, np.ndarray) and not callable(v)}, indent=1))
    bad = 0
    for name, got, want, ok in unit_tests():
        print(f"{'PASS' if ok else 'FAIL'}  {name}: {got:.5g} (expected {want})")
        bad += not ok
    return bad


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    sub.add_parser("check")
    sub.add_parser("replay80")
    run = sub.add_parser("run")
    run.add_argument("--workers", type=int, default=8)
    sub.add_parser("analyse")
    args = parser.parse_args()
    if args.command == "check":
        return check()
    if args.command == "replay80":
        replay80()
    elif args.command == "run":
        run_all(args.workers)
    else:
        print(json.dumps(analyse()["validation"], indent=1, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
