"""One time step of the compressor equation: explicit vs BDF, mode by mode (deck p.19).

Linearised about a state on the converged 1800 rpm revolution, the 18-state equation
ds/dt = f(s) behaves as ds/dt = J s, and one step of size dt multiplies each eigenmode by

    exact          exp(lambda dt)
    explicit Euler 1 + lambda dt
    explicit RK4   1 + z + z^2/2 + z^3/6 + z^4/24,   z = lambda dt
    BDF1           1 / (1 - lambda dt)               (the order BDF starts with)

J and its eigenvalues are the ones ``scripts/bdf_stiffness_compressor.py`` cached. Written:
``results/integrator_stiffness/one_step_amplification.dat`` (Tecplot) and a .json of the table.

Usage: python scripts/bdf_one_step_amplification.py
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
CACHE = ROOT / "results" / "cache" / "integrator_stiffness" / "compressor_1800rpm.npz"
OUT = ROOT / "results" / "integrator_stiffness"
STEPS = (1e-10, 1e-9, 1e-8, 1e-7, 1e-6, 1e-5, 1e-4)


def factors(lam: complex, dt: float) -> dict[str, float]:
    z = lam * dt
    return {
        "exact": abs(np.exp(z)),
        "euler": abs(1 + z),
        "rk4": abs(1 + z + z**2 / 2 + z**3 / 6 + z**4 / 24),
        "bdf1": abs(1 / (1 - z)),
    }


def main() -> int:
    eig = np.load(CACHE)["eig"]
    stable = eig[eig.real < 0]
    fast = stable[np.argmax(-stable.real)]
    slow = stable[np.argmin(-stable.real)]
    rows, table = [], {}
    for name, lam in (("fast", fast), ("slow", slow)):
        table[name] = {"lambda": [lam.real, lam.imag], "steps": {}}
        for dt in STEPS:
            f = factors(lam, dt)
            table[name]["steps"][f"{dt:.0e}"] = f
            rows.append((name, dt, f))
    table["explicit_limit_s"] = {"euler": 2.0 / abs(fast.real), "rk4": 2.785 / abs(fast.real)}
    table["steps_per_revolution_euler"] = (1 / 30.0) / table["explicit_limit_s"]["euler"]
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "one_step_amplification.json").write_text(json.dumps(table, indent=1), encoding="utf-8")
    with (OUT / "one_step_amplification.dat").open("w", encoding="utf-8") as fh:
        fh.write('TITLE = "One-step amplification |G| of the compressor eigenmodes, 1800 rpm"\n')
        fh.write('VARIABLES = "dt_s" "exact" "explicit_euler" "explicit_rk4" "bdf1"\n')
        for name, lam in (("fast", fast), ("slow", slow)):
            fh.write(
                f'ZONE T="{name} mode lambda = {lam.real:.4e} {lam.imag:+.4e}i 1/s", '
                f"I={len(STEPS)}, DATAPACKING=POINT\n"
            )
            for n, dt, f in rows:
                if n == name:
                    vals = " ".join(f"{f[k]:.6e}" for k in ("exact", "euler", "rk4", "bdf1"))
                    fh.write(f"{dt:.3e} {vals}\n")
    for n, dt, f in rows:
        print(n, f"{dt:.0e}", {k: f"{v:.4g}" for k, v in f.items()})
    print(table["explicit_limit_s"], f"{table['steps_per_revolution_euler']:.3g}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
