"""Switch the physics to a recorded rig condition (``mochi.common.rig_conditions.CONDITIONS``).

Rewrites ``SUCTION_PORT_PRESSURE_PA``, ``DISCHARGE_PORT_PRESSURE_PA`` and
``RECESS_PRESSURE_PA`` in ``src/mochi/common/chamber.py``. That is a physics change: the fingerprint
moves, every cached orbit becomes stale, and the speed sweep, the deck figures and the field
kit orbits have to be rerun (R22_CONDITIONS.md lists the commands).

    python scripts/apply_rig_condition.py                      # list the conditions
    python scripts/apply_rig_condition.py test_2026-10-23 --recess 18.0   # kgf/cm^2A
"""

from __future__ import annotations

import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from mochi.common.rig_conditions import CONDITIONS, KGF_PER_CM2_PA  # noqa: E402

CHAMBER = ROOT / "src" / "mochi" / "common" / "chamber.py"
NAMES = {
    "SUCTION_PORT_PRESSURE_PA": "suction",
    "DISCHARGE_PORT_PRESSURE_PA": "discharge",
    "RECESS_PRESSURE_PA": "recess",
}


def main(argv: list[str]) -> int:
    if not argv:
        for name, c in CONDITIONS.items():
            rec = "not given" if c.recess_kgf_a is None else f"{c.recess_kgf_a:.3f}"
            print(
                f"{name}: suction {c.suction_kgf_a:.3f}, discharge {c.discharge_kgf_a:.3f}, "
                f"recess {rec} kgf/cm^2A -- {c.source}"
            )
        return 0
    # Since 2026-12-03 chamber.py takes the port pressures from inputs/ (INPUT_REGISTRY_SPEC
    # stage 1); rewriting it would hard-code numbers into src again. Refuse; stage 2 deletes this.
    raise SystemExit(
        "apply_rig_condition.py is retired: the default case is set by default_case in "
        "inputs/registry.toml (add or edit inputs/cases/<name>.toml, bump the registry version, "
        "write an inputs/CHANGELOG.md entry, then run tools/check_inputs.py --lock)."
    )
    c = CONDITIONS[argv[0]]  # noqa: F841  (unreachable; kept until stage 2 removes the script)
    recess = c.recess_kgf_a
    if "--recess" in argv:
        recess = float(argv[argv.index("--recess") + 1])
    if recess is None:
        raise SystemExit(f"{argv[0]} has no recess pressure: pass --recess <kgf/cm^2A>")
    values = {"suction": c.suction_kgf_a, "discharge": c.discharge_kgf_a, "recess": recess}
    raw = CHAMBER.read_bytes().decode("utf-8")
    for const, key in NAMES.items():
        pattern = re.compile(rf"^{const} = [^\r\n]*", re.MULTILINE)  # keeps CRLF intact
        if len(pattern.findall(raw)) != 1:
            raise SystemExit(f"{const} not found exactly once in {CHAMBER}")
        line = f"{const} = {values[key]:.4f} * KGF_PER_CM2_PA  # {argv[0]}"
        raw = pattern.sub(line.replace("\\", "\\\\"), raw)
    CHAMBER.write_bytes(raw.encode("utf-8"))
    print(
        f"{CHAMBER.name}: {argv[0]} -> "
        + ", ".join(
            f"{k} {v:.3f} kgf/cm^2A ({v * KGF_PER_CM2_PA / 1e6:.4f} MPa)" for k, v in values.items()
        )
    )
    print("physics changed: rerun the speed sweep, deck figures and scripts/build_field_kit.py")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
