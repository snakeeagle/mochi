"""Re-run the 3600 rpm 9-DOF reference orbits after the seal-friction sign fix (2026-11-23).

Same cases and settings as ``bush6_reference_9dof.py``; output goes to
``results/seal_sign_fix/<cond>/9dof`` so the bush6_contact results (built on the old sign) stay
as they were for the before/after comparison.

    PYTHONPATH=src python scripts/seal_sign_fix_run.py seer_a
"""

import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import bush6_reference_9dof as ref  # noqa: E402

ref.OUT = ROOT / "results" / "seal_sign_fix"

if __name__ == "__main__":
    for key in sys.argv[1:]:
        t0 = time.perf_counter()
        print(key, "->", ref.run(key), f"{time.perf_counter() - t0:.0f} s", flush=True)
