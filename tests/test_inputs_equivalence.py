"""Bitwise guard: today's src reproduces the reference arrays to the last bit.

The arrays are those of ``scripts/check_code_move_equivalence.py`` (a short 유막 9 자유도 orbit and
six G-T static frames). Every stage that only moves code or values must leave them bitwise
unchanged, and the physics fingerprint with them.

Reference history:

* ``input_registry_stage1_before.npz`` -- src before input-registry stage 1
  (``archive/pre_input_registry_2026-12-03/src``), fingerprint ``e49c0fee2131``; held through
  registry stages 1-2 and direction-audit stages 1-2.
* ``equivalence_reference_2026-12-03_flat_s.npz`` (current) -- after the flat coordinate ``s``
  was moved to the centre of the whole flat (PHYSICS.md 8.2), fingerprint ``9ba1a7703a05``. Same
  equation, but not bitwise: loads at fixed states agree to 3.2e-14, the short orbit moves by up
  to 3.9e-2 (a one-ulp tilt change moves it by 5.5e-2), so the reference was re-made with the new
  code at the user's request (2026-12-03). No ``_SAME_PHYSICS_AS`` alias: caches made before are
  stale.

Bitwise is a same-machine claim (same numpy / BLAS build). If this fails after a library
upgrade rather than a code change, re-make the reference from the backup src.
"""

from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

REPO = Path(__file__).resolve().parents[1]
REFERENCE = REPO / "tests" / "data" / "equivalence_reference_2026-12-03_flat_s.npz"
SCRIPT = REPO / "scripts" / "check_code_move_equivalence.py"
OLD_FINGERPRINT = "9ba1a7703a05"  # the reference's fingerprint


@pytest.mark.slow
def test_stage1_orbit_and_gt_frames_are_bitwise_unchanged(tmp_path: Path) -> None:
    out = tmp_path / "after.npz"
    env = {**os.environ, "PYTHONPATH": str(REPO / "src")}
    run = subprocess.run(
        [sys.executable, str(SCRIPT), str(out)],
        env=env,
        capture_output=True,
        text=True,
        check=False,
        cwd=REPO,
    )
    assert run.returncode == 0, run.stderr[-2000:]
    assert f"fingerprint {OLD_FINGERPRINT}" in run.stdout
    before, after = np.load(REFERENCE), np.load(out)
    assert sorted(before.files) == sorted(after.files)
    differ = [k for k in before.files if not np.array_equal(before[k], after[k], equal_nan=True)]
    assert differ == []
