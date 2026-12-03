"""Input registry content digest and lock (docs/INPUT_REGISTRY_SPEC.md §4.2)."""

from __future__ import annotations

import re
import shutil
import subprocess
import sys
from pathlib import Path

from mochi.common import inputs

ROOT = inputs.find_root()
TOOL = ROOT.parent / "tools" / "check_inputs.py"


def _copy(tmp_path: Path) -> Path:
    dst = tmp_path / "inputs"
    shutil.copytree(ROOT, dst)
    return dst


def _digest(root: Path) -> str:
    return inputs.content_digest(root)[0]


def test_the_repository_inputs_match_their_lock() -> None:
    ok, message = inputs.current().lock_status()
    assert ok, message


def test_comments_key_order_and_number_spelling_do_not_move_the_digest(tmp_path: Path) -> None:
    root = _copy(tmp_path)
    before = _digest(root)
    path = root / "lubricant.toml"
    text = path.read_text(encoding="utf-8")
    text = "# a new comment line\n" + text.replace("temperature_c = 75.0", "temperature_c = 75")
    path.write_text(text, encoding="utf-8")
    materials = root / "materials.toml"
    lines = materials.read_text(encoding="utf-8").splitlines()
    i = next(k for k, line in enumerate(lines) if line.startswith("youngs_modulus_pa"))
    lines[i], lines[i + 1] = lines[i + 1], lines[i]  # swap two keys of one table
    materials.write_text("\n".join(lines) + "\n", encoding="utf-8")
    assert _digest(root) == before


def test_a_changed_value_moves_the_digest_and_breaks_the_lock(tmp_path: Path) -> None:
    root = _copy(tmp_path)
    before = _digest(root)
    path = root / "cases" / "chamber_default.toml"  # a value no check_* guards
    path.write_text(
        path.read_text(encoding="utf-8").replace("frequency_hz = 30.0", "frequency_hz = 60.0"),
        encoding="utf-8",
    )
    assert _digest(root) != before
    ok, message = inputs.load(root).lock_status()
    assert not ok and "lock" in message


def test_lock_refuses_without_a_changelog_entry(tmp_path: Path) -> None:
    root = _copy(tmp_path)
    reg = root / "registry.toml"
    reg.write_text(
        re.sub(
            r'(?m)^version = "[^"]+"', 'version = "2099.01.01-1"', reg.read_text(encoding="utf-8")
        ),
        encoding="utf-8",
    )
    lock_before = (root / inputs.LOCK_NAME).read_text(encoding="utf-8")
    run = subprocess.run(
        [sys.executable, str(TOOL), "--root", str(root), "--lock"],
        capture_output=True,
        text=True,
        check=False,
    )
    assert run.returncode == 1
    assert (root / inputs.LOCK_NAME).read_text(encoding="utf-8") == lock_before
