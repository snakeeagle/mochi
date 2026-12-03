"""The field kit (field_kit/lib) must be the repository's own post-processing code, byte for byte.

A change to bench/ or src/mochi/ -- a glare fix in the tracker, a new crank-angle step -- fails
this test until ``python scripts/build_field_kit.py`` has copied it into the kit.
"""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
LIB = ROOT / "field_kit" / "lib"
REBUILD = "field kit out of date: run  python scripts/build_field_kit.py"

pytestmark = pytest.mark.skipif(not (LIB / "MANIFEST.json").exists(), reason="no field kit built")


def _builder():
    path = ROOT / "scripts" / "build_field_kit.py"
    spec = importlib.util.spec_from_file_location("build_field_kit", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_every_pipeline_source_is_in_the_kit() -> None:
    manifest = json.loads((LIB / "MANIFEST.json").read_text(encoding="utf-8"))
    missing = sorted(set(_builder().sources()) - set(manifest))
    assert not missing, f"{REBUILD}; not in the kit: {missing}"


def test_kit_copies_match_the_repository() -> None:
    b = _builder()
    manifest = json.loads((LIB / "MANIFEST.json").read_text(encoding="utf-8"))
    stale = []
    for rel, entry in manifest.items():
        src, kit = ROOT / entry["source"], LIB / rel
        if not src.exists() or not kit.exists() or b.sha256(src) != b.sha256(kit):
            stale.append(rel)
    assert not stale, f"{REBUILD}; differs: {stale}"
