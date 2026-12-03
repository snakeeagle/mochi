"""Preflight and stamps (docs/INPUT_REGISTRY_SPEC.md §5–6, §8 ``test_inputs_preflight``).

Marked ``preflight``: these run with the preflight enforcing, as scripts do (tests/conftest.py).
None of them integrates an orbit: an undeclared run must stop *before* it computes.
"""

from __future__ import annotations

import json
import shutil
from dataclasses import replace
from pathlib import Path

import pytest

from mochi.common import inputs, preflight
from mochi.common.contact import AsperityParams
from mochi.common.geometry import RotaryGeometry

pytestmark = pytest.mark.preflight


def test_an_undeclared_override_stops_the_9dof_run_before_it_computes() -> None:
    from mochi.film9.dynamics import integrate_rotor_bush_orbit

    with pytest.raises(inputs.StaleInputError) as err:
        integrate_rotor_bush_orbit(
            RotaryGeometry.default(), asperity_params=AsperityParams(), revolutions=1
        )
    message = str(err.value)
    assert "contact.curved.reduced_modulus_pa" in message  # 115 GPa against 114.2 GPa
    assert "--allow-stale" in message


def test_an_undeclared_override_stops_the_gt7_model() -> None:
    from mochi.gt7.bush_contact6 import Bush6Config, Bush6Model

    with pytest.raises(inputs.StaleInputError, match="contact.mu.bush_boundary"):
        Bush6Model(RotaryGeometry.default(), Bush6Config(mu_b=0.05))


def test_a_declared_override_passes_and_is_recorded() -> None:
    used = preflight.film9_expected("chamber_default")
    used["contact.mu.seal"] = 0.05
    declared = inputs.resolve(
        "chamber_default", {"contact.mu.seal": 0.05}, reason="민감도: 시일 마찰계수"
    )
    stamp = preflight.check(
        "film9", used, declared=declared, allow_stale=False, label="test", recorded={}
    )
    assert stamp["overrides"] == {"contact.mu.seal": 0.05}
    assert stamp["override_reason"] == "민감도: 시일 마찰계수"
    assert stamp["stale_allowed"] is False and "undeclared" not in stamp
    assert preflight.stamp_status(stamp)[0] == "ok"


def test_declare_reason_declares_every_deviation() -> None:
    used = {**preflight.film9_expected("pc2"), "parts.bush_piece_mass_kg": 6.0e-3}
    stamp = preflight.check(
        "film9", used, declared=None, allow_stale=False, label="test", recorded={},
        declare_reason="판 깊이",
    )  # fmt: skip
    assert stamp["case"] == "pc2" and stamp["case_inferred"] is True
    assert stamp["overrides"] == {"parts.bush_piece_mass_kg": 6.0e-3}


def test_an_override_needs_a_reason_and_a_known_key() -> None:
    with pytest.raises(inputs.InputError, match="reason"):
        inputs.resolve("pc2", {"contact.mu.seal": 0.05})
    declared = inputs.resolve("pc2", {"contact.no_such": 1.0}, reason="x")
    with pytest.raises(inputs.InputError, match="not inputs"):
        preflight.check(
            "film9", preflight.film9_expected("pc2"), declared=declared, allow_stale=False,
            label="test", recorded={},
        )  # fmt: skip


def test_the_case_is_inferred_from_the_pressures() -> None:
    assert preflight.infer_case(preflight.film9_expected("seer_a")) == "seer_a"
    assert preflight.infer_case(preflight.gt7_expected("pc2")) == "pc2"
    mixed = {**preflight.film9_expected("seer_a"), "case.recess_pa": 4.0e6}
    assert preflight.infer_case(mixed) is None


def test_allow_stale_continues_and_says_so() -> None:
    used = {**preflight.film9_expected("chamber_default"), "lubricant.viscosity_pa_s": 0.010}
    stamp = preflight.check(
        "film9", used, declared=None, allow_stale=True, label="test", recorded={}
    )
    assert stamp["stale_allowed"] is True
    assert "lubricant.viscosity_pa_s" in stamp["undeclared"]
    assert preflight.stamp_status(stamp)[0] == "stale"


def test_a_folder_out_of_its_lock_stops_a_run(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    root = tmp_path / "inputs"
    shutil.copytree(inputs.current().root, root)
    case = root / "cases" / "seer_a.toml"
    case.write_text(
        case.read_text(encoding="utf-8").replace("[1800,", "[1200, 1800,"),
        encoding="utf-8",
    )
    monkeypatch.setattr(inputs, "current", lambda: inputs.load(root))
    with pytest.raises(inputs.StaleInputError, match="lock"):
        preflight.check(
            "film9", preflight.film9_expected("chamber_default"), declared=None,
            allow_stale=False, label="test", recorded={},
        )  # fmt: skip


def test_an_unstamped_result_stops_a_reader(tmp_path: Path) -> None:
    old = tmp_path / "case_a" / "meta.json"
    old.parent.mkdir()
    old.write_text(json.dumps({"case": "case_a", "fingerprint": "e49c0fee2131"}), encoding="utf-8")
    with pytest.raises(inputs.StaleInputError, match="기록 없음"):
        inputs.verify_results([tmp_path])
    problems = inputs.verify_results([tmp_path], allow_stale=True)
    assert [p["status"] for p in problems] == ["missing"]


def test_a_current_stamp_passes_a_reader_and_a_changed_value_does_not(tmp_path: Path) -> None:
    stamp = preflight.check(
        "gt7", preflight.gt7_expected("seer_a"), declared=None, allow_stale=False,
        label="test", recorded={},
    )  # fmt: skip
    meta = tmp_path / "m" / "meta.json"
    meta.parent.mkdir()
    meta.write_text(json.dumps({"case": "m", "inputs": stamp}), encoding="utf-8")
    assert inputs.verify_results([tmp_path]) == []
    stamp = {**stamp, "resolved": {**stamp["resolved"], "contact.flat.reduced_modulus_pa": 115e9}}
    meta.write_text(json.dumps({"case": "m", "inputs": stamp}), encoding="utf-8")
    with pytest.raises(inputs.StaleInputError, match="contact.flat.reduced_modulus_pa"):
        inputs.verify_results([tmp_path])


def test_the_fingerprint_follows_the_inputs(monkeypatch: pytest.MonkeyPatch) -> None:
    from mochi.film9 import io

    today = io.physics_fingerprint()
    cur = inputs.current()
    monkeypatch.setattr(inputs, "current", lambda: replace(cur, physics_digest="0" * 12))
    assert io.physics_fingerprint() != today
