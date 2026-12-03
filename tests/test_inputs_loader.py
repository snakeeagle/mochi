"""Input registry loader (``mochi.common.inputs``, docs/INPUT_REGISTRY_SPEC.md stage 1).

The values below are the ones the src constants carried before they moved to ``inputs/``;
the loader must give them back, and the src modules must give back exactly the loader's.
"""

from __future__ import annotations

import shutil
from pathlib import Path

import pytest

from mochi.common import inputs

ROOT = inputs.find_root()


def _copy(tmp_path: Path) -> Path:
    dst = tmp_path / "inputs"
    shutil.copytree(ROOT, dst)
    return dst


def _replace(path: Path, old: str, new: str) -> None:
    text = path.read_text(encoding="utf-8")
    assert old in text, f"{old!r} not in {path}"
    path.write_text(text.replace(old, new, 1), encoding="utf-8")


def test_derived_values_match_the_checks() -> None:
    d = inputs.current().derived
    assert d["e_prime_pa"]["bush_curved"] == pytest.approx(114.2e9, rel=1e-3)
    assert d["e_prime_pa"]["bush_flat"] == pytest.approx(110.7e9, rel=1e-3)
    assert d["e_prime_pa"]["seal"] == pytest.approx(223.7e9, rel=1e-3)
    assert d["seal_palmgren_coeff"] == pytest.approx(3.96e-5, rel=1e-3)
    assert d["parts"]["roller_mass_kg"] == pytest.approx(0.2697, rel=1e-3)
    assert d["parts"]["roller_polar_inertia_kg_m2"] == pytest.approx(2.070e-4, rel=1e-3)
    assert d["parts"]["bush_piece_mass_kg"] == pytest.approx(6.567e-3, rel=1e-3)
    assert d["viscosity_pa_s"] == pytest.approx(0.009535, rel=1e-3)


def test_src_constants_are_the_loader_values_bitwise() -> None:
    """src computes its own derived constants from the same inputs; they must agree exactly."""

    from mochi.common import contact, oil
    from mochi.common.journal import ROTOR_MASS_KG
    from mochi.common.rigid_body import BUSH_PIECE_MASS_KG

    d = inputs.current().derived
    assert contact.E_PRIME_BUSH_ROLLER_PA == d["e_prime_pa"]["bush_curved"]
    assert contact.E_PRIME_BUSH_VANE_PA == d["e_prime_pa"]["bush_flat"]
    assert contact.E_PRIME_SEAL_PA == d["e_prime_pa"]["seal"]
    assert contact.SEAL_PALMGREN_COEFF == d["seal_palmgren_coeff"]
    assert oil.LUBRICANT_VISCOSITY_PA_S == d["viscosity_pa_s"]
    assert ROTOR_MASS_KG == d["parts"]["roller_mass_kg"]
    assert BUSH_PIECE_MASS_KG == d["parts"]["bush_piece_mass_kg"]


def test_default_case_drives_the_chamber_pressures() -> None:
    from mochi.common import chamber
    from mochi.common.geometry import RotaryGeometry

    case = inputs.current().case()
    assert case.name == inputs.current().default_case == "chamber_default"
    assert chamber.SUCTION_PORT_PRESSURE_PA == case.suction_pa == 6.3 * inputs.KGF_PER_CM2_PA
    assert chamber.DISCHARGE_PORT_PRESSURE_PA == case.discharge_pa
    assert chamber.RECESS_PRESSURE_PA == case.recess_pa == 16.0 * inputs.KGF_PER_CM2_PA
    assert chamber.DEFAULT_POLYTROPIC_EXPONENT == case.polytropic_exponent == 1.10
    assert RotaryGeometry.default().frequency_hz == 30.0


def test_case_pressure_units() -> None:
    cur = inputs.current()
    seer = cur.case("seer_a")  # gauge readings, + 1 atm
    assert seer.suction_pa == pytest.approx((5.73 + inputs.ATM_KGF_PER_CM2) * 98066.5)
    assert seer.recess_pa == pytest.approx(1.6704e6, rel=1e-4)  # 16 kgf/cm^2G
    assert cur.case("pc2").recess_pa == 4.0e6  # given in Pa (sourced, external system)


def test_a_check_mismatch_stops(tmp_path: Path) -> None:
    root = _copy(tmp_path)
    path = root / "lubricant.toml"
    _replace(path, "check_viscosity_pa_s = 0.009535", "check_viscosity_pa_s = 0.010")
    with pytest.raises(inputs.InputError, match="oil viscosity"):
        inputs.load(root)


def test_a_missing_folder_stops(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setenv(inputs.ENV_VAR, str(tmp_path / "nowhere"))
    with pytest.raises(inputs.InputError, match="registry.toml"):
        inputs.find_root()


def test_an_unknown_default_case_stops(tmp_path: Path) -> None:
    root = _copy(tmp_path)
    _replace(root / "registry.toml", 'default_case = "chamber_default"', 'default_case = "nope"')
    with pytest.raises(inputs.InputError, match="default_case"):
        inputs.load(root)


def test_tables_are_read_only() -> None:
    with pytest.raises(AttributeError):
        inputs.current().lubricant.temperature_c = 80.0  # type: ignore[misc]
    with pytest.raises(inputs.InputError):
        inputs.current().lubricant.no_such_key  # noqa: B018
    assert "temperature_c" in inputs.current().lubricant
    assert "no_such_key" not in inputs.current().lubricant
