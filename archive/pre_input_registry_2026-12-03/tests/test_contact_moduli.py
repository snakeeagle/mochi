"""Per-pair contact moduli from the part materials (docs/MASS_CM_CAD_UPDATE.md 4, 2026-11-26)."""

from math import radians

import numpy as np
import pytest

from mochi.common.contact import (
    BUSH_CURVED_ASPERITY,
    BUSH_FLAT_ASPERITY,
    DEFAULT_REDUCED_MODULUS_PA,
    E_PRIME_BUSH_ROLLER_PA,
    E_PRIME_BUSH_VANE_PA,
    E_PRIME_SEAL_PA,
    PALMGREN_LINE_CONTACT_COEFF,
    REDUCED_MODULUS_PA,
    SEAL_PALMGREN_COEFF,
    gt_reduced_modulus_pa,
    hertz_reduced_modulus_pa,
)
from mochi.common.geometry import RotaryGeometry
from mochi.gt7.bush_contact6 import Bush6Config, Bush6Model


def test_pair_moduli_from_materials() -> None:
    assert E_PRIME_BUSH_ROLLER_PA == pytest.approx(114.18e9, rel=1e-3)
    assert E_PRIME_BUSH_VANE_PA == pytest.approx(110.71e9, rel=1e-3)
    assert E_PRIME_SEAL_PA == pytest.approx(223.68e9, rel=1e-3)


def test_definitions_reduce_to_the_old_steel_values() -> None:
    """Same formulas with E 210 GPa, nu 0.3 on both sides give the old constants."""
    assert gt_reduced_modulus_pa(210e9, 0.3, 210e9, 0.3) == pytest.approx(115.4e9, rel=1e-3)
    assert hertz_reduced_modulus_pa(210e9, 0.3, 210e9, 0.3) == pytest.approx(
        REDUCED_MODULUS_PA, rel=1e-12
    )


def test_generic_defaults_untouched() -> None:
    """reference.py (other compressor) keeps the generic steel-steel values."""
    assert DEFAULT_REDUCED_MODULUS_PA == 115.0e9
    assert PALMGREN_LINE_CONTACT_COEFF == 3.84e-5


def test_per_face_asperity_and_seal_coefficient() -> None:
    assert BUSH_CURVED_ASPERITY.reduced_modulus_pa == E_PRIME_BUSH_ROLLER_PA
    assert BUSH_FLAT_ASPERITY.reduced_modulus_pa == E_PRIME_BUSH_VANE_PA
    assert SEAL_PALMGREN_COEFF == pytest.approx(3.962e-5, rel=1e-3)


def test_contact_model_uses_the_face_pair_moduli() -> None:
    """Bush6Model's G-T law: curved / flat pressure ratio at one h is the E' ratio."""
    model = Bush6Model(
        RotaryGeometry.default(), Bush6Config(grid_samples=24)
    )
    h = np.array([0.5e-6])
    ratio = model.pressure_law(h, "curved")[0] / model.pressure_law(h, "flat")[0]
    assert ratio == pytest.approx(E_PRIME_BUSH_ROLLER_PA / E_PRIME_BUSH_VANE_PA, rel=1e-12)


def test_contact_model_seal_normal_is_zero_by_default() -> None:
    """N_c (slide F_seal) = 0 in production (GROOVE_ARC_GAS_FIX 2.4): no seal force or moment."""
    model = Bush6Model(RotaryGeometry.default(), Bush6Config(grid_samples=24))
    th = radians(200.0)
    q, v = model.reference_state(th)
    seal = model.evaluate(th, q, v, damping=False)["rotor"]["seal"]
    assert seal == (0.0, 0.0, 0.0)
