"""Oil properties against docs/oil_change_POE_VG32_median.md section 4."""

import math

import pytest

from mochi.common.films import LUBRICANT_VISCOSITY_PA_S as FILMS_VISCOSITY
from mochi.common.oil import (
    LEGACY_POE_VG68_80C_PA_S,
    LUBRICANT_VISCOSITY_PA_S,
    OIL,
    OIL_TEMPERATURE_C,
    POE_VG32_HIGH,
    POE_VG32_LOW,
    POE_VG32_MEDIAN,
    density_kg_m3,
    dynamic_viscosity_pa_s,
    kinematic_viscosity_m2_s,
    walther_constants,
)

# (temperature degC, kinematic viscosity mm^2/s, density g/cm^3, dynamic viscosity mPa*s)
SPEC_TABLE = (
    (20.0, 82.24, 0.9893, 81.37),
    (40.0, 31.80, 0.9748, 31.00),
    (50.0, 21.67, 0.9675, 20.96),
    (60.0, 15.48, 0.9601, 14.86),
    (70.0, 11.50, 0.9528, 10.96),
    (75.0, 10.05, 0.9492, 9.54),
    (80.0, 8.84, 0.9456, 8.36),
    (90.0, 6.98, 0.9383, 6.55),
    (100.0, 5.65, 0.9309, 5.26),
)


@pytest.mark.parametrize(("t_c", "nu", "rho", "mu"), SPEC_TABLE)
def test_median_oil_matches_the_specification_table(t_c, nu, rho, mu) -> None:
    assert kinematic_viscosity_m2_s(t_c) * 1e6 == pytest.approx(nu, rel=5e-3)
    assert density_kg_m3(t_c) / 1e3 == pytest.approx(rho, rel=5e-3)
    assert dynamic_viscosity_pa_s(t_c) * 1e3 == pytest.approx(mu, rel=5e-3)


@pytest.mark.parametrize("oil", [POE_VG32_MEDIAN, POE_VG32_LOW, POE_VG32_HIGH])
def test_walther_curve_passes_through_its_40_and_100_degc_inputs(oil) -> None:
    assert kinematic_viscosity_m2_s(40.0, oil) * 1e6 == pytest.approx(oil.nu40_cst, rel=1e-3)
    assert kinematic_viscosity_m2_s(100.0, oil) * 1e6 == pytest.approx(oil.nu100_cst, rel=1e-3)


def test_median_constants_follow_from_the_two_point_formula() -> None:
    a, b = walther_constants(31.8, 5.65)
    assert a == pytest.approx(POE_VG32_MEDIAN.walther_a, abs=1e-5)
    assert b == pytest.approx(POE_VG32_MEDIAN.walther_b, abs=1e-5)


def test_bounding_oils_reproduce_the_specification_spread() -> None:
    """Spec section 4.1: 70 / 80 degC kinematic viscosity of the lowest and highest oils."""

    assert kinematic_viscosity_m2_s(70.0, POE_VG32_LOW) * 1e6 == pytest.approx(10.30, rel=5e-3)
    assert kinematic_viscosity_m2_s(80.0, POE_VG32_LOW) * 1e6 == pytest.approx(7.87, rel=5e-3)
    assert kinematic_viscosity_m2_s(70.0, POE_VG32_HIGH) * 1e6 == pytest.approx(12.13, rel=5e-3)
    assert kinematic_viscosity_m2_s(80.0, POE_VG32_HIGH) * 1e6 == pytest.approx(9.41, rel=5e-3)


def test_default_viscosity_is_the_median_oil_at_the_sump_temperature() -> None:
    assert OIL is POE_VG32_MEDIAN
    assert OIL_TEMPERATURE_C == 75.0
    assert LUBRICANT_VISCOSITY_PA_S == dynamic_viscosity_pa_s(75.0)
    assert FILMS_VISCOSITY == LUBRICANT_VISCOSITY_PA_S
    assert LEGACY_POE_VG68_80C_PA_S == 0.010


def test_refrigerant_dilution_is_refused_until_validated() -> None:
    with pytest.raises(NotImplementedError):
        dynamic_viscosity_pa_s(75.0, refrigerant_dilution=0.12)


def test_outside_the_validated_range_warns() -> None:
    with pytest.warns(UserWarning, match="outside the validated range"):
        kinematic_viscosity_m2_s(130.0)
    with pytest.raises(ValueError):
        kinematic_viscosity_m2_s(math.nan)
