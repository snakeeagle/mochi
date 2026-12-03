"""Lubricant properties: kinematic viscosity, density and dynamic viscosity vs temperature.

Specification: ``docs/oil_change_POE_VG32_median.md`` (2026-10-21). The default oil is a
representative ISO VG 32 polyol ester oil, ``POE_VG32_MEDIAN`` -- the median of ten published
32-grade polyol ester oils, standing in for the planned "RB32G" whose properties are not
public. ``POE_VG32_LOW`` / ``POE_VG32_HIGH`` bound the ten for sensitivity studies. The oil the
model used before (POE ISO VG68 at ~80 degC, a constant 0.010 Pa*s) is kept as
``LEGACY_POE_VG68_80C_PA_S``.

* Kinematic viscosity -- ASTM D341 Walther equation (American Society for Testing and
  Materials viscosity-temperature chart for petroleum products):
  ``log10(log10(nu + 0.7)) = A - B log10(T)``, nu in mm^2/s, T in K.
* Density -- linear in temperature from the 15 degC value.
* Dynamic viscosity -- ``mu = nu * rho``.

Every property is for the NEAT oil. Refrigerant dilution (R22 dissolving in the sump oil of a
high-side shell compressor) lowers the viscosity substantially, but no validated data exist yet;
the ``refrigerant_dilution`` argument is reserved and refuses any value until it is implemented.
"""

from __future__ import annotations

import warnings
from dataclasses import dataclass
from math import isfinite, log10

from mochi.common import inputs

KELVIN_OFFSET = 273.15
#: Walther offset in ASTM D341 (mm^2/s).
WALTHER_OFFSET_CST = 0.7


@dataclass(frozen=True, slots=True)
class OilProperties:
    """One lubricant: Walther constants, linear density, and its validated temperature range."""

    name: str
    base_oil: str
    nu40_cst: float  # kinematic viscosity at 40 degC, mm^2/s
    nu100_cst: float  # kinematic viscosity at 100 degC, mm^2/s
    walther_a: float
    walther_b: float
    rho15_g_cm3: float  # density at 15 degC
    drho_dt_g_cm3_k: float  # density temperature coefficient
    valid_t_c: tuple[float, float] = (0.0, 120.0)


def walther_constants(nu40_cst: float, nu100_cst: float) -> tuple[float, float]:
    """A, B of the Walther equation through the 40 degC and 100 degC viscosities."""

    y1 = log10(log10(nu40_cst + WALTHER_OFFSET_CST))
    y2 = log10(log10(nu100_cst + WALTHER_OFFSET_CST))
    t40, t100 = log10(40.0 + KELVIN_OFFSET), log10(100.0 + KELVIN_OFFSET)
    b = (y1 - y2) / (t100 - t40)
    return y1 + b * t40, b


def _oil_from_inputs(name: str, data: inputs.Table) -> OilProperties:
    """One oil of ``inputs/lubricant.toml`` [oils]. Walther A, B as given, or through the two
    viscosity points when the table gives none."""

    if "walther_a" in data:
        a, b = data.walther_a, data.walther_b
    else:
        a, b = walther_constants(data.nu40_cst, data.nu100_cst)
    return OilProperties(
        name=name,
        base_oil=data.base_oil,
        nu40_cst=data.nu40_cst,
        nu100_cst=data.nu100_cst,
        walther_a=a,
        walther_b=b,
        rho15_g_cm3=data.rho15_g_cm3,
        drho_dt_g_cm3_k=data.drho_dt_g_cm3_k,
        valid_t_c=(data.valid_min_c, data.valid_max_c),
    )


_LUBRICANT = inputs.current().lubricant
#: Every oil of inputs/lubricant.toml, by name.
OILS = {name: _oil_from_inputs(name, _LUBRICANT.oils[name]) for name in _LUBRICANT.oils}
#: Median of ten published ISO VG 32 polyol ester oils (spec section 2.1). The Walther
#: constants are the specification's values, which pass through 31.8 / 5.65 mm^2/s.
POE_VG32_MEDIAN = OILS["POE_VG32_MEDIAN"]
#: Lower bound of the ten (ENEOS Ze-GLES RB32 basis), spec section 4.1.
POE_VG32_LOW = OILS["POE_VG32_LOW"]
#: Upper bound of the ten (Fuchs Reniso Triton SEZ 32 basis), spec section 4.1.
POE_VG32_HIGH = OILS["POE_VG32_HIGH"]

#: The oil before 2026-10-21: POE ISO VG68 at ~80 degC, a constant (no temperature model).
LEGACY_POE_VG68_80C_PA_S = _LUBRICANT.legacy_poe_vg68_80c_pa_s


def _check_temperature(t_c: float, oil: OilProperties) -> None:
    if not isfinite(t_c):
        raise ValueError("Oil temperature must be finite.")
    lo, hi = oil.valid_t_c
    if not lo <= t_c <= hi:
        warnings.warn(
            f"{oil.name}: {t_c} degC is outside the validated range {lo}-{hi} degC",
            stacklevel=3,
        )


def kinematic_viscosity_m2_s(t_c: float, oil: OilProperties = POE_VG32_MEDIAN) -> float:
    """Neat-oil kinematic viscosity (m^2/s) at ``t_c`` degC, ASTM D341 Walther equation."""

    _check_temperature(t_c, oil)
    t_k = t_c + KELVIN_OFFSET
    nu_cst = 10.0 ** (10.0 ** (oil.walther_a - oil.walther_b * log10(t_k))) - WALTHER_OFFSET_CST
    return nu_cst * 1.0e-6


def density_kg_m3(t_c: float, oil: OilProperties = POE_VG32_MEDIAN) -> float:
    """Neat-oil density (kg/m^3) at ``t_c`` degC, linear from the 15 degC value."""

    _check_temperature(t_c, oil)
    return (oil.rho15_g_cm3 + oil.drho_dt_g_cm3_k * (t_c - 15.0)) * 1000.0


def dynamic_viscosity_pa_s(
    t_c: float,
    oil: OilProperties = POE_VG32_MEDIAN,
    refrigerant_dilution: object | None = None,
) -> float:
    """Dynamic viscosity (Pa*s) at ``t_c`` degC, ``mu = nu * rho``.

    ``refrigerant_dilution`` is reserved for a dilution correction (spec section 5: needs a
    Daniel plot for R22 or measured dissolved fraction and viscosity) and refuses any value.
    """

    if refrigerant_dilution is not None:
        raise NotImplementedError("Refrigerant dilution correction is not validated yet.")
    return kinematic_viscosity_m2_s(t_c, oil) * density_kg_m3(t_c, oil)


#: Oil in use and its temperature. The sump temperature is provisional, 70-80 degC (spec
#: section 1, superheat 25-35 K over the saturated discharge); the midpoint is used until
#: it is measured. mu(70) = 10.96, mu(75) = 9.54, mu(80) = 8.36 mPa*s.
#: Both from inputs/lubricant.toml.
OIL = OILS[_LUBRICANT.oil]
OIL_TEMPERATURE_C = _LUBRICANT.temperature_c

#: Dynamic viscosity every film, bearing and contact model uses by default (Pa*s).
LUBRICANT_VISCOSITY_PA_S = dynamic_viscosity_pa_s(OIL_TEMPERATURE_C, OIL)
