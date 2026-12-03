"""The port pressures and the bush reach the gas load when a case passes its own."""

from __future__ import annotations

from math import radians

import numpy as np

from mochi.common.chamber import (
    DEFAULT_POLYTROPIC_EXPONENT,
    DISCHARGE_PORT_PRESSURE_PA,
    RECESS_PRESSURE_PA,
    SUCTION_PORT_PRESSURE_PA,
    build_cycle_trace,
    port_timed_pressures,
    true_gas_load,
)
from mochi.common.geometry import RotaryGeometry, SwingBush
from mochi.common.rigid_body import _prescribe_gas

GEOMETRY = RotaryGeometry.default()
TRACE = build_cycle_trace(GEOMETRY)

#: Rotor gas-load arguments with no model default (groove-arc split, 2026-11-26).
GAS = {"recess_pressure_pa": RECESS_PRESSURE_PA, "land_mode": "linear"}


def test_defaults_are_the_module_constants() -> None:
    angle = radians(200.0)
    implicit = true_gas_load(GEOMETRY, angle, trace=TRACE, **GAS)
    explicit = true_gas_load(
        GEOMETRY,
        angle,
        trace=TRACE,
        **GAS,
        suction_port_pressure_pa=SUCTION_PORT_PRESSURE_PA,
        discharge_port_pressure_pa=DISCHARGE_PORT_PRESSURE_PA,
        polytropic_exponent=DEFAULT_POLYTROPIC_EXPONENT,
    )
    assert implicit == explicit


def test_passed_pressures_reach_the_load() -> None:
    angle = radians(300.0)  # delivery: compression chamber at the discharge port
    load = true_gas_load(
        GEOMETRY,
        angle,
        trace=TRACE,
        **GAS,
        suction_port_pressure_pa=0.66e6,
        discharge_port_pressure_pa=2.35e6,
    )
    ref = port_timed_pressures(
        GEOMETRY,
        angle,
        trace=TRACE,
        suction_port_pressure_pa=0.66e6,
        discharge_port_pressure_pa=2.35e6,
    )
    assert load.suction_pressure_pa == ref.suction_pressure_pa == 0.66e6
    assert load.compression_pressure_pa == ref.compression_pressure_pa
    assert load.compression_pressure_pa > 2.3e6


def test_prescribed_gas_uses_conditions_and_bush() -> None:
    base = _prescribe_gas(GEOMETRY, 24, TRACE, **GAS)
    same = _prescribe_gas(GEOMETRY, 24, TRACE, SwingBush(), {}, **GAS)
    for a, b in zip(base, same, strict=True):
        np.testing.assert_array_equal(a, b)
    high = _prescribe_gas(GEOMETRY, 24, TRACE, None, {"discharge_port_pressure_pa": 2.35e6}, **GAS)
    assert np.max(high[6]) > np.max(base[6])  # compression pressure follows the condition
