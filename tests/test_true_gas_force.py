"""Chamber-side opening-aware true-geometry gas force and shaft torque (PHYSICS.md 4.5)."""

import math

import pytest

from mochi.common.chamber import (
    RECESS_PRESSURE_PA,
    build_cycle_trace,
    gas_load,
    indicated_work_j,
    peak_rotor_force_n,
    true_gas_load,
    true_gas_torque_work_j,
)
from mochi.common.geometry import RotaryGeometry

TRACE_SAMPLES = 72
TRACE_STEP_M = 2.0e-4
CROSS_CHECK_SAMPLES = 180

#: Rotor gas-load arguments with no model default (groove-arc split, 2026-11-26).
GAS = {"recess_pressure_pa": RECESS_PRESSURE_PA, "land_mode": "linear"}


@pytest.fixture(scope="module")
def trace():
    return build_cycle_trace(
        RotaryGeometry.default(), samples=TRACE_SAMPLES, grid_step_m=TRACE_STEP_M
    )


def test_gas_moment_about_rotor_centre_is_nonzero(trace) -> None:
    """The asymmetric chamber-side opening shifts the pressure centre: moment about O_b (4.13)."""

    geometry = RotaryGeometry.default()
    load = true_gas_load(geometry, math.radians(226.0), trace=trace, **GAS)
    # the true resultant does not pass through O_r, so a finite moment exists
    assert abs(load.rotor_moment_about_center_nm) > 1.0
    assert math.isfinite(load.rotor_moment_about_center_nm)


def test_torque_work_equals_the_indicated_work(trace) -> None:
    """The true shaft-torque integral is the true indicated work, above circular."""

    geometry = RotaryGeometry.default()
    work = true_gas_torque_work_j(geometry, samples=CROSS_CHECK_SAMPLES, trace=trace)
    indicated = indicated_work_j(geometry, samples=CROSS_CHECK_SAMPLES, trace=trace)

    # oint T dtheta = -oint p dV = W, evaluated seam-safely (Section 4.5).
    assert work.torque_work_j == pytest.approx(indicated.net_work_j, rel=1.0e-9)
    assert work.power_w == pytest.approx(indicated.power_w, rel=1.0e-9)
    # The rotor chamber-side opening lifts the circular-rotor closed form (~3%, 715 -> 738 W).
    assert work.power_w > work.circular_power_w
    assert work.power_w / work.circular_power_w == pytest.approx(1.03, abs=0.02)


@pytest.mark.parametrize("theta_deg", [200.0, 235.0, 300.0])
def test_true_force_is_the_circular_form_plus_the_recess_groove(theta_deg, trace) -> None:
    """The groove bottom at the crank-side pressure moves the net load off the OD-disc form.

    Until 2026-11-26 the whole groove arc took chamber gas, the chamber-side cavity then lowered the
    load below the circular closed form (793 < 1070 N at 235 deg) and this test asserted that.
    The groove bottom faces the 1.57 MPa crank-side channel, above the 1.49 MPa compression
    chamber, and its ~960 N push now lifts the true load above circular in delivery (1074 N at
    235, 774 vs 541 N at 300 deg). What stays true is the split: dropping the crank side to the
    suction pressure must lower the load, by the groove bottom's share alone.
    """

    geometry = RotaryGeometry.default()
    theta = math.radians(theta_deg)
    true_load = true_gas_load(geometry, theta, trace=trace, **GAS)
    circular_mag = math.hypot(*gas_load(geometry, theta, trace=trace).rotor_force_n)
    assert true_load.rotor_force_mag_n == pytest.approx(
        math.hypot(*true_load.rotor_force_n), rel=1.0e-12
    )
    low = true_gas_load(
        geometry,
        theta,
        trace=trace,
        recess_pressure_pa=true_load.suction_pressure_pa,
        land_mode="linear",
    )
    assert low.rotor_force_mag_n < true_load.rotor_force_mag_n
    assert 0.3 * circular_mag < true_load.rotor_force_mag_n < 2.0 * circular_mag


def test_peak_rotor_force_is_physical_and_below_circular(trace) -> None:
    """The peak reaction is kN-scale but ~20% under the circular peak (~3.3 kN)."""

    geometry = RotaryGeometry.default()
    peak = peak_rotor_force_n(geometry, trace=trace, **GAS)

    assert 1.0e3 < peak < 3.0e3
    # Well below the circular closed-form peak of Section 4.6.
    assert peak < 3.0e3


def test_seal_over_window_is_rejected() -> None:
    with pytest.raises(ValueError, match="seal-over"):
        true_gas_load(RotaryGeometry.default(), 0.0, **GAS)


@pytest.mark.parametrize("angle", [math.inf, math.nan])
def test_non_finite_angle_is_rejected(angle) -> None:
    with pytest.raises(ValueError, match="finite"):
        true_gas_load(RotaryGeometry.default(), angle, **GAS)


def test_torque_work_rejects_too_few_samples() -> None:
    with pytest.raises(ValueError, match="eight"):
        true_gas_torque_work_j(RotaryGeometry.default(), samples=4)


def test_peak_force_rejects_too_few_samples() -> None:
    with pytest.raises(ValueError, match="eight"):
        peak_rotor_force_n(RotaryGeometry.default(), samples=4, **GAS)
