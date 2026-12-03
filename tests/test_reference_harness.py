"""Pin the reference-machine (J08) validation harness.

This harness had **no test at all** until now, which is how its best-fit parameters came to
be lost: ``scripts/validate_reference_bush.py`` printed them to stdout and saved only the
waveform, so ``refs/fit_roller.npy`` survived with no record of what produced it. They were
recovered on 2026-09-28 by re-running the sweep and matching that file, and
:data:`mochi.film9.reference.BEST_FIT` now holds them.

The baseline test below is what makes the staged physics port measurable: every stage is an
A-B against this exact waveform, so a change in the score has to come from the physics
rather than from a moved fit.
"""

from __future__ import annotations

import dataclasses

import numpy as np
import pytest

from mochi.film9.reference import (
    LEGACY_2026_08_14,
    SwingReference,
    load_measurement,
    run,
    run_config,
    waveform_metrics,
)


@pytest.fixture(scope="module")
def measurement():
    return load_measurement()


@pytest.fixture(scope="module")
def baseline():
    """The 2026-08-14 configuration under its own numerics (~2 s)."""

    out = run_config(LEGACY_2026_08_14)
    assert out is not None, "the frozen baseline must integrate"
    return out


def test_measurement_grid_is_the_digitised_fig8(measurement):
    """72 angles on a 5 deg grid, with the peak-to-peak the validation document quotes."""

    angles, hu, hl = measurement
    assert angles.shape == hu.shape == hl.shape == (72,)
    assert angles[0] == pytest.approx(2.5)
    assert np.allclose(np.diff(angles), 5.0)
    # docs/reference_bush_validation.md section 3.1/3.2: measured swings of 9.13 and 6.43 um.
    assert np.ptp(hu) == pytest.approx(9.129, abs=5e-3)
    assert np.ptp(hl) == pytest.approx(6.425, abs=5e-3)
    assert np.all(hu > hl), "the upper edge runs thicker at every angle (J08: back pressure)"


def test_best_fit_reproduces_the_2026_08_14_waveform(baseline):
    """The frozen baseline, bit-for-bit on the development machine.

    ``refs/fit_roller.npy`` is the section 3.2 waveform and the only reproducible artifact
    of that work (``refs/fit_best.npy`` came from an earlier harness that was never
    committed).

    **Tolerance, and why it is not zero.** Lifting the harness into the package reproduced
    this file *exactly*. Replacing its copied journal mapping with
    ``rotor_dynamics._film_force_on_rotor`` then moved it by 4.5e-4 um: the two agree to
    6e-6 N over 3000 sampled states -- last-bit differences (``math.hypot`` against
    ``numpy.hypot``) amplified by five revolutions of stiff integration, not a change of
    model. 1e-2 um leaves room for that and for a different LAPACK, and is still three
    orders below the ~10 um waveform and far below anything physical.
    """

    hu, hl, _ = baseline
    reference = np.load("refs/fit_roller.npy")
    assert np.max(np.abs(hu - reference[1])) < 1e-2
    assert np.max(np.abs(hl - reference[2])) < 1e-2


def test_baseline_score_matches_the_validation_document(baseline, measurement):
    """Section 3.2's numbers, recomputed from the waveform rather than transcribed."""

    hu, hl, _ = baseline
    _, hu_m, hl_m = measurement
    metrics = waveform_metrics(hu, hl, hu_m, hl_m)
    assert metrics.rms_upper_um == pytest.approx(5.34, abs=5e-3)
    assert metrics.rms_lower_um == pytest.approx(1.62, abs=5e-3)
    assert metrics.rms_combined_um == pytest.approx(3.945, abs=5e-3)
    assert metrics.correlation_upper == pytest.approx(0.760, abs=5e-3)
    # The failure that matters: the model is thick on the upper edge at EVERY angle. A fit
    # that merely moves cannot fix a one-signed residual, which is why the port is judged on
    # this rather than on the RMS alone.
    assert metrics.upper_residual_negative_fraction == 1.0


def test_the_reported_tilt_is_the_clamp_not_the_dynamics(measurement):
    """The 2026-08-14 tilt limiter binds at **every** sample, so the attitude is algebraic.

    This is the finding that reframes the whole comparison. The limiter
    ``g = clip(gam, +-gmax)`` exists to keep the film solvers away from a closed film, but
    the integrated tilt state reaches 0.334 rad (19 deg) against a limit of ~1e-3 rad, so it
    binds 144/144. Outside the clamp ``g`` does not depend on ``gam``, which leaves the flat
    film's moment with no restoring stiffness and makes the tilt a free double integrator.

    The consequence is checkable on the tracked baseline itself, with no integration:
    ``(h_u - h_l)/2 == (L/2) * gmax(h_0)`` holds to 0.06 % at all 72 angles, so the reported
    edge split -- and the "model tilt 0.0638-0.1277 deg" of
    ``docs/reference_bush_validation.md`` section 3.2 -- is an algebraic function of the gap
    alone. J08 measures the attitude; the 2026-08-14 model does not solve for it.

    Kept as a **passing** test of the present state rather than an xfail, because it is the
    thing being fixed: when the tilt becomes a real degree of freedom this test is what has
    to be rewritten, deliberately, with the new behaviour stated.
    """

    _, hu, hl = measurement
    reference = np.load("refs/fit_roller.npy")
    gap_m = 0.5 * (reference[1] + reference[2]) * 1e-6
    flat_clearance = LEGACY_2026_08_14.flat_clearance_m
    tilt_limit = (
        0.9 * np.minimum(gap_m, flat_clearance - gap_m) / (0.5 * LEGACY_2026_08_14.pad_length_m)
    )
    half_split_um = 0.5 * SwingReference().sensor_spacing_m * tilt_limit * 1e6
    assert np.allclose(half_split_um, 0.5 * (reference[1] - reference[2]), rtol=1e-3)

    out = run_config(LEGACY_2026_08_14, return_diagnostics=True)
    assert out is not None
    diagnostics = out[3]
    assert diagnostics.tilt_clamped_fraction == 1.0
    assert diagnostics.peak_tilt_state_rad > 100.0 * diagnostics.peak_tilt_limit_rad
    # The gap limiter, by contrast, is doing the guard job it was written for.
    assert diagnostics.gap_clamped_fraction == 0.0


def test_run_config_matches_the_positional_form(measurement):
    """``HarnessConfig`` is plumbing, not a second model."""

    angles = measurement[0]
    config = dataclasses.replace(LEGACY_2026_08_14, revolutions=1, samples=48)
    from_config = run_config(config, angles_deg=angles)
    positional = run(
        20e-6,
        40e-6,
        8.0e-3,
        20e-6,
        revs=1,
        samples=48,
        angles_deg=angles,
        duplicate_endpoint=True,
        segment_geometry=False,
        gap_normal_axis=False,
        absolute_cavitation_floor=False,
        roller_gas_load=False,
        asperity_contact=False,
        solve_tilt=False,
    )
    assert from_config is not None and positional is not None
    for left, right in zip(from_config, positional, strict=True):
        assert np.array_equal(left, right)


def test_slide_speed_and_swing_rate_are_the_derivatives_they_claim():
    """``U = d rho/dt`` and ``psi_dot = d psi/dt``, checked against finite differences.

    Both are closed forms written next to the quantity they differentiate, so a sign or a
    factor can drift without anything downstream complaining -- and the flat film is driven
    directly by ``U``.
    """

    reference = SwingReference()
    omega = reference.angular_speed_rad_s
    step = 1e-7
    for theta in (0.4, 1.3, 2.9, 4.4, 5.8):
        rho_rate = (
            (reference.roller_to_bush_m(theta + step) - reference.roller_to_bush_m(theta - step))
            / (2.0 * step)
            * omega
        )
        psi_rate = (
            (reference.swing_angle_rad(theta + step) - reference.swing_angle_rad(theta - step))
            / (2.0 * step)
            * omega
        )
        assert reference.slide_speed_m_s(theta) == pytest.approx(rho_rate, rel=1e-6)
        assert reference.swing_rate_rad_s(theta) == pytest.approx(psi_rate, rel=1e-6)
