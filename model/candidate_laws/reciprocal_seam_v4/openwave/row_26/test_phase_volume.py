"""Independent synthetic phase surveys. No measured metric or clock is assumed."""

import numpy as np
import pytest
from numpy.polynomial.legendre import leggauss

PITCH = np.pi * np.array([1 / 8, 1 / 4, 1 / 2, 2 / 3])


def survey(t, h, gain, clock, potential, b, common=0):
    # Physical ray phase at fixed fractional radius x. A change of the
    # common time unit scales the complete Hamiltonian, including U.
    nodes, weights = leggauss(32)
    x = (nodes + 1) / 2
    radius = np.exp(t * h)
    r = radius * x
    dr = radius * weights / 2
    g = np.exp(t * gain * x**2 * (0.5 + 0.1 * x**2))
    rim_rate = np.exp(t * common)
    lapse = rim_rate * np.exp(t * clock * (1 - x**2) * (1 + 0.3 * x**2))
    u = rim_rate * t * potential * (1 - x**4)
    energy = rim_rate * (np.arccos(np.cos(PITCH / 2) ** 2) + b)
    local = (energy[:, None] - u) / lapse - b
    assert np.all((0 < local) & (local < np.pi / 2))
    wave = np.arccos(2 * np.cos(local) - 1)

    # Measure angular phase per radian and radial phase increments on
    # adjacent frequency pairs. Normalize each by its own rim reading.
    angle = np.diff(wave * r, axis=0)
    radial = np.diff(wave * g * dr, axis=0)
    rim = np.diff(PITCH * radius)
    return 3 * np.sum(angle**2 * radial, axis=1) / rim**3


@pytest.mark.parametrize(
    "arm",
    [
        (0.17, 1, 0.2, 0, 0.37),
        (0, 0, 0.2, 0, 0),  # radial clock gradient alone
        (0, 0, 0, 0.14, 0.37),  # z = .08 with zero mean lapse variation
        (-0.11, 1, 0.2, -0.14, 0.37),
    ],
)
def test_recover_volume_and_relative_clock(arm):
    step = 0.0005
    values = [survey(i * step, *arm) for i in (-2, -1, 1, 2)]
    y = np.array([1, -8, 8, -1]) @ np.log(values) / (12 * step)
    k = PITCH
    w = np.arccos((1 + np.cos(k)) / 2)
    v = np.sin(k) / (2 * np.sin(w))
    d, e = np.diff(w / v) / np.diff(k), np.diff(1 / v) / np.diff(k)
    design = np.column_stack([np.ones(3), -3 * d, -3 * e])

    # Independent flat-reference means 3∫x² f(x)dx. Rim motion cancels.
    _, gain, clock, potential, b = arm
    n = clock * 79 / 175
    truth = np.array([gain * 12 / 35, n, b * n + 4 * potential / 7])
    np.testing.assert_allclose(y, design @ truth, rtol=0, atol=2e-11)
    np.testing.assert_allclose(np.linalg.solve(design, y), truth, rtol=0, atol=1e-9)
    if gain == 0:
        assert max(y) < -0.01  # a single uncorrected band suggests contraction


def test_common_clock_and_rim_motion():
    # These cancellations hold even at finite amplitude.
    flat = survey(0.25, 0.17, 0, 0, 0, 0.37, common=-0.4)
    np.testing.assert_allclose(flat, 1, rtol=0, atol=1e-13)
    changed = survey(0.25, 0.17, 1, 0.2, -0.14, 0.37, common=-0.4)
    ref = survey(0.25, 0, 1, 0.2, -0.14, 0.37)
    np.testing.assert_allclose(changed, ref, rtol=0, atol=1e-13)
