"""Unclocked radial probes as a check on a central count's density assumption."""

from math import asinh, atanh, cosh, exp, sinh, sqrt, tanh

import pytest
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq


def speed(b, a):
    return sqrt(1 - (1 - b**2) / cosh(a) ** 2)


def integral(a, f):
    return quad(f, 0, a, epsabs=1e-12)[0]


def reading(b, a, time, force):
    """Fixed radar event. The extra control omits the time-gradient term."""
    v = speed(b, a)
    y = -(1 + time) * tanh(a) ** 2 + integral(
        a, lambda s: (1 / speed(b, s) - (not force) * speed(b, s)) * tanh(s) ** 2
    )
    return (1 - v * v) * y / v


def average(b, a, force):
    """Even temporal average of the inferred lapse slope in the affine control."""

    def change(s):
        return (reading(b, s, 0.1, force) - reading(b, s, -0.1, force)) / 0.2

    v = speed(b, a)
    return -v / (1 - v * v) * reading(b, a, 0, force) - integral(a, change)


def observed_speed(b, a, time, force, dial):
    """Independently integrate launch-to-report trajectories with moving ends."""

    def dynamics(s, fields):
        t, v = fields
        r = tanh(s)
        na = -r + dial * (1 + t) * 2 * r * (1 - r * r)
        nt = 0 if force else dial * r * r
        return 1 / v, -(1 - v * v) * (na / v + nt)

    def run(start):
        result = solve_ivp(
            dynamics, (0, a), (start, b), method="DOP853", atol=1e-13, rtol=1e-12
        )
        assert result.success
        return result.y[:, -1]

    initial = time - asinh(sinh(a) / b)
    start = brentq(lambda s: run(s)[0] - time, initial - 0.01, initial + 0.01)
    return run(start)[1]


@pytest.mark.parametrize("b", (0.6, 0.8))
@pytest.mark.parametrize("force", (False, True))
def test_direct_launch(b, force):
    a = atanh(0.5)
    step = 1e-4
    for t in (-0.1, 0, 0.1):
        left = observed_speed(b, a, t, force, -step)
        right = observed_speed(b, a, t, force, step)
        assert (right - left) / (2 * step) == pytest.approx(
            reading(b, a, t, force), abs=3e-8
        )
    assert 0.5 * exp(-0.1 - asinh(sinh(a) / b)) > 0.01
    assert 0.5 * exp(0.1 + a) < 0.99


def test_held_velocity_and_density():
    a = atanh(0.5)
    for b in (0.6, 0.8):
        lapse = average(b, a, False)
        assert lapse == pytest.approx(0.25, abs=1e-12)
        # Identical order and c_raw=1, different physical count calibrations.
        assert abs(1 - 4 * lapse) < 1e-11
        assert average(b, a, True) == pytest.approx(
            0.25 - integral(a, lambda s: speed(b, s) * tanh(s) ** 2)
        )
        assert speed(b, a) / (1 - speed(b, a) ** 2) + a * 15 / (8 * 0.1) < 13.5
    difference = average(0.6, a, True) - average(0.8, a, True)
    assert difference == pytest.approx(0.00774626304591)
    assert difference > 2 * 13.5 * 0.00028
