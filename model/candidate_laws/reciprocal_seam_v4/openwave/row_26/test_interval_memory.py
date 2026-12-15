"""Independent regional clock, branch and finite-energy checks."""

import json
from math import atanh, cos, exp, log, pi, sin, sqrt

import numpy as np
import pytest
from scipy.integrate import quad

from . import interval_memory as mem

pulse = mem.pulse


def test_receipt_and_clock_curvature():
    old = json.loads(mem.OUT.read_text())
    for row, saved in zip(mem.report()["pulses"], old["pulses"], strict=True):
        np.testing.assert_allclose(row["late_slopes"], saved["late_slopes"], rtol=1e-9)
        a, b, c = row["late_slopes"]
        assert b > a and 0 < c - b < b - a
        assert row["control"] == pytest.approx(saved["control"], rel=1e-8, abs=1e-14)
        for est, target in zip(row["estimates"], saved["estimates"], strict=True):
            assert est == pytest.approx(target, rel=1e-6)
            assert 0 < est["with_errors"] <= est["estimated"] < row["energy"]
        assert row["estimates"][-1]["with_errors"] > 0.99 * row["energy"]


@pytest.mark.parametrize("x", (1 / 4, 3 / 8, 1 / 2))
@pytest.mark.parametrize("b", pulse.WIDTHS)
def test_clock_projection_and_energy(x, b):
    chi = atanh(x)
    q = sqrt(1 - x * x)
    for a in (0.47, 0.5, 0.523):
        end = exp(chi) * a

        # Integrate directly in the station's boosted flat time u=q*m.
        def integrand(u):
            m = u / q
            value = (
                pulse.jet(m - 0.5 + m * x, b)[0] - pulse.jet(m - 0.5 - m * x, b)[0]
            ) / (2 * m * x)
            return (
                2
                * pi**2
                * (u - a * exp(-chi))
                * (a - u)
                / (a - a * exp(-chi))
                * value**2
            )

        lo, hi = a * exp(-chi), a
        points = [(0.5 + d) * exp(-chi) for d in (-b, b)]
        observed = quad(integrand, lo, hi, points=points, epsabs=1e-13)[0]
        assert mem.slope(a, end, x, b) == pytest.approx(observed, abs=2e-13)
    n = 32
    squares, gain = mem.scan(x, b, n)
    half = 0.04 / n
    # Recover the compact triangular kernel independently of differences.
    beta = exp(chi)

    def kernel(w):
        return (half - abs(w)) * (beta - 1 - w) / (1 + w) ** 2

    def average(f):
        return quad(lambda w: f(w) * kernel(w), -half, half, points=[0], epsabs=1e-17)[
            0
        ]

    norm = average(lambda _: 1.0)
    assert gain * mem.scale(x) * norm == pytest.approx(4 * (beta - 1))
    for a, y in zip(np.geomspace(mem.LEFT, mem.RIGHT, n + 1), squares, strict=True):
        expected = average(lambda w: pulse.jet(a * (1 + w) - 0.5, b)[0] ** 2) / norm
        assert y == pytest.approx(expected, abs=2e-10)
    assert mem.lower(squares, gain * mem.ERROR) < pulse.energy(b)[0] / 2
    assert 0.01 < mem.LEFT * (1 - half) * exp(-2 * chi)
    assert beta * mem.RIGHT < 0.99 and mem.RIGHT / beta < 0.5 - b
    assert -0.15 < log(2 * mem.LEFT) < log(2 * mem.RIGHT) < 0.13


@pytest.mark.parametrize("b", pulse.WIDTHS)
def test_rotated_profiles_hide_energy(b):
    x = 0.25
    result = mem.control(x, b)
    end = 0.5 * exp(atanh(x))

    # Include square-root averaging factors in the two-component vector.
    def components(t):
        h, dh, _ = pulse.jet(t, b)
        theta = pi * (t / b) ** 2
        u = np.array([cos(theta), sin(theta)])
        return h * u, dh * u + 2 * pi * t / b**2 * h * np.array([-u[1], u[0]])

    def integral(f):
        return quad(f, -b, b, epsabs=1e-14)[0]

    e = pi * integral(lambda t: (0.5 + t) * sum(components(t)[1] ** 2))
    baseline = pulse.energy(b)[0] / 2
    assert e == pytest.approx(baseline + result["extra_energy"], rel=1e-9)

    def k(t):
        v = 0.5 + t
        return (v - mem.LEFT) * (end - v) / ((end - mem.LEFT) * v * v)

    norm = integral(lambda t: k(t) * sum(components(t)[0] ** 2))
    assert norm * mem.scale(x) == pytest.approx(mem.slope(mem.LEFT, end, x, b))
    squared = sum(
        integral(lambda t: k(t) * pulse.jet(t, b)[0] * components(t)[0][j]) ** 2
        for j in (0, 1)
    )
    ratio = result["rotated_yes_slope"] / result["nominal_yes_slope"]
    assert squared / norm**2 == pytest.approx(ratio, rel=1e-9)
    assert 0.92 < ratio < 0.94
    assert result["rotated_yes_slope"] - result["nominal_yes_slope"] > 1.4e-6


@pytest.mark.parametrize("b", pulse.WIDTHS)
def test_one_overlap_certificate(b):
    x = 0.25
    result = mem.control(x, b)
    c = result["error_constant"]
    j = result["clock_norm"]
    e = pulse.energy(b)[0] / 2
    assert mem.certified_lower(j, j * j, j, e, c) == pytest.approx(e, rel=1e-7)
    # Deliberate one part per million relative shortfall in the squared overlap.
    assert 0.99 * e < mem.certified_lower(j, 0.999999 * j**2, j, e, c) < e
    with pytest.raises(ValueError, match="inconsistent"):
        mem.certified_lower(j, 1.01 * j * j, j, e, c)
