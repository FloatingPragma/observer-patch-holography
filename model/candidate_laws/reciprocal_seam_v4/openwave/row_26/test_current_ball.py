"""Compare raw contacts, smooth shifts, the full-ball formula and clock counts."""

import json
from math import cosh, pi, sinh, tanh

import numpy as np
import pytest
from scipy.integrate import quad

from . import current_ball as cb


def test_profiles_and_contact_error(monkeypatch):
    sign = np.array([1] * 5 + [-1])
    points = [
        np.array(p)
        for p in [(0.6, 0.125, -0.0625, 0.03125), (0.375, -0.03, 0.0, 0.047)]
    ]
    for x in points:
        f = cb.profiles(x[0], x[1:])
        for y in points:
            g = cb.profiles(y[0], y[1:])
            expected = -0.5 * (
                (x[0] - y[0]) ** 2 + np.dot(x[1:] - y[1:], x[1:] - y[1:]) / 3
            )
            assert (sign * f) @ g == pytest.approx(expected, abs=2e-15)
        for n in (64, 128, 256):
            field = cb.mesh(x[0], x[1:], n)
            np.testing.assert_allclose(
                field - f, np.r_[np.zeros(4), -1, 1] / (6 * n**2), rtol=0, atol=1e-13
            )
            assert (sign * field) @ field == pytest.approx(-1 / (3 * n**2), abs=1e-13)
    tape = cb.guide.tapes(4, 0)
    monkeypatch.setattr(cb.guide, "tapes", lambda _: tape)
    assert np.max(abs(cb.mesh(x[0], x[1:], 128))) == 0


@pytest.mark.parametrize("a", cb.CAPS)
def test_relative_entropies_arm_by_arm(a):
    """Integrate positive flat Cauchy energies with the bulk scalar correction."""
    result = cb.cap(a)
    r, t = result["radius"], result["centre"] - cb.M0
    np.testing.assert_allclose(
        [result["centre"] - r, result["centre"] + r], result["tips"]
    )
    assert 0 < result["tips"][0] < result["tips"][1] < 1

    def data(x):
        p = t**2 + x**2 / 3
        # Group the three spatial profiles into one entry.
        energy = np.array([1, 1, t**2 + x**2 / 9, t**2 + x**2 / 9, 0]) / 2
        sq = np.array([t**2, x**2 / 3, ((1 - p) / 2) ** 2, ((1 + p) / 2) ** 2, 1])
        return 4 * pi**2 * x**2 / r * ((r**2 - x**2) * energy + sq)

    terms = [quad(lambda x: data(x)[j], 0, r)[0] for j in range(5)]
    assert min(terms) > 0
    contrast = sum(terms[:3]) - terms[3]
    assert contrast == pytest.approx(result["static_stress"], rel=1e-12)
    assert contrast == pytest.approx(result["flat_stress"], rel=1e-12)
    assert terms[4] == pytest.approx(result["constant_control_rim"], rel=1e-12)


@pytest.mark.parametrize("x", [0.09, 0.75, 2.0])
def test_clock_transforms(x):
    def transform(fn):
        def integrand(s):
            f = 0.5 / cosh(s / 2) ** 2
            return f * fn(tanh(s / 2), f) * np.exp(1j * x * s)

        return quad(integrand, -45, 45, complex_func=True, epsabs=1e-13, epsrel=1e-13)[
            0
        ]

    base = 2 * pi * x / sinh(pi * x)
    for fn, ratio in [
        (lambda t, f: 1, 1),
        (lambda t, f: t, 1j * x),
        (lambda t, f: t * t, (1 - 2 * x * x) / 3),
        (lambda t, f: f, (1 + x * x) / 3),
    ]:
        assert transform(fn) == pytest.approx(base * ratio, abs=2e-13)


def test_count_receipt_and_lost_channels():
    receipt = json.loads(cb.OUT.read_text())
    for key, row in receipt["levels"].items():
        j = int(key)
        checks = cb.counts(j, 24)
        for name, value in checks.items():
            assert row[name] == pytest.approx(value, rel=1e-11, abs=5e-13)
        assert row["fraction_floor"] == pytest.approx(cb.floor(j))
        assert cb.floor(j) * cb.LIMIT < row["joint"] < cb.LIMIT
        assert row["binary"] < 0.92 * cb.LIMIT
    assert cb.floor(8) > 0.9961
    assert checks["clock_only"] < 0.01 * cb.LIMIT
    assert checks["constant_control"] == pytest.approx(4 * pi**2 / 3, rel=0.01)
