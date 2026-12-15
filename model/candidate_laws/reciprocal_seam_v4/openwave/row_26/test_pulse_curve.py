"""Support, energy and error constants on the three moving-pulse caps."""

import json
from math import acosh, atanh, exp, pi, sqrt

import pytest
from scipy.integrate import quad

from . import compact_current as pulse
from . import thermal_curve as thermal


def test_common_area_input():
    raw = json.loads(pulse.OUT.read_bytes())
    for name in ("wide", "narrow"):
        row = raw[name]
        width = row["width"]
        mass, moment = pulse.energy(width)
        common = pulse.clock(0.49, width)
        assert common == pytest.approx(pi * (0.49 * mass - moment / 0.49))
        assert common < 0.49 * 16 * pi**2 / (105 * width) < 118
        assert thermal.size_bound(118, 25**-3) < 0.378
        for a, y in zip((0.25, 0.375, 0.5), row["caps"]["slopes"], strict=True):
            q = sqrt(1 - a * a)
            d, r = 0.5 / q - 0.5, 0.5 * a / q
            assert d + r < 0.367 and r - d - width > 0.100
            assert r < 0.39 and d + 0.39 < 0.49
            assert max(4 * 0.39, 2 * 0.39 * r**2 / (0.39**2 - r**2)) / (3 * r) < 4.03
            assert pulse.clock(r, width, d) == pytest.approx(y)
            assert pi * (r * mass - (moment + mass * d * d) / r) == pytest.approx(y)
            assert a * y / (2 * pi) == pytest.approx(
                0.5 * mass - q * (0.5 * mass + moment)
            )


def test_annular_windows():
    # Original chart bounds and clearance of both endpoints of the pulse primitive.
    for r, last in ((0.40, 0.20), (0.50, 0.13)):
        assert 0.5 * exp(last + atanh(r)) < 0.99
        assert 0.5 * exp(-0.20 - atanh(r)) > 0.01
        assert 0.5 * exp(last - atanh(0.25)) < 0.5 - 0.0125
        assert 0.5 * exp(-0.20 + atanh(0.25)) > 0.5 + 0.0125
    assert 0.5 * exp(0.20 + atanh(0.5)) > 1
    x, y = atanh(0.25), atanh(0.50)
    b2 = 0.25 * 0.25**2 / (1 - 0.25**2)
    dt = acosh(1 / sqrt(0.75 * (1 + b2))) - acosh(1 / sqrt(0.9375 * (1 + b2)))
    numerical = quad(
        lambda a: 1 / (1 - a * a) / sqrt(1 - b2 * (1 - a * a) / a**2), 0.25, 0.50
    )[0]
    assert dt == pytest.approx(numerical)
    assert y - x < dt < 0.313 and -0.19 + dt < 0.13
