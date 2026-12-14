"""A sector-independent variance bound and a direct stationary check."""

from fractions import Fraction as F
import json

import numpy as np
from scipy.special import ndtr

from . import fixed_region as c


def test_conservative_bounds():
    # d=(1-delta/sqrt(delta²+4g²))/2, delta=9/108, g=pi/4.
    lo, hi = F("0.4735"), F("0.4736")
    for pi in (F("3.1415"), F("3.1416")):
        assert (1 - 2 * hi) ** 2 < 1 / (1 + 36 * pi**2) < (1 - 2 * lo) ** 2
        assert 2 * pi < F("2.51") ** 2
    x = F("0.136")
    assert x * x < 1 / F(54)
    assert 1 - (1 - lo) ** 2 * x * x / 2 > F(".996")
    m = lo * (1 - hi)
    gap = m * (1 - 2 * hi) * x**3 * F(".996") / (3 * F("2.51"))
    assert gap > F(".00000437")
    assert 2 * m * (x * F(".996") / F("2.51")) ** 2 > F(".00145")
    assert gap**2 / 2 > F("9.5e-12")


def test_replay():
    actual = c.read()
    saved = json.loads(c.OUT.read_bytes())
    assert actual["source"] == saved["source"]

    def compare(a, b):
        if isinstance(a, dict):
            assert a.keys() == b.keys()
            for k in a:
                compare(a[k], b[k])
        elif isinstance(a, list) and isinstance(a[0], dict):
            for x, y in zip(a, b, strict=True):
                compare(x, y)
        else:
            np.testing.assert_allclose(a, b, atol=2e-12, rtol=0)

    assert actual["columns"] == saved["columns"]
    for k in actual.keys() - {"source", "columns"}:
        compare(actual[k], saved[k])
    low, high = actual["arms"]
    np.testing.assert_allclose(
        actual["balanced"]["sign"], [0.5, 0.5], rtol=0, atol=1e-14
    )
    assert abs(low["slope"] - high["slope"]) < 1e-14
    assert (
        0.00145
        < low["entropy_gain_lower_flux"]
        < low["entropy_gain_upper"]
        < low["slope"]
    )
    assert low["sign"][1] - high["sign"][1] > 6.39e-6
    # Independent sign via raw shear of a unit jump, no mode displacements.
    x = 1 / (6 * np.sqrt(saved["calibration"]["y"]))
    p = 0.5 * (1 - 1 / np.sqrt(1 + 36 * np.pi**2))
    assert abs((1 - p) * ndtr(p * x) + p * ndtr(-(1 - p) * x) - low["sign"][1]) < 1e-14
    # Forgetting the tip, parity reverses the full displacement law.
    np.testing.assert_allclose(np.add(low["sign"], high["sign"]), 1, atol=1e-14, rtol=0)
    np.testing.assert_allclose(
        low["excess_covariance"], high["excess_covariance"], atol=1e-14, rtol=0
    )
