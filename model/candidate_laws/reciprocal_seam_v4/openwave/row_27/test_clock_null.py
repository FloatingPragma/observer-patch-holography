"""Independent null reconstruction and lapse controls with exact zero moments."""

from fractions import Fraction
import json
from math import asin, exp, pi, sqrt

import numpy as np
from scipy.integrate import quad

from . import clock_null as c
from ..row_26.history_check import compare

DATA = json.loads(c.OUT.read_bytes())


def test_region_and_wall():
    compare(c.read(), DATA, ("per_setting", "annular_null", "bend", "echo", "pressure"))
    # The null coefficient is measured only at the two ends, even though the
    # regional estimators each use every ticket in the corresponding aperture.
    t = c.stress.r.TICKETS
    np.testing.assert_array_equal((c.DIFF * c.RADII) @ t, [90, 0, 0, 0, 90])
    weighted = [c.stress.tickets(v) for v in c.stress.SPEED]
    null = (weighted[1] / 2 + weighted[2] / 2 - weighted[0]) * 16 / 9
    # At A origin, the waiting end also uses the pre-rotated pair.
    np.testing.assert_allclose(
        (c.DIFF * c.RADII) @ null, [180, 0, 0, 0, 0, 0, 180, 180]
    )
    raw = json.loads(c.cc.regional.OUT.read_bytes())

    def odd(key):
        return sum(raw["cases"][key]["channels"][0][-3:]) / raw["scale"]

    p = odd("reference")
    for name, trial in DATA["measured"].items():
        predicted = 540 * c.cc.gap(p) * (odd(name) - p) / 190
        assert abs(predicted - trial["annular_null"] / c.UNIT) < 1e-8
    assert DATA["measured"]["matched"]["annular_null"] < 0
    assert DATA["measured"]["uniform"]["annular_null"] > 0
    assert DATA["measured_lapse"] is DATA["measured_bend"] is None


def test_geometry_controls():
    for r, want in enumerate([18, 180, 570], 1):
        assert abs(c.integral(lambda x: x**2 * c.h(x), r) - want) < 1e-9
    x = np.linspace(0, 3, 301)
    assert np.min(np.diff([t * c.h(t) for t in x])) > -1e-10

    # Both hidden differences integrate against an even density on [-1,1].
    # For a cubic odd perturbation only the first moment remains to check.
    def moment(k):
        return sum(Fraction(2 * a, k + 2 * j + 1) for j, a in enumerate((1, -3, 3, -1)))

    assert moment(4) / moment(2) == Fraction(3, 11)
    assert 2000 * Fraction(9, 8) * moment(2) == Fraction(1600, 7)
    syn = DATA["synthetic"]
    assert syn["base"]["pressure"] == syn["blind"]["pressure"]
    assert syn["old"]["annular_null"] < 0 < syn["blind"]["annular_null"]
    assert syn["base"]["echo"] == syn["blind"]["echo"] == syn["old"]["echo"]
    assert syn["base"]["bend"] > 0 > syn["blind"]["bend"]
    assert syn["blind"]["interior_clock"] / c.UNIT > 767


def test_direct_propagation():
    # Compare finite null trajectories, with unit endpoint lapse and
    # positive spatial element, before taking central differences.
    def flight(e):
        def kernel(x):
            u = 2 * x - 3
            n = 160000 * u * (1 - u * u) ** 3 * (u * u - 3 / 11)
            q = exp(e * n) / (2 * x)
            return (1 + e * c.h(x)) * q / (x * sqrt(1 - q * q))

        return quad(kernel, 1, 2, epsabs=1e-14, epsrel=1e-13)[0] + asin(0.25) - pi / 6

    e = 2e-8

    def diff(d):
        return (flight(d) - flight(-d)) / (2 * d)

    slope = (4 * diff(e / 2) - diff(e)) / 3
    assert abs(slope - DATA["synthetic"]["blind"]["bend"] / c.UNIT) < 1e-6
