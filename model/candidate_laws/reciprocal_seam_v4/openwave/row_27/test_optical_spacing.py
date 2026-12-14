"""Clock scaling, rim changes and independent phase and metric controls."""

import json
from math import exp, log, pi

import numpy as np
from scipy.integrate import quad

from ..row_26.history_check import compare
from . import optical_spacing as s

DATA = json.loads(s.OUT.read_bytes())


def test_slopes_and_replay():
    compare(s.read(), DATA)
    target = 8 * log(5 / 3)
    h = 0.0005
    for name, row in DATA["synthetic_slopes"].items():
        expected = row["from_nested"]
        assert abs(expected - row["from_radial"]) < 1e-12
        if name != "hidden":
            assert abs(expected - target / (1 if name == "equal" else 2)) < 1e-12
        else:
            assert abs(expected - target) > 0.08
        for move, drift in [
            ((0, 0), (0, 0)),
            ((0.21, 0), (0, -0.31)),
            ((0, -0.15), (0.17, 0)),
            (s.MOVE, s.DRIFT),
        ]:
            y = [
                s.observable(s.spacings(j * h, name, move, drift))
                for j in [-2, -1, 1, 2]
            ]
            actual = np.dot([1, -8, 8, -1], y) / (12 * h)
            assert abs(actual - expected) < 1e-9
    pairs = DATA["synthetic_pairs"]
    assert abs(pairs["flat"]["W"]) < 1e-14
    assert abs(pairs["fixed"]["W"] - pairs["changed_clocks"]["W"]) < 1e-14
    assert abs(pairs["fixed"]["W"] - pairs["moved"]["W"]) > 1e-5


def test_adjacent_mode_counts_and_service_delay():
    # Constant phase offsets cancel between adjacent longitudinal modes.
    # Times below are in local clock units, angular phases in radians.
    def lines(time, phase):
        return np.array([(2 * pi * j - phase) / (2 * pi * time) for j in (17, 18)])

    for delay in (0, 0.03):
        pairs = []
        for x, rate in [(1.5, 0.74), (2.5, 1.21)]:
            radial = lines((2 + delay) * rate, -0.21)
            ring = lines(2 * pi * x * rate, 0.13)
            pairs.append([radial[1] - radial[0], ring[1] - ring[0]])
        assert abs(s.observable(pairs) - delay / (2 + delay)) < 2e-14
    # A constant round-trip service delay can change W even at flat geometry.
    assert s.observable(pairs) > 0.014


def test_nonuniform_lapse_invisible_to_both_ratios():
    # A curved proper slice with rho=x/N as exact optical distance.
    # Place the rims at the same optical coordinates as the flat control.
    # Work directly in optical radius y, x=y exp(t y^2), N=exp(t y^2).
    from scipy.optimize import brentq

    t = 0.02

    def radius(y):
        return y * exp(t * y * y)

    def kernel(x):
        y = brentq(lambda a: radius(a) - x, 0, 4, xtol=1e-14)
        return exp(-t * y * y) / (1 + 2 * t * y * y)

    a, b = s.INNER, s.OUTER
    d = quad(kernel, radius(a), radius(b))[0]
    assert abs(d - (b - a)) < 1e-13 and radius(b) / radius(a) > b / a
    for y, flat in zip((a, b), s.spacings(0, "flat"), strict=True):
        ratio = pi * radius(y) / (d * exp(t * y * y))
        assert abs(ratio - flat[0] / flat[1]) < 1e-12
    assert exp(t * (b * b - a * a)) > 1.08
