"""Check the one-bit profile against separate clocks and conformal alternatives."""

import json
from math import exp

import numpy as np

from ...runner import check
from . import gate_ratio as g

s = g.s


def test_profile_from_two_records_and_local_gain_independence():
    data = g.report()
    check(data, json.loads(g.OUT.read_text()))
    signals = s.profiles(lambda x: 1, lambda x: s.C(s.W) - s.C(x))
    for r in np.linspace(s.U, s.V, 19):
        e, b = signals(r)
        assert abs(g.clock(r) - (e + 2 * b)) < 3e-14
        assert abs(g.xgoal(r) - r * e / (2 * s.h(r))) < 2e-15
        # A nonlinear drift of the local clock unit between preparations.
        for t in (-0.01, 0.01):
            k = exp(4 * t + t * t)
            rate = exp(e * t) / k**2
            interval = k * exp(b * t)
            assert abs(np.log(rate * interval**2) / t - g.clock(r)) < 1e-13
    assert g.clock(g.U) < -6.84 and g.clock(g.V) > 2.47


def test_conformal_alternative_needs_one_more_record():
    c, k, force = g.blind()

    def shift(r):
        return -k(r) / r

    def excess(r):
        return r - c

    assert abs(g.area(lambda r: g.raised(r) * excess(r), g.U, g.V)) < 1e-14
    records = s.profiles(excess, shift)
    assert k(g.U) > 0.036
    for r in np.linspace(g.U, g.V, 9):
        e, b = records(r)
        assert abs(e + 2 * b) < 2e-14
        t = 0.00001
        a = (shift(r + t) - shift(r - t)) / (2 * t)
        independent = r * r * (s.h(r) * a + 2 * excess(r) / s.h(r))
        assert abs(independent - force(r)) < 2e-9
    assert force(g.U) > 0.13 and force(g.V) < -0.07
    # Explicit failure if the optical test itself is removed.
    # Zero spatial change, lapse supported on the outer half.
    x = (g.W + g.V) / 2
    e, b = s.profiles(lambda _: 0, lambda y: max(0, y - g.W) ** 3)(x)
    assert e + 2 * b > 1e-4 and 3 * x * x * s.h(x) * (x - g.W) ** 2 > 0.001


def test_weighted_gap_and_finite_resolution():
    u, w, v = g.U, g.W, g.V
    assert abs(g.Q - (1 / s.q(v) - 1 / s.q(u))) < 2e-15
    assert abs(g.P - ((w / s.q(w) - s.q(w) / w) - (u / s.q(u) - s.q(u) / u))) < 2e-15
    a, b = (u + w) / 2, (w + v) / 2
    assert min(g.gap(a), g.gap(b)) > 0.349
    for i in range(1, 9):

        def m(x, i=i):
            return ((x - u) / (v - u)) ** i

        def derivative(x, i=i):
            return i * ((x - u) / (v - u)) ** (i - 1) / (v - u)

        delta = (
            g.area(lambda r: g.raised(r) * m(r), u, v) / g.Q
            - g.area(lambda r: g.p(r) * m(r), u, w) / g.P
        )
        assert delta > 0
        assert abs(delta - g.area(lambda r: g.gap(r) * derivative(r), u, v)) < 1e-13
        assert m(b) - m(a) < delta / 0.349
    # The profile error contributes with the factor 1/2, since the observable is 2U.
    assert g.report()["max_log_clock_error_multiplier"] < 0.138
