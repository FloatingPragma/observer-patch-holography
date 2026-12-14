"""Independent survey, optical and release controls on smooth profiles."""

import json
from math import asin, exp, log, sqrt

from scipy.integrate import quad

from . import one_echo as e


def test_receipt_and_no_supplied_readings():
    d = e.run()
    assert d == json.loads(e.OUT.read_bytes())
    assert all(v is None for k, v in d.items() if k.startswith("measured_"))


def test_linear_profiles():
    d = e.run()
    b = d["if_both_pass"]
    for u in [*d["conditional_u"], 0.01]:
        f1 = 1 - 2 * u
        t0 = 0.75 + 2 * u * log((1.75 - 2 * u) / f1)
        for c, k in [(0, 0), (1e-6, 2e-6), (0.001, 0), (0, 0.001)]:

            def f(x):
                return 1 - 2 * (u + c * (x - 1)) / x

            def n(x):
                return sqrt(f(x) / f1) * exp(k * (x - 1))

            def j(x):
                return (u - c) / x**2 + k * f(x)

            def q(x):
                return n(x) / (2 * x)

            def phi(x):
                return q(x) / (x * sqrt(f(x) * (1 - q(x) ** 2)))

            excess = quad(lambda x: 1 / sqrt(f(x)) - 1 / sqrt(1 - 2 * u / x), 1, 2)[0]
            t = quad(lambda x: 1 / (sqrt(f(x) * f1) * n(x)), 1, 1.75)[0]
            if c == 0.001:
                assert excess > 1e-6
                continue
            if k == 0.001:
                assert excess == 0 and t < t0 - 1e-6
                continue
            assert excess < 1e-6 and t > t0 - 1e-6
            if c == k == 0:
                assert abs(t - t0) < 1e-14
            assert n(1.5) > b["min_clock_ratio"]
            bend = quad(phi, 1, 1.5)[0] + asin(q(1.5)) - asin(0.5)
            assert bend > b["min_bend_radians"]
            for lo, hi in [(1, 1.2), (1.2, 1.5)]:
                value = quad(j, lo, hi)[0]
                assert abs(value - u / 6) < b["max_release_integral_error"]
                assert value > b["min_each_release_integral"]


def test_a_thin_layer_can_reverse_one_release():
    u = 0.01
    dm = 5e-7
    width = 1e-5
    # Smoothstep from 0 to 1 on [0,1], constant outside. D=0.
    # Uniform derivative bounds in m for both surveys.
    floor = 1 - 2 * (u + dm)
    assert dm * log(2) / floor**1.5 < 1e-6
    assert 2 * dm * log(1.75) / floor**2 < 1e-6
    x = 1.25
    m = u + dm / 2
    slope = dm * 1.875 / width
    assert m / x**2 - slope / x < -0.06
