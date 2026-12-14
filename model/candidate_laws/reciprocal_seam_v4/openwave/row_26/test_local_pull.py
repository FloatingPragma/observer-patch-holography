"""A nonvacuum example and two ways to defeat a weakened test."""

import json
from math import asin, exp, sqrt

from scipy.integrate import quad

from . import local_pull as p


def test_saved_and_exact():
    d = p.run()
    assert d == json.loads(p.OUT.read_bytes())
    assert all(v is None for k, v in d.items() if k.startswith("measured_"))
    exact = p.estimates(*[p.F(str(x)) for x in d["conditional_u"]], 0)
    assert exact["max_scaled_error"] == 0


def test_continuous_stress():
    d = p.run()
    b = d["if_annular_bounds_hold"]
    for u in [*d["conditional_u"], 0.01]:
        for c in [0, 1e-6]:
            # Exterior m=u+c(x-1), radial component p=0, tangential
            # t=xs(log N)'/2 from the angular equation.
            def m(x):
                return u + c * (x - 1)

            def f(x):
                return 1 - 2 * m(x) / x

            def rate(x):
                return m(x) / (x * x * f(x))

            def n(x):
                return exp(quad(rate, 1, x)[0])

            def q(x):
                return n(x) / (2 * x)

            def phi(x):
                return q(x) / (x * sqrt(f(x) * (1 - q(x) ** 2)))

            length = quad(lambda x: 1 / sqrt(f(x)) - 1 / sqrt(1 - 2 * u / x), 1, 2)[0]
            assert 0 <= length < 1e-6
            assert (u + c) / (2 * f(1)) < 1
            assert b["min_clock_ratio"] < n(1.5) < b["max_clock_ratio"]
            bend = quad(phi, 1, 1.5)[0] + asin(q(1.5)) - asin(0.5)
            assert bend > b["min_bend_radians"]
            for i in range(51):
                x = 1 + i / 100
                assert abs(x * x * f(x) * rate(x) - u) < b["max_scaled_error"]


def test_angular_condition_and_survey_matter():
    # Thin layer of one_echo. D=0 gives H=-m' and 2xt=-m''.
    # Total variation of m' on the layer is twice the peak.
    dm = 5e-7
    assert 1.875 * dm / 1e-5 > 8e-6
    # Conversely take m=u x, N=1. p=-s, t=0 and every release is at rest.
    # The length is too large even at the smallest conditional u.
    c = 0.0002
    assert c * 0.75 * 0.0171 / (2 * 0.96) < 8e-6
    assert c * quad(lambda x: (x - 1) / x, 1, 2)[0] > 0.000061
    assert c * 0.5 > p.run()["if_annular_bounds_hold"]["max_scaled_error"]
    u = 0.00657738
    assert (
        quad(lambda x: 1 / sqrt(1 - 2 * u) - 1 / sqrt(1 - 2 * u / x), 1, 2)[0] > 0.002
    )
