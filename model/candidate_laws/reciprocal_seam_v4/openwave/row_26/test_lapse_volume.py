"""Check the new pressure inequality, two controls and held exterior predictions."""

import json
from math import exp, log, sqrt
from scipy.integrate import quad
from . import lapse_volume as v
from ...runner import check


def test_record():
    d = v.run()
    check(d, json.loads(v.OUT.read_bytes()))
    row = d["if_long_contrast_gives_area"]
    assert row["compactness_lower_if_null_convergence"] > 0.3275
    assert row["rim_ratio_min_if_nonnegative_radial_contraction"] > 1.128
    assert row["required_negative_radial_integral"] > 0.1128
    assert row["outer_over_centre_min_if_vacuum"] > 1.12
    assert d["measured_compactness"] is None


def test_minimum_and_control():
    for i in [1, 1.001, 1.12, 1.2289, 2.0, 3.0]:
        c = i + sqrt(i * i - 1)
        cut = c ** (-1 / 3)

        def f(x):
            return max(1.0, c * x**3)

        assert abs(quad(lambda x: 3 * x * x * f(x), 0, 1, points=[cut])[0] - i) < 1e-12
        assert (
            abs(quad(lambda x: (f(x) ** 2 - 1) / (2 * x), cut, 1)[0] - v.cost(i))
            < 1e-12
        )
        d = 5 * (i - 1) / 3
        assert d / 2 + d * d / 8 + 1e-12 >= v.cost(i)


def test_same_ball_and_clock_different_exteriors():
    d = v.run()["controls"]
    i = d["volume_ratio"]
    b = d["radial_scale"]
    c = d["log_ratio"]
    k = d["clock_power"]
    h = d["null_convergent_h"]
    assert 1 < exp(c) < 129 / 128
    assert abs(k * c - h / (2 * (1 - h))) < 1e-12
    assert abs(d["outer_over_rim"][0] ** 2 - (1 - h / 2) / (1 - h)) < 1e-12
    # Match at R, with both radial proper derivatives continuous.
    for u in [
        lambda x: 1 + b * x * x,
        lambda x: 1 + 105 * (i - 1) * x * x * (1 - x * x) ** 2 / 8,
    ]:
        assert abs(quad(lambda x: 3 * x * x * u(x), 0, 1)[0] - i) < 1e-12
    assert h >= v.predictions(i, exp(c))["compactness_lower_if_null_convergence"] > 0
    # At x=1/2, N/y in the second control exceeds its rim value.
    assert exp(c * (0.5 - 0.5**4)) * u(0.5) > exp(c)

    # Directly integrate the predicted outward ray in the first.
    def sine(x):
        return 0.5 * sqrt((1 - h / x) / (1 - h)) / x

    def integrand(x):
        s = sine(x)
        return s / (x * sqrt(1 - s * s)) * (1 / sqrt(1 - h / x) - 1 + h / (2 * (x - h)))

    assert (
        quad(integrand, 1, 2)[0] > v.predictions(i, exp(c))["direct_bend_min_radians"]
    )
    assert log(exp(c)) < v.cost(i)
