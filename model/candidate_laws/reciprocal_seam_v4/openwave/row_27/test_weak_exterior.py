"""Checks of the radial weak balance and the independent bearing formula."""

import json
from math import log, sqrt

import numpy as np

from . import weak_exterior as m


def test_receipt():
    report = m.read()
    assert json.loads(m.OUT.read_bytes()) == report
    assert report["interval_ratio"][0] > 1.00251 * m.UNIT
    assert report["bend_lower"] > 0.00203 * m.UNIT
    assert report["with_variation_upper"] < 0.00209 * m.UNIT
    base, flip, hidden = report["controls"]
    assert base["ratio"] == flip["ratio"] == hidden["ratio"]
    assert flip["bend"] < 0 < base["bend"]
    assert base["weighted_shift"] == hidden["weighted_shift"] == 0
    assert hidden["bend"] > report["with_variation_upper"]


def test_directional_and_bend():
    for row in m.read()["controls"]:
        a, b = row["even"], row["odd"]

        def lapse(x):
            q0 = m.S * np.sqrt(m.f(x) / m.f(1)) / x
            w = q0 / (x * np.sqrt(m.f(x)) * (1 - q0 * q0) ** 1.5)
            shift = ((x - 1) * (2 - x)) ** 3 * (a + b * (2 * x - 3)) / w
            return np.sqrt(m.f(x)) * np.exp(shift)

        def grad(x):
            return lapse(x + 1e-20j).imag / 1e-20 / lapse(x)

        def direction(x):
            u = (1 - m.f(x) - m.H / x) / x**2
            v = (2 * x * m.f(x) * grad(x) - 1 + m.f(x)) / x**2
            boosted = (25 * u + 16 * v) / 9
            return 9 * x * (boosted - u) / (32 * m.f(x))

        def bend(x):
            q = m.S * lapse(x) / (x * lapse(1))
            return q * (1 / sqrt(m.f(x)) - 1 + x * grad(x)) / (x * sqrt(1 - q**2))

        assert abs(m.integral(direction)) < 1e-12
        moment = m.integral(lambda x: m.integral(m.weight, x) * direction(x))
        assert abs(moment - a / 140) < 1e-12
        assert abs(m.integral(bend) * m.UNIT - row["bend"]) < 0.51


def test_rest_from_rulers():
    # Positive, nonzero rest contraction on another survey.
    def f(x):
        return 1 - 0.035 * x**2

    def w(x):
        q = m.S * sqrt(f(x) / f(1)) / x
        return q / (x * sqrt(f(x)) * (1 - q**2) ** 1.5)

    for tail in (False, True):

        def h(x):
            return m.integral(w, x) if tail else 1

        survey = m.integral(lambda x: h(x) * (1 / f(x) - 1) / x)
        survey += h(1) * log(f(1)) - h(2) * log(f(2))
        if tail:
            survey -= m.integral(lambda x: w(x) * log(f(x)))
        direct = m.integral(lambda x: x * h(x) * 0.105 / f(x))
        assert abs(survey - direct) < 1e-12
