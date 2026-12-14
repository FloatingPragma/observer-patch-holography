"""Independent arithmetic for the two-arm blank comparison and the padded record."""

from fractions import Fraction as F
import json
from math import factorial, log, pi

import numpy as np
import pytest

from . import blank_gain as m
from .history_check import compare


def lower_exp(x):
    assert x > 0
    return sum(x**k / factorial(k) for k in range(40))


def test_enclosure_and_replay():
    data = json.loads(m.OUT.read_bytes())
    compare(
        m.read(),
        data,
        (
            "loss",
            "rise",
            "contrast",
            "blank_contrast_floor",
            "blank_ratio_floor",
            "KL_ceiling",
            "log_range",
            "speed_ceiling",
            "chance_20_bits",
            "supplied_nats_per_odd",
        ),
    )
    assert data["trace2"] == 8200800
    ref = m.c.prepare()[0]
    eigenvalues = np.linalg.eigvalsh(243 * ref)
    assert 354 < 640 * eigenvalues[0] < 355
    assert 1157 < 640 * eigenvalues[-1] < 1158
    for x in (0, -1):
        # Positive diagonal entries but rank defect or negative determinant.
        with pytest.raises(AssertionError):
            m.positive(np.array([[2, 2], [2, 2 + x]], dtype=object))


def test_ratio_with_errors():
    # arctan alternating series in Machin's formula.
    def series(n, k):
        return sum(F((-1) ** j, (2 * j + 1) * n ** (2 * j + 1)) for j in range(k))

    pi_lo = 16 * series(5, 8) - 4 * series(239, 3)
    assert F("3.14159265") < pi_lo
    coefficient = F(17, 12) * pi_lo**2
    low = json.loads(m.low_inner.OUT.read_bytes())
    inner = F(
        low["trials"]["low"]["odds"][0][1] + low["ideal_error_units"], low["unit"]
    )
    ratio = F(1158, 354)
    assert lower_exp(F("1.185153")) > ratio
    contrast = coefficient * (F(2, 3) - inner)
    assert contrast > F("7.979551")
    assert contrast - F("1.185153") > F("6.79439")
    # Also allow .00001 on each inner probability and .0001 on each slope.
    slack = coefficient * F(2, 100000) + F(2, 10000)
    assert lower_exp(contrast - slack) > 892 * ratio
    chi = F(8200800, 243 * 640**2)
    correction = chi * (F(1, 2) + F(640 - 354, 6 * 354))
    assert correction < F(".052291")
    assert lower_exp(F(".592172")) > F(640, 354)
    assert (F(".592172") + correction) / (coefficient / 3) < F(".13828")
    assert lower_exp(F(".592982")) > F(1158, 640)
    assert coefficient * (F(1, 3) - inner) - F(".592982") > F("2.72592")


def test_padded_control():
    data = json.loads(m.OUT.read_bytes())
    coin = data["synthetic"]
    chance = coin["chance_20_bits"] / data["unit"]
    assert 0.17167 < chance < 0.17168
    assert data["proper_speed"] is None
    low = json.loads(m.low_inner.OUT.read_bytes())
    for target in [low["trials"]["low"]["odds"][0][1] / low["unit"], 2 / 3]:
        delta = target - 1 / 3
        derivative = 0
        for n, weight in [(19, 1 - chance), (20, chance)]:
            odd = 1 / (3 * 2**n)
            assert abs(odd - coin["blank_odd_word"][n - 19] / data["unit"]) < 6e-11
            assert 2**n * odd + 2 / 3 == 1
            derivative -= weight * (
                (-delta) * log(2 / 3) + 2**n * (delta / 2**n) * log(odd)
            )
        assert abs(derivative - (17 * pi * pi / 12) * delta) < 2e-11
        assert abs(derivative - delta * log(2)) > 3
