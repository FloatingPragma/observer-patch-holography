"""Independent frequencies, meter conversions and controls on the screened pairs."""

import json
from math import asin, cos, hypot, pi, sin, sqrt

import numpy as np

from . import screening as s


SAVED = json.loads(s.OUT.read_bytes())


def arm(name, launch):
    return np.array(SAVED[name][launch]) / SAVED["unit"]


def test_contacts_and_replay():
    assert s.run() == SAVED
    assert SAVED["centres"] == [1553752916, 1553752924]
    assert SAVED["uppers"] == [1553752664, 1553752968]
    assert SAVED["contacts"] == [
        [1553752919, 1553752917],
        [1553752948, 1553752936],
        [1553753048, 1553753051],
        [1553752913, 1553753042],
        [1553752918, 1553753049],
        [1553752927, 1553752926],
    ]
    assert SAVED["parent_prices"] == ["1/6", "1/3"]


def test_exchange_and_work_on_each_arm():
    g, chi = pi / 4, 1 / 108
    assert s.d.WORK_PER_PHASE == 6
    w = hypot(g, chi / 2)
    low, high = arm("each", "low"), arm("each", "high")
    for n in (0, 1, 2):
        p = (g / w * sin(n * w)) ** 2
        for actual, sign in ((low[n], -1), (high[n], 1)):
            r = p if sign < 0 else 1 - p
            assert (
                np.max(abs(actual - [r, r, 0.5 + sign * chi * p / (2 * g)])) < 5.1e-13
            )
        _, square, odd = high[n] - low[n]
        energy = 6 * (chi * square + 2 * g * odd)
        assert abs(3 * energy - 1 / 6) < 3e-11
        assert abs(6 * energy - 1 / 3) < 6e-11
    assert 7.45e-6 < high[1, 1] - low[1, 1] < 7.46e-6
    assert high[2, 1] - low[2, 1] < -0.99993


def test_count_two_prediction_and_sign_blind_occupancies():
    low, high = arm("each", "low"), arm("each", "high")
    neutral = arm("first_neutral", "low")
    g = asin(sqrt(neutral[1, 0]))
    p1 = low[1, 0]
    chi = g * (high[1, 2] - low[1, 2]) / p1
    assert abs(chi - 1 / 108) < 2e-12
    p2 = 4 * p1 * cos(hypot(g, chi / 2)) ** 2
    assert abs(p2 - low[2, 0]) < 2e-12
    assert abs(high[2, 2] - low[2, 2] - chi * p2 / g) < 4e-12
    assert neutral[2].tolist() == [1, 0, 0.5]
    for label, standard in (("low", low), ("high", high)):
        shifted = arm("first_shifted", label)
        np.testing.assert_array_equal(standard[:, 0], shifted[:, 0])
        np.testing.assert_allclose(
            standard[:, 1:] + shifted[:, 1:], 1, rtol=0, atol=1e-12
        )
