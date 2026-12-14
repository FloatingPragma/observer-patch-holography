"""Independent colour launches and rational checks of the phase bound."""

from fractions import Fraction as F
import json
from math import sqrt

import numpy as np

from . import mask_cost as m
from .test_contact_clock import DIGITS, native


def test_native_both_stops_and_extra_launch():
    report = json.loads(m.OUT.read_bytes())
    assert report == m.run()
    a, b = native()
    labels = sum(
        (1 << (4 - j)) * (row[:, None] == row[None, :]) for j, row in enumerate(DIGITS)
    )
    hist = np.asarray(report["mask_weights_3888"]) / 3888
    for i, g in enumerate((a, b @ a)):
        actual = np.bincount(labels.ravel(), weights=abs(g.ravel()) ** 2 / 243)
        np.testing.assert_allclose(hist[:, i], actual, atol=1e-14, rtol=0)
    assert np.allclose(np.sqrt(hist.prod(axis=1)).sum(), 16 / 27 + 1 / (9 * sqrt(2)))
    for j, g in enumerate((a, b)):
        different = DIGITS[j::2][:2] != DIGITS[j + 1 :: 2][:2]
        expected = 0.5 ** different.sum(axis=0)
        np.testing.assert_allclose(abs(g.diagonal()) ** 2, expected, atol=1e-14, rtol=0)
        assert (
            abs(g.diagonal()).mean()
            < report["separate_origins"]["trace_upper"][j] / m.UNIT
        )
        assert abs(g.trace()) / 243 < report["native"]["trace_upper"][j] / m.UNIT
    for key, cost, ceiling in [
        ("native", 26136, 2111),
        ("tv_001", 25111, 2197),
        ("separate_origins", 27883, 1979),
    ]:
        assert report[key]["action_lower"] > 100000 * cost
        assert report[key]["length_upper"] < 100000 * ceiling


def test_constants():
    def atan(x, n):
        return sum((-1) ** i * x ** (2 * i + 1) / (2 * i + 1) for i in range(n))

    def value(n, k):
        return 16 * atan(F(1, 5), n) - 4 * atan(F(1, 239), k)

    lo = value(14, 15)
    hi = value(15, 14)
    assert lo > F(3141592653, 10**9)
    t = lo - 2 * atan(F(3, 10), 15)
    u = hi - 2 * atan(F(3, 10), 14)
    a = (60 + 91 * t) / 200
    b = 3 * t / 10 - 1
    assert 2 < t < u < 3 and b < 0 and 91 * a + 60 * b > 0
    assert a > F(146419897, 10**8)
    assert ((60 + 91 * u) / 200) ** 2 + b * b < F(148252713, 10**8) ** 2
    x = F(1, 3)
    assert 2 * (
        sum(x ** (2 * k + 1) / (2 * k + 1) for k in range(12)) + x**25 / (1 - x * x)
    ) < F(693147181, 10**9)


def test_same_final_record_can_hide_signed_cancellation():
    a, _ = native()
    np.testing.assert_allclose(a.conj().T @ a, np.eye(243), rtol=0, atol=1e-14)
    # Idle and A followed by its inverse both end with every match.
    # Each segment of a positive implementation of the latter costs action.
    assert m.limit(F(2, 3), F(2, 3))["action_lower"] > m.UNIT // 4
    # Implementing the inverse with a signed generator instead cancels each price.
    # Factor out the common electric scalar. All other scalar phases are immaterial.
    idx = np.arange(243).reshape((3,) * 5)
    eye = np.eye(243)
    signs = [(eye - eye[idx.swapaxes(j, j + 1).ravel()]) / 2 for j in (0, 2)]
    gen = sum(signs)
    g = (eye - (1 + 1j) * signs[0]) @ (eye - (1 + 1j) * signs[1])
    np.testing.assert_allclose(g * a[0, 0], a, atol=1e-14, rtol=0)
    np.testing.assert_allclose(gen + g.conj().T @ (-gen) @ g, 0, atol=1e-14, rtol=0)
