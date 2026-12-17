"""Exact coefficient check independent of the colour path propagation."""

from itertools import product
from math import comb

import pytest

from . import rail_lag as r
from .test_motion import same, saved


def test_receipt():
    same(r.make(), saved("rail_lag"))


def test_independent_binomial_coefficients():
    trial = saved("rail_lag")
    for n in range(2, 771):
        j = n // 2
        c = comb(2 * j, j) / 4**j
        A = (1 - 1j) * c / 2
        B = -(1 + 1j) * c / (2 * (n + 1 if n % 2 else n - 1))
        assert r.lag(A, B) == n
        assert abs(B) >= trial["second_magnitude_lower"] - 1e-15
        for x, y in product((-1, 1), repeat=2):
            assert r.lag(A + x * 4e-9, B + y * 5.65e-9j) == n


def test_chord_comparison_from_products():
    cases = saved("rail_lag")["equal_steps"]
    for k, b in cases.items():

        def magnitude(m):
            j = m // 2
            return (comb(2 * j, j) / 4**j) ** 2 / (2 * (m + 1 if m % 2 else m - 1))

        n = int(k)
        assert b["ratio"] == pytest.approx(magnitude(n) / magnitude(2 * n), abs=1e-10)
        assert b["prediction"] == pytest.approx(
            1 + (magnitude(n) / magnitude(3 * n)) ** 0.5, abs=1e-10
        )
    assert abs(cases["3"]["ratio_excess"]) > 0.17
    assert abs(cases["256"]["ratio_excess"]) < 0.0005


def test_incompatible_inputs():
    for a, b in [(1, 0), (1, 1), (2j, 1), (-1j, 1), ((1 - 1j) / 2, (1 - 3j) / 4)]:
        with pytest.raises(ValueError):
            r.lag(a, b)
