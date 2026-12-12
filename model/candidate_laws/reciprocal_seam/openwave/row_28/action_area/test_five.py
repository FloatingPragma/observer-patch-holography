from fractions import Fraction as F
from math import comb

import pytest
from . import five


def test_outer_bound_and_omissions():
    result = five.check()
    assert F(result["upper"]) < F(1381, 1000)
    assert min(result["controls_above"].values()) >= 6


def test_power_basis_and_wrong_offset():
    p = five.polynomial()
    for x in [F(1, 2), F(7, 8), F(15, 16), F(1)]:
        # Independent Chebyshev polynomials of the first kind
        # with 2 T_j = p_j + p_{j−1}.
        a, b, t = 1, x, 1
        terms = {0: t}
        for j in range(1, 21):
            t = 2 * b - t
            terms[j] = t
            a, b = b, 2 * x * b - a
        signed = sum(
            v * terms[j] for v, j in zip(five.WEIGHTS, five.TIMES, strict=True)
        )
        expected = (five.INTERCEPT + 18 * (1 - x) * signed) - five.DEN * (
            1 - x
        ) ** 3 * (69 * comb(68, 4) * x**64 - 37 * comb(36, 4) * x**32) / 8
        assert sum(c * x**j for j, c in enumerate(p)) == expected
    with pytest.raises(AssertionError):
        five.certify(five.polynomial(intercept=five.INTERCEPT - 10000))
