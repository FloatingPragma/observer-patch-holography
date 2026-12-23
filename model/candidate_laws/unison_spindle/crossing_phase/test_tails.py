"""Check both sides of the follow-up with fixed rational bounds."""

from fractions import Fraction
from math import comb

from . import tails
from .test_receipts import receipt


def test_counted_tail():
    for k in range(1, 11):
        answer = sum(comb(10, j) * 2**j * 3 ** (10 - j) for j in range(k, 11))
        assert tails.upper_tail(10, k, Fraction(2, 5)) == Fraction(answer, 5**10)


def test_second_analysis():
    data = receipt("single.json")
    assert data["epsilon"] <= 234e-9
    half, end, shortfall = tails.check(data["runs"], data["plus"])
    assert half < Fraction(615, 10**6)
    assert end < Fraction(1, 1000)
    assert Fraction(5, 1000) < shortfall < Fraction(53, 10000)
