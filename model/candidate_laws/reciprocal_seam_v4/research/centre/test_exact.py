from fractions import Fraction as F

from . import flight
from .exact import trajectory


def test_first_offer():
    exact = list(trajectory())
    comparison = flight.first_offer(flight.apparatus(), 9)
    assert len(comparison) == 17
    for row, observed in zip(exact[:17], comparison, strict=True):
        for k, y in observed.items():
            assert abs(row[k] - F(str(y))) < F(6, 10**13)
    assert all(r["odd"] == r["odd_same_budget"] == 1 for r in exact[:8])
    assert exact[8]["blocked"] == 1 - exact[8]["odd"] == F(1, 2**24)
    for r in exact:
        assert r["odd"] - r["odd_same_budget"] == r["blocked"] / 2
    assert exact[16]["odd"] > F("0.99515")
    assert exact[16]["odd_same_budget"] > F("0.99294")
    assert exact[17]["odd_far_same_budget"] > F("0.45730")


def test_only_change_relative_sign():
    plus = list(trajectory(18, sign=1))
    assert all(r["odd"] == 0 for r in plus[:8])
    assert plus[8]["odd"] == F(1, 2**24)
    assert plus[-1]["odd"] < F("0.006")
    assert plus[16]["both_at_least_three"] > F("0.503")
