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


def test_frozen_thresholds():
    from scipy.stats import binom
    import numpy as np

    n = 2048
    for k in (210, 211):
        x = tails.confirmation(n, k)
        assert x["reject_half"] == (k == 211)
        assert not x["reject_opening"]
        np.testing.assert_allclose(
            [x["half_tail"], x["opening_low_tail"], x["opening_high_tail"]],
            [
                binom.sf(k - 1, n, 0.082954),
                binom.cdf(k, n, 0.121959),
                binom.sf(k - 1, n, 0.121962),
            ],
            atol=0,
            rtol=1e-10,
        )
        assert (
            binom.sf(k - 1, n, x["lower"])
            < 0.001
            <= binom.sf(k - 1, n, x["lower"] + 0.00001)
        )
    assert tails.confirmation(50, 50)["empty_interval"]
    assert not tails.confirmation(50, 0)["reject_half"]


def test_fresh_delivery():
    from . import single
    from scipy.stats import binom
    import numpy as np

    row = receipt("confirmation.json")
    original = receipt("single.json")
    assert row["runs"] == len(single.CONFIRM) == 2048
    assert (single.CONFIRM[0], single.CONFIRM[-1]) == (5000, 7047)
    assert min(single.CONFIRM) > max(single.STREAMS)
    assert row["manifest"] != original["manifest"]
    for field in ("booking", "home", "write", "epsilon"):
        assert row[field] == original[field]
    fixed = row["fixed_tail"]
    n, k = row["runs"], row["plus"]
    assert fixed["reject_half"] and not fixed["reject_opening"]
    assert not fixed["empty_interval"]
    assert fixed["lower"] == 0.09983
    assert fixed["upper_radians"] < 0.14854 < row["upper_radians"] < 0.17413
    np.testing.assert_allclose(
        [fixed["half_tail"], fixed["opening_low_tail"], fixed["opening_high_tail"]],
        [
            binom.sf(k - 1, n, 0.082954),
            binom.cdf(k, n, 0.121959),
            binom.sf(k - 1, n, 0.121962),
        ],
        atol=0,
        rtol=1e-10,
    )
    assert tails.confirmation(n, k) == fixed
    np.testing.assert_allclose(single.lower_probability(k, n), row["lower"], rtol=1e-10)
