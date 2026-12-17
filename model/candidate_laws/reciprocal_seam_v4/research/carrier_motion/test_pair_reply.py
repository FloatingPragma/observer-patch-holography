"""Check the paired comparison independently of the position reader."""

import json
from fractions import Fraction as F
from itertools import permutations
from math import comb, isqrt

import numpy as np

from . import pair_reply as pair
from .registration import HERE


def test_gates():
    # Probability of surviving k independent fair rejection tests.
    c = F(1)
    for k in range(1, pair.CAP + 1):
        c *= F(2 * k - 1, 2 * k)
        assert c == F(comb(2 * k, k), 4**k)
    assert c * F(41, 42) ** pair.CAP < F(34, 10**14)
    p = np.array([0, 1 / 42, 1 / 8, 1 / 4, 1 / 2, 1])
    r, missing = pair.gate_probability(p)
    np.testing.assert_allclose(
        missing, float(c) * (1 - p) ** pair.CAP, atol=1e-14, rtol=0
    )
    assert np.all(abs(r - np.sqrt(p)) <= missing + 1e-14)
    # No hidden access to a frequency or a sign during a test.
    gen = np.random.default_rng(20261215)
    samples = np.zeros(2 * pair.GATES, dtype=int)
    ok, cost = pair.gate_stream(samples, np.array([[pair.MAX]]), gen)
    assert ok.sum() == cost == pair.GATES


def test_two_channel_rank():
    # Work in resolution units. Bound all 24 determinant terms by
    # rational intervals with integer square roots for each component.
    data = json.loads((HERE / "pulse_locations.json").read_bytes())
    rows = data["grid_numerators_with_monitored_control_last"]
    x = [6, 4, 3, 1, 0, 1, 0]
    y = [-2, -2, -1, -1, 0, 1, 2]
    scale = 10**8

    def root(r):
        v = isqrt(int(r * scale**2))
        return F(v, scale), F(v + 1, scale)

    def point(n):
        w = [F(k, 2**n) for k in rows[n]]
        u = sum(a * b for a, b in zip(w, x, strict=True)) / 2
        v = sum(a * b for a, b in zip(w, y, strict=True)) / 2
        m = sum(a * (b * b + 3 * c * c) for a, b, c in zip(w, x, y, strict=True)) / 4
        h2 = m - u * u - 3 * v * v
        assert v >= 0 and h2 > 0
        return [(u, u), root(3 * v * v), root(h2 * w[4]), root(h2 * (1 - w[4]))]

    a = point(1)
    rows4 = [
        [(u - t, v - s) for (u, v), (s, t) in zip(point(n), a, strict=True)]
        for n in [2, 4, 5, 6]
    ]
    lo = hi = F(0)
    for col in permutations(range(4)):
        sign = (-1) ** sum(i > j for k, i in enumerate(col) for j in col[k + 1 :])
        l = h = sign
        for i, j in enumerate(col):
            products = [a * b for a in (l, h) for b in rows4[i][j]]
            l, h = min(products), max(products)
        lo, hi = lo + l, hi + h
    assert F(-25354, 10**6) < lo <= hi < F(-25353, 10**6)


def test_repeat_and_withhold():
    rec = pair.run()
    old = json.loads((HERE / "pair_reply.json").read_bytes())
    assert rec["risk_for_completed_tests"] < 1e-5
    for team, t in zip(rec["teams"], old["teams"], strict=True):
        for k in ("corrected", "reversed", "two_channel_gram_eigenvalues"):
            np.testing.assert_allclose(team[k], t[k], rtol=0, atol=1e-8)
        dist = np.array(team["limiting_squared_ranges"])
        assert max(team["paired_trials_used"]) <= pair.HALF
        assert team["max_error_distinct"] < 0.16
        assert team["min_difference_from_reflected"] > 1.99
        assert team["max_cap_probability"] < 3.4e-13
        assert abs(team["stop_three_four_prediction"] - dist[2, 3]) < 1e-9
        assert team["minimum_eigenvalue"] > 0.035
        assert team["two_channel_gram_eigenvalues"][1] > 0.007
        assert (
            abs(
                team["two_channel_stop_one_two"]
                - (1.25 - (1 + np.sqrt(3)) / np.sqrt(8))
            )
            < 1e-9
        )
        # Deliberately destroy the withheld pair and check no dependence.
        dist[2, 3] = dist[3, 2] = np.nan
        assert abs(pair.predict_pair(dist) - 0.01784300631) < 1e-9
        assert abs(dist[0, 1] - 0.25) < 1e-10


def test_discriminating_pair():
    # Independent prediction from the two recovered frequency tables.
    # Compare every pair at the SAME resolution before choosing a test.
    from decimal import Decimal, localcontext
    from itertools import combinations

    rows = json.loads((HERE / "pulse_locations.json").read_bytes())[
        "grid_numerators_with_monitored_control_last"
    ]
    receipt = json.loads((HERE / "pair_reply.json").read_bytes())
    x = [6, 4, 3, 1, 0, 1, 0]
    y = [-2, -2, -1, -1, 0, 1, 2]

    def loss(i, j):
        return sum(
            Decimal(m * n * ((x[a] - x[b]) ** 2 + 3 * (y[a] - y[b]) ** 2))
            for a, m in enumerate(rows[i])
            for b, n in enumerate(rows[j])
        ) / (4 * 2 ** (i + j))

    with localcontext() as ctx:
        ctx.prec = 48
        contrast = {}
        for i, j in combinations(range(1, 7), 2):
            q, r = (Decimal(rows[t][4]) / 2**t for t in (i, j))
            coincidence = (loss(i, i) * loss(j, j)).sqrt()
            first = loss(i, j) - coincidence
            second = loss(i, j) - coincidence * (
                (q * r).sqrt() + ((1 - q) * (1 - r)).sqrt()
            )
            for bank in receipt["teams"]:
                observed = bank["limiting_squared_ranges"][i - 1][j - 1]
                assert abs(first - Decimal(str(observed))) < Decimal("1e-9")
            a, b = 1 / (1 + first), 1 / (1 + second)
            contrast[i, j] = (a - b, second - first, a, b)
    for k in (0, 1):
        assert max(contrast, key=lambda ij: contrast[ij][k]) == (4, 5)
    delta, _, a, b = contrast[4, 5]
    assert abs(a - Decimal("0.93316748")) < Decimal("1e-8")
    assert abs(b - Decimal("0.68320665")) < Decimal("1e-8")
    assert delta > Decimal("0.24996")
