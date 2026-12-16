"""Independent direct counts, withheld comparisons and precision controls."""

import json
from decimal import Decimal as D
from decimal import localcontext
from fractions import Fraction as F

import pytest

from . import compare, diamonds, readings


def test_release_and_all_directions():
    raw = json.loads(compare.INPUT.read_bytes())
    answer = compare.build(raw)
    assert json.loads(compare.OUTPUT.read_bytes()) == answer
    cross = answer["transfer"]
    assert len(cross["tests"]) == 42 and cross["failed_orientations"] == [16, 16]
    first = next(t for t in cross["tests"] if t[:2] == [readings.C, readings.B])
    assert F(first[3]) > F(1616, 1000)
    assert F(first[4]) > F(1842, 1000)
    # An affine version counter has the opposite sign on every pair.
    pseudo = {
        a: {n: [int(n)] * 2 for n in rows} for a, rows in raw["intervals"].items()
    }
    _, hist, delays, _ = readings.registration()
    test = compare.transfer(
        pseudo, {k: r["productive_ticks"] for k, r in hist.items()}, delays
    )
    assert test["failed_orientations"] == [0, 0]
    with pytest.raises(ValueError):
        readings.verified(b"other", readings.CAMPAIGN)


def test_direct_dependency_diamonds():
    # A connected line with a branch. Form two cones by recursive
    # consultation, allowing the same owner to carry its record forward.
    edges = [{0, 1}, {0, 1, 2, 4}, {1, 2, 3}, {2, 3}, {1, 4}]
    cones = [{0}]
    for _ in range(3):
        cones.append(set().union(*(edges[j] for j in cones[-1])))
    shell = [1, 1, 2, 1]
    for n in range(1, 4):
        tape = [cones[t] & cones[n - t] for t in range(n + 1)]
        owners = sum(map(len, tape))
        pairs = sum(len(x & y) for j, x in enumerate(tape) for y in tape[j + 1 :])
        assert readings.interval(shell, n) == [owners, pairs]


def test_independent_series_and_optimum():
    with localcontext() as context:
        context.prec = 60

        def shape(x):
            w = (2 * x).exp()
            return ((x.exp() + (-x).exp()) / 2).ln() - ((w - 1) / (w + 1)) ** 2 / 2

        def value(f):
            return D(f.numerator) / D(f.denominator)

        for u in [F(1, 16), F(1, 2), F(3), F(32, 5)]:
            a, b = diamonds.response(u)
            assert value(a) < shape(value(u)) < value(b)
        answer = json.loads(compare.OUTPUT.read_bytes())
        for row in answer["diamonds"].values():
            recorded = row["points_4d_de_sitter"]
            values = row["point_counts"]
            left, right = D(".05"), D(".12")
            for _ in range(90):
                x = (left + right) / 2
                if shape(64 * x) * values[0] > shape(x) * values[-1]:
                    left = x
                else:
                    right = x
            ratios = [
                shape(x * k) / n for k, n in zip(row["multiples"], values, strict=True)
            ]
            delta = (max(ratios) - min(ratios)) / (max(ratios) + min(ratios))
            a, b = recorded["minimum_relative_error_billionths"]
            assert a < delta * 10**9 < b
            assert recorded["peak_multiple"] == 16
            assert F(row["points_4d_flat"]) > F(95, 100)
            assert F(row["pairs_terminal_over_short_prediction"]) > 1


def test_chord_reserve():
    data = json.loads(compare.INPUT.read_bytes())
    k = data["central_ingress_then_load"]
    for weights in [
        [1] * 9,
        [1, 2, 5, 11, 4, 1, 44, 111, 2],
        [1, 1, 1, 1, 10**8, 1, 1, 1, 1],
    ]:

        def cost(n, weights=weights):
            return sum(x * y for x, y in zip(k[str(n)], weights, strict=True))

        bound = cost(7456) + F(cost(3248), cost(6496)) * (cost(13952) - cost(7456))
        assert bound < cost(9512)
        if max(weights) > 10**6:
            assert cost(9511) < bound
        if min(weights) == max(weights):
            assert cost(9503) < bound < cost(9504)
    # Directly enumerate absent comparisons for the third relay.
    for end, count, advance in [(9504, 1199, 600), (9512, 1191, 596)]:
        witnesses = [
            min(3248 + 3728 - i, i + 3728 - end)
            for i in range(10239)
            if i - 3248 < 3728 and end - i < 3728
        ]
        assert len(witnesses) == count and max(witnesses) == advance


def test_same_pair_constant_version_control():
    # The exact target D is hit, D-1 misses on the whole prefix,
    # in both directions for a static and an expanding chart.
    d = 3728
    for h in [F(0), F(1, 10**9)]:
        assert d - 1 < F(2 * d - 1, 2) < d * (1 - h * 13952)


def test_response_scales_distinguishable():
    exact = [k**4 for k in diamonds.SIZES]
    assert diamonds.flat(exact, 4) == 0 and diamonds.flat(exact, 3) > 0
