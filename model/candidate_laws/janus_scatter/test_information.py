"""Exact fibre counts and the three local tests inside a five-receipt window."""

from collections import Counter
from fractions import Fraction
from itertools import product
import json
from math import comb
from pathlib import Path

from ..janus import network
from . import panels, reader


SIGNS = (-1, 1)


def exterior(near, h, j):
    k = near[h].index(j)
    return near[h][(k+1) % 3], near[h][(k-1) % 3]


def path_counts(near, h, j):
    """Enumerate the six exterior inputs on an alternating path h,j,h."""
    returning = exterior(near, h, j)
    second = exterior(near, j, h)
    suppliers = [x for peer in returning for x in exterior(near, peer, h)]
    # One independent outgoing bit at each of these six distinct suppliers.
    # No supplier reads the unknown initial triple at h in this calculation.
    assert len({h, j, *returning, *second, *suppliers}) == 10
    counts = Counter()
    for row in product(SIGNS, repeat=3):
        first = tuple(row[near[h].index(x)] for x in returning)
        out = reader.permute(row)
        for signs in product(SIGNS, repeat=6):
            sent = dict(zip((*second, *suppliers), signs, strict=True))
            middle = tuple(sent[x] for x in second)
            last = []
            for peer in returning:
                sent[h] = out[near[h].index(peer)]
                incoming = tuple(sent[x] for x in near[peer])
                last.append(reader.permute(incoming)[near[peer].index(h)])
            counts[first + middle + tuple(last)] += 1
    return counts


def test_three_interior_tests_on_every_hidden_edge():
    triples = tuple(product(SIGNS, repeat=3))
    assert {reader.permute(row) for row in triples} == set(triples)
    for level, m in enumerate((3, 6)):
        near = network.levels()[level][0].across.tolist()
        for hidden in panels.groups(len(near)):
            paths = [(h, j) for h in hidden for j in near[h] if j in hidden]
            assert len(paths) == len({h for h, _ in paths}) == 2*m
            for h, j in paths:
                counts = path_counts(near, h, j)
                assert len(counts) == 64 and set(counts.values()) == {8}
                assert Fraction(counts[(-1, 1)*3], sum(counts.values())) == Fraction(1, 64)


def test_conditional_entropy_and_mutual_information():
    for n, m, expected in ((20, 3, (Fraction(117, 2), 57)), (80, 6, (237, 234))):
        # A three-receipt fragment has one blind comparison per surviving path.
        masses = [Fraction(comb(2*m, k)*3**(2*m-k), 4**(2*m)) for k in range(2*m+1)]
        assert sum(masses) == 1
        residual = sum(k*p for k, p in enumerate(masses))
        assert residual == Fraction(2*m, 4)
        entropy = 3*n - residual
        assert (entropy, 2*entropy - 3*n) == expected
    # For five receipts only linearity of expectation across paths is needed.
    entropy = 240 - Fraction(12, 64)
    assert (entropy, 2*entropy - 240) == (Fraction(3837, 16), Fraction(1917, 8))


def test_released_log_list_sizes():
    def bits(histogram, count):
        assert sum(freq for _, freq in histogram) == count
        assert all(size > 0 and size & (size-1) == 0 for size, _ in histogram)
        return sum((size.bit_length()-1)*freq for size, freq in histogram)

    data = json.loads(Path(__file__).with_name("alignment.json").read_text())
    totals = {}
    for row in data["runs"]:
        n = (20, 80)[row["level"]]
        assert row["count"] == (256 if n == 20 else 512)
        # The full fragment on 20 homes has only three receipts.
        totals[n, row["rule"]] = [
            (bits(g["three"], row["count"]), bits(g["frames"], row["count"]))
            for g in row["groups"]
        ]
    assert totals == {
        (20, "scatter"): [(371, 371), (388, 388)],
        (80, "scatter"): [(1520, 103), (1546, 75)],
        (20, "fixed"): [(0, 0), (0, 0)],
        (80, "fixed"): [(0, 0), (0, 0)],
    }
