"""Cross-check every post-flight coincidence using six charge pairs and two signs."""

from collections import Counter
from itertools import combinations
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ....runner import check
from . import return_sign as r

DATA = json.loads(Path(r.__file__).with_suffix(".json").read_bytes())
FIRST = json.loads(Path(r.guide.__file__).with_suffix(".json").read_bytes())


def six(outward, sigma, gain):
    pairs = list(combinations(range(4), 2))  # C, A, B, D
    # Charge price relative to the empty leaves at the beginning of each count.
    e = np.array(outward)-[0, 0, 3]
    change = ((e+3)**2-e**2)/108
    price = np.array([sum(change[k-1] for k in pair if k) for pair in pairs])
    v = np.zeros((6, 7), complex)
    v[2] = 1
    for n, k in enumerate([1, 2, 3, 1, 2, 3, 2, 1], 1):
        h = np.diag(price)
        for j, pair in enumerate(pairs):
            count = int(0 in pair)+int(k in pair)
            if not count:
                h[j, j] += gain*(1-sigma)
            if count == 1:
                dest = tuple(sorted(set(pair) ^ {0, k}))
                h[j, j] += gain
                # Sorting the lower pair gives the wedge sign on the odd sector.
                factor = sigma**sum(0 < site < k for site in pair)
                h[j, pairs.index(dest)] = -gain*factor
        v = expm(-1j*h) @ v
        if n in (1, 4, 5):
            marked = [int(n == 4) in pair for pair in pairs]
            v[marked] *= np.exp(2j*np.pi*np.arange(7)/7)
    return abs(v[2])**2


def test_each_signed_return_with_and_without_the_reference():
    check(r.read(), DATA)
    assert not DATA["electron_identified"]
    for row, launch in zip(DATA["panels"], FIRST["panels"], strict=True):
        p, q, *_ = launch["arrivals"][3]
        a, b = row["upper"]
        assert abs(row["hit"]-p) < 1e-10
        assert abs(row["ratios"][0]-(1-2*q/p)) < 1e-7
        assert a+b <= p
        for g, records in [(np.pi/4, row["probabilities"]), (np.pi/8, [row["half"]])]:
            even, odd = (six(row["outward"], s, g) for s in (1, -1))
            weights = [q, a+b-q, a/2] if g == np.pi/4 else [q]
            for w, actual in zip(weights, records, strict=True):
                assert 0 <= w <= p
                np.testing.assert_allclose((p-w)*even+w*odd, actual, atol=4e-11, rtol=0)
        first, turned, blank = row["ratios"]
        assert first < 0 < min(turned, blank)
        if not row["flat"]:
            assert first < -.827 and turned > .960 and blank > .533
        assert np.max(abs(np.subtract(row["half"], row["probabilities"][0]))) > .029


def test_two_openings_and_separate_compensators():
    for row in DATA["panels"]:
        assert row["second_opening"] == [5, 24, 18, -3]
        assert row["second_strict"] == row["strict"]
        assert row["second_incoming"] == 4
        extra = set(dict(row["held"]))
        assert len(extra) == 6 and not extra.intersection({*r.guide.PATH, r.B, r.SECOND})
        demand = Counter({r.C: -3, r.D: -3})
        demand.update(extra)
        # Reconstruct the divergence after both output corrections.
        edges = [(*edge, e) for edge, e in zip(r.guide.EDGES, row["fields"], strict=True)]
        for a, b, e in edges+row["exterior"]:
            demand[a] -= e
            demand[b] += e
        assert not any(demand.values())
        assert sum(e if a == r.D else -e for a, b, e in row["exterior"]
                   if {a, b} == {r.D, r.SECOND}) == row["second_incoming"]-3
