"""Reconstruct the support by union closure, then exchange charge entries directly."""

from collections import Counter, defaultdict
from fractions import Fraction
from math import acos, asin, sin, sqrt
from itertools import combinations, product
import json
from pathlib import Path

import networkx as nx
import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_13.free_threshold import search

HERE = Path(__file__).parent
REPORT = json.loads((HERE / "result.json").read_text())
SPLIT = {
    "neutral": (((6, 9, 20), (33, 35, 74), (37, 39, 78)), 7, 18),
    "positive": (((7, 20, 79), (10, 36, 58), (22, 39, 78)), 76, 24),
}


def mask(sites):
    return sum(1 << i for i in sites)


def expand(patterns, positive):
    # Every support within a closure element contributes, even when it
    # was not needed for constructing that particular union.
    by_probe = defaultdict(lambda: defaultdict(list))
    for colour, lower in patterns:
        raw = dict.fromkeys(colour, 1) | dict.fromkeys(lower, -3)
        for probe in lower if positive else (None,):
            core = {j: q for j, q in raw.items() if j != probe}
            by_probe[probe][mask(core)].append(core)
    for probe, bank in by_probe.items():
        seen = set(bank)
        stack = list(bank)
        while stack:
            x = stack.pop()
            if x.bit_count() == 9:
                sites = tuple(j for j in range(80) if x >> j & 1)
                words = {
                    tuple(q.get(i, 0) for i in sites)
                    for k, rows in bank.items()
                    if k & x == k
                    for q in rows
                }
                yield probe, sites, words
                continue
            for k in bank:
                y = x | k
                if y.bit_count() <= 9 and y not in seen:
                    seen.add(y)
                    stack.append(y)


def moves(word, words):
    z = list(word)
    counts = Counter()
    for i, j in combinations(range(9), 2):
        if z[i] == z[j]:
            continue
        z[i], z[j] = z[j], z[i]
        if tuple(z) in words:
            if 1 in (z[i], z[j]):
                counts[i if z[i] == 1 else j] += 1
            else:
                counts[-1] += 1
        z[i], z[j] = z[j], z[i]
    return sum(min(2, n) for n in counts.values())


def test_union_scan():
    data, g = search.work.source()
    meter = search.work.Meter(g)
    shots = list(search.shots(data))
    tags, seen, hits = search.compare(meter, shots)
    assert (tags, seen) == (REPORT["tags"], REPORT["candidates"])
    for p, name in enumerate(SPLIT):
        result = REPORT[name]
        distributions = Counter(), Counter()
        patterns = set().union(*hits[81 * p : 81 * (p + 1)])
        assert len(patterns) == result["patterns"]
        largest = original = 0
        for probe, sites, words in expand(patterns, p):
            top = max(moves(w, words) for w in words)
            if set(sites) == set(result["sites"]) and probe == (
                result["companion"] if p else None
            ):
                original += 1
                assert (len(words), top) == (81, 8)
                continue
            largest = max(largest, len(words))
            distributions[0][str(top)] += 1
            if not nx.is_connected(g.subgraph(sites)):
                distributions[1][str(top)] += 1
        assert original == 1 and largest == result["max_terms"]
        for label, dist in zip(("changed", "split"), distributions, strict=True):
            assert dist == result[label + "_degree_histogram"]
            assert sum(dist.values()) == result[label + "_covers"]
            assert max(map(int, dist)) == 5


def test_disconnected_boxes():
    data, g = search.work.source()
    meter = search.work.Meter(g)
    shots = list(search.shots(data))
    for p, (groups, probe, expected) in enumerate(SPLIT.values()):
        supports = {meter.work(x) for x in shots[81 * p : 81 * (p + 1)]}
        numerators = {v * 18 * meter.den for v in supports}
        assert all(v.denominator == 1 for v in numerators)
        assert not nx.is_connected(g.subgraph(sum(groups, ())))
        valid = []
        for word in product(range(3), repeat=4):
            weak = [group[j] for group, j in zip(groups, word[:3], strict=True)]
            q = np.zeros(80, dtype=object)
            q[list(sum(groups, ()))] = 1
            for k, j in enumerate(weak):
                q[j] = -3 if (k == word[3]) == bool(p) else 0
            q[probe] = -3 * p
            assert sum(q) == 0
            if (q @ meter.exact @ q) in numerators:
                valid.append(word)
        assert len(valid) == expected
        assert (
            max(
                sum(sum(i != j for i, j in zip(x, y, strict=True)) == 1 for x in valid)
                for y in valid
            )
            == 5
        )


def test_uniform_projection():
    # A fixed upper at one address gives the largest incomplete support.
    # Every position is equivalent by permutation of triples and seats.
    words = np.array(list(product(range(3), repeat=4)))
    adjacent = (np.count_nonzero(words[:, None] != words, axis=2) == 1).astype(int)
    eigen = np.linalg.eigvalsh(adjacent)
    np.testing.assert_allclose(eigen[-2:], [5, 8])
    assert np.all(adjacent.sum(axis=1) == 8)
    for p, name in enumerate(SPLIT):
        x = REPORT[name]
        upper = (words[:, 0] == 0) & ((words[:, 3] == 0) != bool(p))
        induced = adjacent[upper][:, upper]
        assert np.sum(upper) == x["incomplete"]["max_terms"]
        assert max(induced.sum(axis=1)) == x["incomplete"]["max_degree"]
        # The angle to the uniform space is bounded by the spectral gap.
        # The angle to any allowed support is at least the remaining angle.
        theta = acos(sqrt(x["max_terms"] / 81))
        for label, deficit in [
            ("seven", 1),
            ("launch", float(Fraction(x["launch_deficit"]))),
        ]:
            separation = theta - asin(sqrt(deficit / 3))
            assert separation > 0
            assert (
                int(1e6 * sin(separation) ** 2) == x["outside_per_million_at_" + label]
            )
