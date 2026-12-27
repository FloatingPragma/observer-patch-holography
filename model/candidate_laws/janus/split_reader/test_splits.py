"""Recover the two finite metrics using home 0's final seals."""

from collections import Counter
from fractions import Fraction
from itertools import combinations
from random import Random

import pytest

from .. import law, network
from ..fields.readings import decode, distance
from .splits import decompose, port_table, quotient, words


@pytest.fixture(scope="module")
def records():
    result = {}
    for n, seed, digest in (
        (20, 1044, "89bc5f41f0757bc5e8c0a0edf2171f8464143786009469d553f87152470a1f79"),
        (80, 2012, "880f3dc88185128da57bf1840065fd5a041c29d7f3bc92e646aee6c09e51d05b"),
    ):
        pages, logs, _, clocks = law.run(int(n == 80), law.opening(n, seed), order=2)
        assert network.digest(pages, logs) == digest
        seals = [logs[0][-1][i] for i in range(n)]
        graph = decode(seals)
        metric = decompose(graph)
        # Compare with actual cumulative deliveries after solving from the one book.
        for h, log in enumerate(logs):
            assert clocks[h] == list(range(1, len(log)+4))
            arrivals = [sum(w for side, w in metric.items() if (h in side) != (j in side))
                        for j in range(n)]
            assert len(log) == 1 + max(arrivals)
            for r, book in enumerate(log):
                assert book == {j: seals[j] for j, t in enumerate(arrivals) if t <= r}
        result[n] = seals, graph, metric
    return result


def isometric(a, b):
    """Match one vertex at a time without assuming corresponding labels."""
    if len(a) != len(b):
        return False

    def extend(images):
        i = len(images)
        return i == len(a) or any(
            extend(images + (x,)) for x in range(len(b))
            if x not in images and all(a[i][j] == b[x][y] for j, y in enumerate(images))
        )

    return extend(())


def test_coarse_blocks(records):
    _, coarse, small = records[20]
    _, fine, large = records[80]
    half = Fraction(1, 2)
    assert Counter(small.values()) == {half: 10}
    assert Counter(large.values()) == {half: 10, 1: 6}
    classes = words(80, large, half)
    assert Counter(Counter(classes).values()) == {4: 20}
    reduced = quotient(fine, large)
    d = distance(reduced)
    assert isometric(d, distance(coarse))
    keys = sorted(set(classes))
    assert all((keys[i] ^ keys[j]).bit_count() == 2*d[i][j]
               for i, j in combinations(range(20), 2))

    # Each block gives a triangle of fivefold words. Neighbouring blocks
    # share an edge of their triangles, recovering the same quotient.
    labels = words(80, large, 1)
    counts = Counter(labels)
    assert Counter(counts.values()) == {1: 20, 5: 12}
    triangles = [{u for c, u in zip(classes, labels, strict=True) if c == key and counts[u] == 5}
                 for key in keys]
    assert all(len(t) == 3 for t in triangles)
    for i, j in combinations(range(20), 2):
        assert (len(triangles[i] & triangles[j]) == 2) == (j in reduced[i])
    ports = [u for u in counts if counts[u] == 5]
    for x, y in combinations(ports, 2):
        assert ((x ^ y).bit_count() == 2) == any({x, y} <= t for t in triangles)


def test_renamed_seals(records):
    for n, (seals, graph, metric) in records.items():
        order = list(range(n))
        Random(209).shuffle(order)
        changed = decode([seals[i] for i in order])
        restored = {}
        for side, weight in decompose(changed).items():
            part = frozenset(order[j] for j in side)
            restored[part if 0 not in part else frozenset(order) - part] = weight
        assert restored == metric
        if n == 80:
            table = port_table(graph)
            assert all(Counter(row) == {0: 1, 2: 5, 4: 5, 6: 1} for row in table)
            assert isometric(table, port_table(changed))


def test_inconsistent_edges():
    # In K(2,3) every attempted nontrivial cut violates convexity.
    with pytest.raises(ValueError, match="Inconsistent"):
        decompose([[2, 3, 4], [2, 3, 4], [0, 1], [0, 1], [0, 1]])
