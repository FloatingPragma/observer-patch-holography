"""Directed rounding for the exit comparison, independent of the matrix solve."""

from fractions import Fraction
from functools import lru_cache
from math import factorial, isqrt

import numpy as np

from . import outside

SCALE = 10**9


def closing(shared):
    if shared:
        return Fraction(1), Fraction(1)
    terms = [Fraction(1, (-32) ** k * factorial(k)) for k in range(10)]
    return sum(terms), sum(terms[:-1])


@lru_cache(maxsize=2)
def lower_hits(shared):
    """Integer lower bound, including only hits in at most 640 moves."""
    lo, hi = closing(shared)
    graph = outside.contacts()
    pairs = outside.PAIRS
    ids = {p: k for k, p in enumerate(pairs)}
    q = np.zeros((len(pairs), 6), dtype=int)
    gain = np.zeros((len(pairs), 1), dtype=np.int64)
    close = np.zeros((len(pairs), 20), dtype=np.int64)
    for k, (i, j) in enumerate(pairs):
        q[k].fill(len(pairs))
        live = []
        for a, b in ((i, j), (j, i)):
            for v in graph[a]:
                if v == b:
                    close[k, b] = int(SCALE * lo / (4 + 2 * lo))
                else:
                    live.append(ids[tuple(sorted((b, v)))])
        assert len(live) == (4 if j in graph[i] else 6)
        q[k, : len(live)] = live
        gain[k] = SCALE // 6 if len(live) == 6 else int(SCALE / (4 + 2 * hi))
        assert gain[k, 0] * len(live) + close[k].sum() <= SCALE
    # Extra all-zero row for missing nonterminal directions. Every
    # product is <= SCALE**2 by the previous row-sum bound.
    x = np.zeros((len(pairs) + 1, 20), dtype=np.int64)
    for _ in range(640):
        x[:-1] = close + gain * x[q].sum(axis=1) // SCALE
    missing = SCALE - x[:-1].sum(axis=1)
    assert missing.min() >= 0 and missing.max() < 600
    x.setflags(write=False)
    return x[:-1]


def walk(source):
    graph = outside.contacts()
    line = [-1] * 20
    line[source] = 0
    for d in range(5):
        for i, k in enumerate(line):
            if k == d:
                for j in graph[i]:
                    if line[j] < 0:
                        line[j] = d + 1
    assert min(line) == 0 and max(line) == 5
    return line


def enclose(shared):
    """Prove the two dimensionless comparisons on every orientation."""
    scale = SCALE
    root = isqrt(5 * scale**2)
    # Values rounded down to the integer lattice for the exact Gram rows.
    g = (scale, root // 3, scale // 3, (-scale) // 3, (-root - 1) // 3, -scale)
    d = [walk(i) for i in range(20)]
    hits = lower_hits(shared)
    outer = []
    deep = []
    for (i, j), row in zip(outside.PAIRS, hits, strict=True):
        s = d[i][j]
        if s not in (1, 2, 3):
            continue
        r = isqrt((scale + g[s]) * scale // 2)
        assert r > scale // 2
        # The Gram entries miss by at most two integer units. The
        # radius misses by at most two. Allow 20 and 64 units for
        # the cosine and second polynomial after division.
        cos = [
            (g[a] + g[b]) * scale // (2 * r) for a, b in zip(d[i], d[j], strict=True)
        ]
        poly = [(3 * x * x - scale**2) // (2 * scale) for x in cos]
        missing = scale - int(row.sum())
        bound = []
        # |P4'| <= 10 on [-1,1]. Allow for rounding at both ends.
        fourth = [
            (35 * x**4 - 30 * x * x * scale**2 + 3 * scale**4) // (8 * scale**3)
            for x in cos
        ]
        for values, error in [(cos, 20), (poly, 64), (fourth, 256)]:
            v = sum(int(a) * b for a, b in zip(row, values, strict=True))
            margin = scale * (missing + error)
            bound.append(
                (Fraction(v - margin, scale**2), Fraction(v + margin, scale**2))
            )
        if s == 2:
            assert bound[2][1] < -Fraction(1, 100)
            continue
        if s == 1:
            assert bound[2][0] > Fraction(15, 100)
        (outer if s == 1 else deep).append(bound)
    assert len(outer) == 30 and len(deep) == 60
    # Replace sqrt(3) with the smaller 19/11 on (0,1).
    x = max(v[0][1] for v in outer)
    y = min(v[1][0] for v in outer)
    assert 0 < y < x < 1 and y**11 > x**19
    x = max(v[0][1] for v in deep) / min(v[0][0] for v in outer)
    y = min(v[1][0] for v in deep) / max(v[1][1] for v in outer)
    assert 0 < y < x < 1 and y**11 > x**19
    assert x < Fraction(305, 1000) and y > Fraction(135, 1000)
    return float(x), float(y)
