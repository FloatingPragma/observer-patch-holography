"""A joint record on all six holders with no changed smaller marginal."""

from fractions import Fraction as R
from functools import lru_cache
from itertools import combinations, permutations
import json
from pathlib import Path

import numpy as np
from sympy import Matrix
from . import steady_window as w

OUT = Path(__file__).with_suffix(".json")
EDGES = tuple(combinations(range(6), 2))
PAIRS = [e for e in combinations(EDGES, 3) if len(set(sum(e, ()))) == 6]
NAMES = ["".join(map(str, sum(e, ()))) for e in PAIRS]


def gram(d):
    # Union of two perfect matchings has three, two or one alternating loops.
    return Matrix(
        [
            [d ** (3 if a == b else (1 + len(set(a) & set(b)))) for a in PAIRS]
            for b in PAIRS
        ]
    )


def contrast(left):
    # Alternating sum across the bipartition. The shared diagonal sees a
    # determinant of a rank-two table, hence no change for every word.
    right = sorted(set(range(6)) - set(left))
    out = [0] * 15
    for v in permutations(right):
        e = tuple(sorted(tuple(sorted(r)) for r in zip(left, v, strict=True)))
        parity = sum(v[i] > v[j] for i, j in combinations(range(3), 2))
        out[PAIRS.index(e)] = (-1) ** parity
    return Matrix(out)


def trace(p):
    seen = set()
    tr = 1
    for i in range(6):
        if i in seen:
            continue
        tr *= 3
        while i not in seen:
            seen.add(i)
            i = p[i]
    return tr


@lru_cache(maxsize=1)
def effects():
    # Exact trace of each permutation against the unnormalised perturbation.
    g = np.array(w.GROUP)
    traces = np.array([trace(u) for u in w.GROUP], dtype=object)
    maps = {}
    for i, j in EDGES:
        swapped = g.copy()
        swapped[:, [i, j]] = g[:, [j, i]]
        maps[i, j] = [w.LOC[tuple(k)] for k in swapped]
    data = []
    for edges in PAIRS:
        v = traces
        for edge in edges:
            v = 3 * v[maps[edge]] - v
        data.append(v)
    return np.array(data)


@lru_cache(maxsize=1)
def steady():
    q = w.windows()[2]
    obs = w.probes()[:, :, :4]
    z = int(q[q.degree()]) * obs
    for t in range(1, q.degree() + 1):
        z = w.cycle(z) + obs * (int(q[q.degree() - t]) << (5 * t))
    assert not np.any(effects() @ z[1])
    denom = 729 * int(q(1)) * 32 ** q.degree()
    rows = [
        [R(a, denom * c) for a, c in zip(row, [8, 4, 8, 4], strict=True)]
        for row in effects() @ z[0]
    ]
    return Matrix(rows).T


def controls():
    """Two independent selective comparisons and a null in the blind space."""
    a = steady()
    first = contrast((0, 2, 4))

    def cancel(row, other):
        y = first - ((a * first)[row] / (a * other)[row]) * other
        return y / sum(map(abs, y))

    return {
        "fixed_pressure": cancel(0, contrast((0, 3, 4))),
        "fixed_score": cancel(3, contrast((0, 2, 5))),
        "null": (contrast((0, 1, 4)) - contrast((0, 2, 3))) / 8,
    }


def report():
    a = steady()
    return dict(
        pairs=NAMES,
        rows=["outer", "middle", "central", "score"],
        values=[[str(x) for x in a.row(i)] for i in range(a.rows)],
        contrasts={
            k: dict(coefficients=list(map(str, v)), slopes=list(map(str, a * v)))
            for k, v in controls().items()
        },
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
