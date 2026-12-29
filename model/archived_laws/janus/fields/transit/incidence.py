"""Integer checks on the two charts inferred from signed sums. No sphere imports."""
from itertools import combinations

import numpy as np

from . import reader


def pentagons(chart):
    def follow(path):
        if len(path) == 5:
            if path[0] in chart[path[-1]]:
                yield tuple(sorted(path))
            return
        for j in chart[path[-1]]:
            if j > path[0] and j not in path:
                yield from follow(path+[j])

    return sorted({ring for i in range(len(chart)) for ring in follow([i])})


def contacts(chart):
    """Express both sizes as twenty triples on twelve rings."""
    n = len(chart)
    assert n in (20, 80)
    for i, row in enumerate(chart):
        assert len(set(row)) == 3 and i not in row
        assert all(0 <= j < n and i in chart[j] for j in row)
    rings = pentagons(chart)
    assert len(rings) == 12
    membership = np.array([[int(i in group) for group in rings] for i in range(n)])
    if n == 20:
        hubs = list(range(n))
    else:
        hubs = [i for i in range(n) if not membership[i].any()]
    assert len(hubs) == 20
    # A vertex on the large chart is either a hub or a unique (hub, ring) pair.
    owner = np.zeros((n, 20), dtype=int)
    for f, h in enumerate(hubs):
        owner[h, f] = 1
        if n == 80:
            for i in chart[h]:
                owner[i, f] = 1
                assert membership[i].sum() == 1
                assert sum(np.array_equal(membership[i], membership[j]) for j in chart[i]) == 2
    assert (owner.sum(axis=1) == 1).all()
    incidence = owner.T @ membership
    assert (incidence <= 1).all()
    assert (incidence.sum(1) == 3).all() and (incidence.sum(0) == 5).all()
    combined = (incidence @ incidence.T == 2).astype(int)
    # Verify the full edge rule for the construction in both directions.
    share = membership @ membership.T
    sides = owner @ combined @ owner.T
    for i, j in combinations(range(n), 2):
        linked = sides[i, j] if n == 20 else (
            (owner[i] @ owner[j] and (i in hubs or j in hubs)) or
            (share[i, j] and sides[i, j]))
        assert (i in chart[j]) == bool(linked)
    return incidence, owner, membership if n == 80 else np.zeros_like(membership)


def directions(e):
    """Gram matrix of the twelve directions is U + V/sqrt(5)."""
    diagonal = np.eye(12, dtype=int)
    a = (e.T @ e == 2).astype(int)
    assert np.array_equal(e.T @ e, 5*diagonal + 2*a)
    b = (a @ a == 2).astype(int)-a
    opposite = 1-diagonal-a-b
    assert (opposite >= 0).all() and (opposite.sum(1) == 1).all()
    assert np.array_equal(a @ a, 5*diagonal+2*a+2*b)
    u, v = diagonal-opposite, a-b
    assert np.array_equal(a @ u, v) and np.array_equal(a @ v, 5*u)
    assert np.array_equal(5*u@u + v@v, 20*u)
    assert np.array_equal(u@v + v@u, 4*v)
    pairs = e @ e.T
    coarse = (pairs == 2).astype(int)
    assert np.array_equal(pairs, coarse @ coarse + 2*coarse)
    assert all(len(log) > 1 for log in reader.first_arrivals(
        [np.flatnonzero(row).tolist() for row in coarse]))

    # Nine times the Gram matrix of the twenty unit dyads. Its rank is six.
    p, q = e @ u @ e.T, e @ v @ e.T
    squares = {(3, 6): 9, (2, 5): 5, (1, 2): 1}
    assert (p*q > 0).all()
    dyads = np.array([[squares[abs(x), abs(y)] for x, y in zip(l, r)]
                      for l, r in zip(p, q)])
    assert np.trace(dyads) == 180 and (dyads.sum(1) == 60).all()
    assert np.array_equal(dyads @ dyads, 24*dyads + 108)
    return u, v, opposite


def antipodes(chart):
    """Each vertex has one farthest partner and the map preserves all edges."""
    logs = reader.first_arrivals(chart)
    length = 5 if len(chart) == 20 else 11
    assert all(len(row) == length+1 and len(row[-1]) == 1 for row in logs)
    other = [row[-1][0] for row in logs]
    for i, peers in enumerate(chart):
        assert other[other[i]] == i
        assert {other[j] for j in peers} == set(chart[other[i]])
    return logs, other
