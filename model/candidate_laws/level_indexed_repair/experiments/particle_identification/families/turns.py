"""Exact ordered-pair and first-band certificate using the physical port turns."""

from collections import Counter
from itertools import product
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from sphere202 import FACES, rotations


def certificate():
    group = rotations()
    sites = range(12)
    adjacent = np.zeros((12, 12), dtype=np.int64)
    for face in FACES:
        for i, u in enumerate(face):
            v = face[(i + 1) % 3]
            adjacent[u, v] = adjacent[v, u] = 1
    distance = np.full((12, 12), 13)
    reachable = np.eye(12, dtype=np.int64)
    for d in range(4):
        distance[(reachable > 0) & (distance > d)] = d
        reachable = reachable @ adjacent

    orbits = set()
    for u, v in product(sites, repeat=2):
        orbit = frozenset((g[u], g[v]) for g in group)
        members = {
            (i, j)
            for i, j in product(sites, repeat=2)
            if distance[i, j] == distance[u, v]
        }
        assert orbit == members
        orbits.add(orbit)
    assert sorted(map(len, orbits)) == [12, 12, 60, 60]
    d0, d1, d2, d3 = [(distance == d).astype(np.int64) for d in range(4)]
    # Every distance matrix is a polynomial in the adjacency.
    assert np.array_equal(adjacent @ d1, 5 * d0 + 2 * d1 + 2 * d2)
    assert np.array_equal(adjacent @ d2, 2 * d1 + 2 * d2 + 5 * d3)
    # Gram matrix G = P + Q/sqrt(5); G/4 is a rank-three spectral projector.
    p, q = d0 - d3, d1 - d2
    assert np.array_equal(adjacent @ p, q)
    assert np.array_equal(adjacent @ q, 5 * p)
    assert np.array_equal(5 * p @ p + q @ q, 20 * p)
    assert np.array_equal(p @ q + q @ p, 4 * q)
    assert p.trace() == 12 and q.trace() == 0
    # In fifths the survival probability after each proper turn is 5 or 1.
    for u in sites:
        survival = Counter(
            5 * int(p[u, g[u]]) ** 2 + int(q[u, g[u]]) ** 2 for g in group
        )
        assert all(not p[u, v] or not q[u, v] for v in sites)
        assert survival == {5: 10, 1: 50}
        assert sum(x * n for x, n in survival.items()) == 5 * 20
    return sorted(map(len, orbits)), survival


if __name__ == "__main__":
    print(certificate())
