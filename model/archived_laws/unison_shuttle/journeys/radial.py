"""Clocked excursions and simultaneous ranges from all recorded one-write legs."""

from collections import defaultdict, Counter
from hashlib import sha256
from itertools import combinations
import json

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components, shortest_path

from .survey import HERE, SEEDS, load


def order(rows):
    asc = desc = equal = overlap = 0
    for (_, a, b, *_), (_, c, d, *_) in zip(rows, rows[1:]):
        if b > c:
            overlap += 1
        elif b - a < d - c:
            asc += 1
        elif b - a > d - c:
            desc += 1
        else:
            equal += 1
    return [asc, desc, equal, overlap]


def repeats(trips):
    entries = defaultdict(list)
    for i, tr in enumerate(trips):
        a = tr["start"]
        route = tr["homes"]
        for target in sorted(set(route) - {0}):
            lo = a + route.index(target)
            hi = a + len(route) - 1 - route[::-1].index(target)
            entries[target].append([i, a, a + len(route) - 1, lo, hi])

    def groups(key):
        by = defaultdict(list)
        for h, rows in entries.items():
            for r in rows:
                by[h, key(r[0])].append(r)
        return Counter(tuple(order(group)) for group in by.values() if len(group) > 1)

    def counts(key):
        results = groups(key)
        return dict(
            repeated=sum(results.values()),
            consecutive=[sum(k[i] * n for k, n in results.items()) for i in range(4)],
        )

    overlaps = []
    for (i, u), (j, v) in combinations(enumerate(trips), 2):
        if u["start"] + len(u["homes"]) - 1 > v["start"]:
            overlaps.append([i, j])
    return dict(
        destinations=len(entries),
        by_target=counts(lambda i: 0),
        by_sign=counts(lambda i: trips[i]["sign"]),
        overlaps=overlaps,
        entries={str(k): v for k, v in sorted(entries.items())},
    )


def graph(parent):
    t, j = np.nonzero(parent >= 0)
    i = parent[t, j]
    use = i != j
    n = parent.shape[1]
    arcs = csr_matrix(
        (np.ones(int(use.sum()), dtype=np.int64), (i[use], j[use])), shape=(n, n)
    )
    return arcs


def distances(arcs, directed=True):
    row = shortest_path(arcs, directed=directed, unweighted=True, indices=0)
    ok = np.isfinite(row)
    # Value n exceeds every finite shortest hop count on n vertices.
    return np.where(ok, row, len(row)).astype(np.int64)


def bounds(arcs):
    n = arcs.shape[0]
    g, h, d = distances(arcs), distances(arcs.T.tocsr()), distances(arcs, False)
    finite = (g < n) & (h < n)
    r = g + h
    b = h - g
    i, j = arcs.nonzero()
    assert not r[0] and not b[0]
    assert np.all(g[j] - g[i] <= 1) and np.all(h[i] - h[j] <= 1)
    assert np.all(abs(r[j] - r[i]) <= 2 + b[j] - b[i])
    assert np.all(abs(d[j] - d[i]) <= 1)
    # Tight steps away from the origin force the same direction in any
    # Euclidean realization attaining every finite upper bound.
    tight = (
        finite[i]
        & finite[j]
        & (i != 0)
        & (j != 0)
        & ((g[j] - g[i] == 1) | (h[i] - h[j] == 1))
    )
    a, c = i[tight], j[tight]
    assert np.all(abs(r[c] - r[a]) == 2 + b[c] - b[a])
    force = csr_matrix((np.ones(len(a), dtype=int), (a, c)), shape=arcs.shape)
    _, labels = connected_components(force, directed=False)
    groups = Counter(labels[finite & (r > 0)].tolist())
    zeros = np.flatnonzero(r[c] == r[a])
    return dict(
        directed_edges=len(i),
        finite=int(finite.sum()) - 1,
        aligned=int(np.sum(d < n)) - 1,
        max_twice=int(r[finite].max()),
        tight=len(a),
        forced_groups=sorted(groups.values(), reverse=True),
        coincident=len(zeros),
        collision=[int(a[zeros[0]]), int(c[zeros[0]])] if len(zeros) else None,
        outbound=g.tolist(),
        inbound=h.tolist(),
        undirected=d.tolist(),
    )


def run():
    histories = {}
    for seed in SEEDS:
        parent, q, exc = load(seed)
        reach = bounds(graph(parent))
        rep = repeats(exc)
        for key, entry in rep["entries"].items():
            k = int(key)
            length = reach["outbound"][k] + reach["inbound"][k]
            assert all(length <= b - a - (hi - lo) for _, a, b, lo, hi in entry)
        histories[seed] = dict(**rep, **reach)
    return dict(
        survey=sha256((HERE / "survey.json").read_bytes()).hexdigest(),
        histories=histories,
    )


if __name__ == "__main__":
    print(json.dumps(run(), separators=(",", ":")))
