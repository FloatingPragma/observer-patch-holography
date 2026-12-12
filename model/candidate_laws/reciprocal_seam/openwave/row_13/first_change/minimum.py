"""Exact support of the first charge change, with arbitrary auxiliary energy."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
import json
from pathlib import Path

import networkx as nx
import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_13.free_threshold import search
from model.candidate_laws.reciprocal_seam.openwave.row_14.separated_clock import (
    compare as c,
)

HERE = Path(__file__).resolve().parent


def families(archive=False):
    data, g = search.work.source(archive)
    h, m = c.input_sphere()
    assert sorted(map(sorted, h.edges)) == sorted(map(sorted, g.edges))
    out = {}
    for p, name in enumerate(("neutral", "positive")):
        r = data[name]
        arr = np.zeros((81, 80), dtype=int)
        arr[:, r["sites"]] = [w["q"] for w in r["rows"]]
        out["13_" + name] = arr
        arr = np.zeros((810, 80), dtype=int)
        arr[:, [*c.PATH, c.PROBE]] = c.records(p)
        out["14_" + name] = arr
    return m, out


def supports(f, k=5):
    # The dual multigraph includes all bridges of the primary graph as loops.
    arcs = defaultdict(list)
    for e, x in enumerate(f.c):
        s = tuple(np.flatnonzero(x).tolist())
        assert len(s) in (0, 2) and not x.sum()
        arcs[s].append(e)
    H = nx.Graph(t for t in arcs if t)
    atoms = {frozenset([t]) for t in arcs[()]}
    for x, y in H.edges:
        atoms.update(map(frozenset, combinations(arcs[tuple(sorted([x, y]))], 2)))
    for cycle in nx.simple_cycles(H, length_bound=k):
        if len(cycle) < 3:
            continue
        groups = [
            arcs[tuple(sorted((x, y)))] for x, y in zip(cycle, cycle[1:] + cycle[:1])
        ]
        atoms.update(map(frozenset, product(*groups)))
    allc = set(atoms)
    queue = list(allc)
    while queue:
        s = queue.pop()
        if len(s) >= k:
            continue
        for t in atoms:
            v = s | t
            if len(v) <= k and v not in allc:
                allc.add(v)
                queue.append(v)
    return sorted(map(lambda v: tuple(sorted(v)), allc), key=lambda v: (len(v), v))


def matching(f, X):
    tags = [sum(int(x) * 257**i for i, x in enumerate(v)) for v in f.c]

    @lru_cache(None)
    def count(q):
        choices = [
            ((1 << a) | (1 << b), (q[b] - q[a]) * tags[i])
            for i, (a, b) in enumerate(f.edges)
            if q[a] != q[b]
        ]

        def walk(i, s, z):
            n = 0
            for t in range(i, len(choices)):
                h, v = choices[t]
                if h & s:
                    continue
                assert v + z != 0
                n += 1 + walk(t + 1, h | s, v + z)
            return n

        return walk(0, 0, 0)

    return sum(count(tuple(q)) for q in X.tolist())


def transpositions(m, X):
    sites = list(combinations(range(80), 2))
    a, b = map(list, zip(*sites))
    g = m.exact
    p = X.astype(object) @ g
    delta = X[:, b] - X[:, a]
    shift = delta * (
        2 * (p[:, a] - p[:, b]) + delta * (g[a, a] + g[b, b] - 2 * g[a, b])
    )
    assert not ((shift == 0) & (delta != 0)).any()
    n = int((delta != 0).sum())
    gap = min(abs(shift[delta != 0]))
    arm = np.argwhere(abs(shift) == gap)[0]
    return dict(
        tested=n,
        minimum_gap=str(F(gap, 18 * m.den)),
        example=[int(arm[0]), *sites[arm[1]]],
    )


@lru_cache(None)
def variants(n, pos, neg):
    out = []
    for x in combinations(range(n), pos):
        for y in combinations(sorted(set(range(n)) - set(x)), neg):
            out.append([1 if i in x else -3 if i in y else 0 for i in range(n)])
    return np.array(out, dtype=np.int8)


def scan(m, f, bank, allc):
    keys = list(bank)
    names = [key for key in keys for _ in bank[key]]
    X = np.vstack(list(bank.values()))
    occupied = set(np.flatnonzero(X.any(axis=0)))
    g = m.exact
    d = m.den
    changes = {k: Counter() for k in keys}
    eligible = {k: set() for k in keys}

    @lru_cache(None)
    def subsets(r):
        rows = defaultdict(list)
        for i, v in enumerate(X[:, r].tolist()):
            if any(v):
                rows[tuple(v)].append(i)
        return rows

    for S in allc:
        edges = [f.edges[e] for e in S]
        T = tuple(sorted(set(sum(edges, ()))))
        r = tuple(v for v in T if v in occupied)
        if not r:
            continue
        H = np.array([g[a, list(T)] - g[b, list(T)] for a, b in edges], dtype=object)
        U = np.array([[int(a == i) - int(b == i) for a, b in edges] for i in T])
        K = d * np.eye(len(T), dtype=object) - U @ H
        classes = defaultdict(dict)
        for w, ids in subsets(r).items():
            q = dict(zip(r, w))
            classes[w.count(1), w.count(-3)][tuple(q.get(i, 0) for i in T)] = ids
        for (nc, nl), masks in classes.items():
            Z = variants(len(T), nc, nl)
            book = defaultdict(list)
            vals = (Z.astype(object) @ K.T).tolist()
            for y, v in enumerate(vals):
                book[tuple(v)].append(y)
            for h, zz in enumerate(map(tuple, Z.tolist())):
                if zz not in masks:
                    continue
                for k in book[tuple(vals[h])]:
                    if k == h:
                        continue
                    inc = Z[k].astype(object) - Z[h]
                    flux = H @ inc
                    if not all(flux):
                        continue
                    # Independent verification on all 105 seams.
                    pot = g[:, T] @ inc
                    assert {
                        i for i, (a, b) in enumerate(f.edges) if pot[a] != pot[b]
                    } == set(S)
                    for i in masks[zz]:
                        delta = F(int(2 * X[i] @ pot + inc @ pot[list(T)]), 18 * d)
                        key = names[i]
                        changes[key][len(S), str(delta)] += 1
                        eligible[key].add(i)
    return {
        k: dict(
            changes=[[n, z, b] for (n, z), b in sorted(v.items())],
            distinct_words=len(eligible[k]),
        )
        for k, v in changes.items()
    }


def move(m, X, u, v):
    L = nx.laplacian_matrix(m.graph, nodelist=range(80)).toarray()
    change = L[:, u] - L[:, v]
    ids = np.flatnonzero(
        (np.sort(X + change, axis=1) == np.sort(X, axis=1)).all(axis=1)
    )
    if not len(ids):
        return None
    phi = np.eye(80, dtype=int)[u] - np.eye(80, dtype=int)[v]
    w = int(change @ phi)
    costs = 2 * (X[ids] @ phi) + w
    assert min(costs) == max(costs)
    return dict(
        centres=[u, v],
        count=len(ids),
        example=int(ids[0]),
        price=str(F(int(costs[0]), 18)),
        width=m.graph.degree[u] + m.graph.degree[v] - int(m.graph.has_edge(u, v)),
    )


def run(archive=False):
    m, bank = families(archive)
    f, _ = c.launch.complete()
    E = np.array(f.edges)
    D = m.exact[E[:, 0]] - m.exact[E[:, 1]]
    distribution = Counter()
    small = []
    for a, b in combinations(range(80), 2):
        n = int(np.count_nonzero(D[:, a] - D[:, b]))
        distribution[n] += 1
        if n < 101:
            small.append([a, b, n])
            assert all(np.all(X[:, a] == X[:, b]) for X in bank.values())
    assert len(small) == 5
    allc = supports(f)
    details = scan(m, f, bank, allc)
    for k, X in bank.items():
        H = ((X.astype(object) @ m.exact) * X).sum(axis=1)
        assert max(H) < 2 * 18 * m.den
        plans = [
            move(m, X, u, v)
            for u, v in (
                (11, 8),
                (20, 23),
                (39, 38),
                (38, 39),
                (38, 77),
                (9, 11),
                (37, 78),
                (37, 39),
                (10, 33),
            )
        ]
        details[k].update(
            matchings=matching(f, X),
            swap=transpositions(m, X),
            controls=[x for x in plans if x is not None],
        )
    return dict(
        manifest_sha256=c.sphere.MANIFESTS["level1"],
        index_sha256=c.launch.PIN,
        probe=c.PROBE,
        transposition_support=sorted(distribution.items()),
        rare=small,
        small_supports=sorted(Counter(map(len, allc)).items()),
        families=details,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    cli = argparse.ArgumentParser()
    cli.add_argument("--write", action="store_true")
    cli.add_argument("--archive", action="store_true")
    args = cli.parse_args()
    value = json.dumps(run(args.archive), indent=2) + "\n"
    path = HERE / "result.json"
    if args.write:
        path.write_text(value)
    assert path.read_text() == value
    print("All support tests passed.")
