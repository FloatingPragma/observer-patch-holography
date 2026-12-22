"""Verify the pulse path law, work targets and stability boundary on L0."""

from collections import Counter
from fractions import Fraction as F
from functools import cache
import gzip
from itertools import permutations
import json
from pathlib import Path
import sys

import numpy as np

from .paths import TREES, completions, edges, field, graph, pulse, routes

HERE = Path(__file__).resolve().parent
REPS = (1, 2, 9, 18, 13)
TESTS = ((8, 18), (5, 19), (7, 17), (1, 5))


def distance(a):
    d = np.where(a, 1, len(a))
    np.fill_diagonal(d, 0)
    for k in range(len(a)):
        d = np.minimum(d, d[:, [k]] + d[[k], :])
    return d


def layout():
    adj = graph()
    a = np.array([[int(i in n) for i in range(20)] for n in adj])
    D = np.zeros((20, 30), dtype=int)
    for i, (x, y) in enumerate(edges()):
        D[x, i], D[y, i] = 1, -1
    d = distance(a)
    assert np.array_equal(D @ D.T, 3 * np.eye(20, dtype=int) - a)
    assert d[0, list(REPS)].tolist() == [1, 2, 3, 4, 5]
    archive = json.loads(gzip.decompress(pulse.ARCHIVE.read_bytes()))["actual"]
    faces = {}
    for r in archive["journal"]:
        if r["kind"] == "face":
            f = frozenset(r["homes"])
            assert faces.setdefault(r["index"], f) == f
    assert len(set(faces.values())) == 12
    C = np.zeros((30, 12), dtype=int)
    for k, f in faces.items():
        assert len(f) == 5 and all(len(f.intersection(adj[x])) == 2 for x in f)
        w = [min(f)]
        while len(w) < len(f):
            w.append(min(f.intersection(adj[w[-1]]).difference(w)))
        for e, sign in field(w + w[:1]).items():
            C[edges().index(e), k] = sign
    # Orient adjacent pentagons oppositely at their common edge.
    seen = [0]
    for i in seen:
        for j in np.flatnonzero(C.T @ C[:, i]):
            if j not in seen:
                if C[:, i] @ C[:, j] > 0:
                    C[:, j] *= -1
                seen.append(j)
    assert len(seen) == 12 and not (D @ C).any()
    assert (C.sum(axis=1) == 0).all() and (abs(C).sum(axis=1) == 2).all()
    # Explicit relabellings cover all ordered pairs for the stability census.
    old = [tuple(row) for row in d[:, [0, 1, 4]]]
    assert len(set(old)) == 20
    reached = set()
    for x in range(20):
        for i, j in permutations(adj[x], 2):
            key = {tuple(row): h for h, row in enumerate(d[:, [x, i, j]])}
            p = [key[k] for k in old]
            assert np.array_equal(d[np.ix_(p, p)], d)
            assert {frozenset(p[v] for v in f) for f in faces.values()} == set(
                faces.values()
            )
            reached.update((p[u], p[0]) for u in REPS)
    assert len(reached) == 380
    return D, C, d


def all_routes(D, C, d):
    assert all(completions(1 << i) == TREES for i in range(20))
    # Verify the independent first-return predictions on the actual graph.
    K = -np.array([0, 19, 27, 32, 34, 35])[d]  # 60 times G minus its diagonal
    assert np.array_equal(D @ D.T @ K, 60 * np.eye(20, dtype=int) - 3)
    for j in (18, 9, 2):
        voltage = K[:, j] - K[:, 0] - K[0, j]
        assert voltage[0] == 0 and voltage[j] > 0
        assert np.count_nonzero(D @ D.T @ voltage) == 2
        chance = F(int(sum(voltage[k] for k in graph()[0])), 3 * int(voltage[j]))
        assert 1 / (6 * chance) == F(-int(K[0, j]), 60)

    stats, representatives = {}, {}
    index = {e: i for i, e in enumerate(edges())}
    for u, v in permutations(range(20), 2):
        total = [0] * 30
        short = np.zeros(30, dtype=int)
        sample = []
        count = mass = shortest = 0
        for path, n in routes(u, v):
            assert n > 0
            count += 1
            mass += n
            f = field(path)
            for e, value in f.items():
                total[index[e]] += value * n
            if len(path) == d[u, v] + 1:
                shortest += 1
                for e, value in f.items():
                    short[index[e]] += value
            if v == 0 and u in REPS:
                sample.append((tuple(f.get(e, 0) for e in edges()), n))
        assert mass == TREES
        potential = K[:, v] - K[:, u]
        target = D.T @ potential
        assert np.array_equal(60 * np.array(total), TREES * target)
        assert not (C.T @ target).any()
        max_loop = F(int(abs(C.T @ short).max()), shortest)
        assert (max_loop == 0) == (d[u, v] == 5)
        cell = dict(
            paths=count, shortest=shortest, shortest_mean_max_loop=str(max_loop)
        )
        assert stats.setdefault(str(d[u, v]), cell) == cell
        if sample:
            representatives[u] = sample, target
    return stats, representatives


def stable_census(C, representatives):
    """Every integer solution with the dipole divergence and stable faces."""
    L = C.T @ C
    assert np.isin(L, [5, -1, 0]).all()
    dual = np.array([35, 2, -7, -10])[distance(L == -1)]
    assert np.array_equal(dual @ L, 180 * np.eye(12, dtype=int) - 15)
    diff = dual[:, None, :] - dual[None, :, :]
    baseline, bound = {}, {}
    for u, (sample, _) in representatives.items():
        x = min((state for state, _ in sample), key=lambda y: sum(map(abs, y)))
        baseline[u] = np.array(x)
        b = 2 * abs(diff).sum(axis=2) - diff @ (C.T @ baseline[u])
        bound[u] = F(int(b.max()), 180)
        assert bound[u] < 3
    stable = {u: set() for u in representatives}
    powers = 3 ** np.arange(12)
    scanned = 0
    for i in range(0, 3**12, 16384):
        numbers = np.arange(i, min(i + 16384, 3**12))
        z = ((numbers[:, None] // powers) % 3).astype(np.int16)
        z = z[z.min(axis=1) == 0]
        scanned += len(z)
        delta = z @ L
        for u, x in baseline.items():
            ok = (abs(delta + C.T @ x) <= 2).all(axis=1)
            stable[u].update(map(tuple, (x + z[ok] @ C.T).tolist()))
    assert scanned == 3**12 - 2**12
    return stable, bound


def relaxation(C, representatives, stable, bound):
    faces = [tuple((i, int(c[i])) for i in np.flatnonzero(c)) for c in C.T]

    @cache
    def descend(x):
        result = set()
        for face in faces:
            d = sum(x[i] * c for i, c in face)
            if abs(d) <= 2:
                continue
            y = list(x)
            for i, c in face:
                y[i] -= c if d > 0 else -c
            assert sum(k * k for k in x) - sum(k * k for k in y) == 2 * abs(d) - 5
            result.update(descend(tuple(y)))
        return frozenset(result or (x,))

    details = {}
    tests = [(8, 18), (8, 18), (8, 18), (5, 19), None]
    for u, edge in zip(REPS, tests, strict=True):
        sample, target = representatives[u]
        first = descend.cache_info().misses
        reached, counts = set(), Counter()
        projection = np.zeros((2, 30), dtype=int)
        for x, n in sample:
            targets = descend(x)
            reached.update(targets)
            counts[len(targets)] += 1
            z = np.array(list(targets))
            projection += n * np.vstack((z.min(axis=0), z.max(axis=0)))
        assert reached == stable[u]
        detail = dict(
            range_bound=str(bound[u]),
            stable_fields=len(reached),
            reachable_states=descend.cache_info().misses - first,
            routes_by_number_of_finals={str(k): counts[k] for k in sorted(counts)},
        )
        if edge:
            i = edges().index(edge)
            values = sorted({x[i] for x in reached})
            wanted = F(int(target[i]), 60)
            assert wanted > max(values)
            detail.update(edge=list(edge), immediate=str(wanted), stable_values=values)
        else:
            shortest = {x for x, _ in sample if sum(map(abs, x)) == 5}
            assert shortest == reached and len(shortest) == 6
            assert np.array_equal(10 * np.sum(list(shortest), axis=0), target)
            # A private edge on each route forces its mixture weight.
            assert all(
                any(x[i] and sum(abs(s[i]) for s in shortest) == 1 for i in range(30))
                for x in shortest
            )
        if u == 2:
            detail["fixed_route_law_stable_ranges"] = {
                str(e): [str(F(int(t), TREES)) for t in projection[:, edges().index(e)]]
                for e in TESTS[:3]
            }
        details[str(u)] = detail
    return details


def meters(C, d, representatives):
    sample, target = representatives[2]
    # Three differences from one dipole. Distances to the opening offset
    # agree within each pair. Use a fourth edge as a null control.
    assert [d[0, list(e)].tolist() for e in TESTS[:3]] == [[3, 4], [2, 3], [2, 3]]
    assert [d[2, list(e)].tolist() for e in TESTS[:3]] == [[2, 2], [2, 2], [3, 3]]
    gains, one_face = {}, {}
    for e in TESTS:
        i = edges().index(e)
        by_sign = Counter()
        paid = 0
        for x, n in sample:
            by_sign[x[i]] += n
            curl = int(C[:, 1] @ x)
            paid += n * (x[i] - int(C[i, 1]) * ((curl >= 3) - (curl <= -3)))
        answer = F(int(target[i]), 60)
        assert F(by_sign[1] - by_sign[-1], TREES) == answer
        gains[str(e)] = dict(
            minus_zero_plus=[by_sign[k] for k in (-1, 0, 1)], gain=str(answer)
        )
        one_face[str(e)] = str(F(paid, TREES))
    assert [s["gain"] for s in gains.values()] == ["1/30", "1/12", "1/12", "0"]
    assert one_face["(5, 19)"] != one_face["(7, 17)"]
    assert F(1, 12) / F(1, 30) == F(5, 2)
    assert ((3 + F(223607, 100000)) / 4) ** 1287 < 2**500
    return dict(immediate=gains, after_face_1=one_face, radial_ratio="5/2")


def collect():
    if not __debug__:
        raise RuntimeError("Use assertions")
    D, C, d = layout()
    stats, representatives = all_routes(D, C, d)
    stable, bound = stable_census(C, representatives)
    return dict(
        journal=pulse.JOURNAL_HASH,
        ordered_pairs=380,
        routes=sum(stats[str(k)]["paths"] * int((d == k).sum()) for k in range(1, 6)),
        denominator=TREES,
        by_distance=stats,
        two_to_zero=meters(C, d, representatives),
        stable_to_zero=relaxation(C, representatives, stable, bound),
    )


if __name__ == "__main__":
    data = collect()
    receipt = HERE / "result.json"
    if sys.argv[1:] == ["--write"]:
        receipt.write_text(json.dumps(data, indent=2) + "\n")
    assert data == json.loads(receipt.read_text())
    print(receipt.read_text())
