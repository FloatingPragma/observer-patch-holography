"""Locate a free cancellation by clocks at the first receipt of work."""

from copy import deepcopy
from fractions import Fraction as F
from functools import cache
from itertools import combinations, combinations_with_replacement, product
import json
from math import ceil, factorial, floor
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import shortest_path
from scipy.sparse.linalg import spsolve

from .. import candidate as law
from ..quantum.instrument import Branch
from ..receipts import same
from .outgoing import ask

RECEIPT = Path(__file__).with_suffix(".json")
FACE = 7
CLOCK = F(25, 2)  # in units of 1/600
Z = F(63, 64)
DEADLINE = 1024
UNIT = 10**7
RATE = 10**10


@cache
def rates(price2, upper, weight=1):
    """Integer box for the directed rate in units of 1/600."""

    def series(root, n):
        x = (price2 - (3 + root) * upper) / 32
        assert 0 < x < 1
        val = 1
        for k in range(n, 0, -1):
            val = 1 - x * val / k
        return val * weight * RATE

    lo = F(2236067977499, 10**12)
    hi = lo + F(1, 10**12)
    assert lo**2 < 5 < hi**2
    return floor(series(lo, 15)), ceil(series(hi, 16))


def move_graph(adj, target, mode):
    """A single absorbing state for first receipt by target."""
    pairs = list(
        combinations_with_replacement([h for h in range(20) if h != target], 2)
    )
    index = {p: k for k, p in enumerate(pairs)}
    n = len(pairs)
    edges = []
    for k, pair in enumerate(pairs):
        for i in set(pair):
            for v in np.flatnonzero(adj[i]):
                j = int(v)
                out = tuple(sorted((j, sum(pair) - i)))
                dest = index.get(out, n)
                assert (dest == n) == (j == target)
                price2 = 12 + pair.count(i) + pair.count(j)
                if mode == "independent":
                    lo, hi = rates(13, 2, pair.count(i))
                else:
                    upper = int(i >= 2) + int(j >= 2) if mode == "free" else 2
                    lo = rates(price2, upper)[0]
                    hi = rates(price2, 2)[1]
                edges.append((k, dest, lo, hi))
    assert n == 190
    return n, index[0, 1], edges


def potential(data, z, maximize):
    """Suggest a potential, then certify it for all conditional payment rates."""
    n, start, edges = data
    discount = CLOCK * (1 - z)
    src, dst, a, b = np.array(edges, dtype=np.int64).T
    lo, hi = a / RATE, b / RATE
    inside = dst < n
    r = hi.copy()
    for _ in range(30):
        matrix = csr_matrix((-r[inside], (src[inside], dst[inside])), shape=(n, n))
        matrix.setdiag(np.bincount(src, weights=r) + float(discount))
        v = spsolve(matrix, np.full(n, float(CLOCK)))
        change = np.r_[v, 0.0][dst] - v[src]
        update = np.where((change >= 0) == maximize, hi, lo)
        if np.array_equal(update, r):
            break
        r = update

    # For an upper bound the conditional one-step drift including the
    # clock contribution must be nonpositive. Lower bounds reverse it.
    sign = 1 if maximize else -1
    values = [round(x * (UNIT + sign * 10)) for x in v.tolist()] + [0]
    assert min(values[:-1]) > 0
    assert (CLOCK * RATE).denominator == (discount * RATE).denominator == 1
    drift = [int(CLOCK * RATE) * UNIT - int(discount * RATE) * x for x in values[:-1]]
    for i, j, lower, upper in edges:
        diff = values[j] - values[i]
        drift[i] += diff * (upper if sign * diff > 0 else lower)
    assert max(sign * x for x in drift) <= 0
    return F(values[start], UNIT)


def bounds(adj, target, z):
    def interval(mode):
        data = move_graph(adj, target, mode)
        return [potential(data, z, upper) for upper in (False, True)]

    known, unrestricted, independent = map(interval, ("doublet", "free", "independent"))
    # The two phase-4 answers have joint probability at least 0.87.
    assert F(1732, 1000) ** 2 < 3 and ((2 + F(1732, 1000)) / 4) ** 2 > F(87, 100)
    assert unrestricted[0] <= known[0] <= known[1] <= unrestricted[1]
    combined = [
        (87 * x + 13 * y) / 100 for x, y in zip(known, unrestricted, strict=True)
    ]

    def launch(pair):
        out = []
        for v in pair:
            choices = [
                (CLOCK + F(rate, RATE) * v) / (CLOCK * (1 - z) + F(rate, RATE))
                for rate in rates(12, 2, 13)
            ]
            out.append((min if not out else max)(choices))
        return out

    def report(pair):
        if z == 1:
            return pair
        return [1 - (1 - z) * pair[1] - z**DEADLINE, 1 - (1 - z) * pair[0]]

    return report(launch(combined)), report(known), report(launch(independent))


def outward(pair):
    assert 0 < pair[0] <= pair[1]
    return [floor(pair[0] * 10000) / 10000, ceil(pair[1] * 10000) / 10000]


def bands(adj, distances):
    rows = []
    # Six representatives. Graph symmetries are checked separately.
    for h in (2, 3, 9, 8, 18, 13):
        mean, _, _ = bounds(adj, h, F(1))
        score, preloaded, independent = bounds(adj, h, Z)
        row = dict(
            distances=sorted(map(int, distances[:2, h])),
            mean=outward(mean),
            score=outward(score),
            preloaded=outward(preloaded),
            independent=outward(independent),
        )
        if rows:
            assert rows[-1]["mean"][1] < row["mean"][0]
            assert rows[-1]["score"][0] - row["score"][1] > 0.018
            assert rows[-1]["score"][0] - row["independent"][1] > 0.0028
        assert row["preloaded"][0] - row["score"][1] > 0.004
        assert row["independent"][0] - row["preloaded"][1] > 0.0028
        rows.append(row)
    return rows


def maps(adj, dist):
    """Recover every oriented source and listener class by an adjacency symmetry."""
    base = dist[[0, 1, 2]].T
    lookup = {tuple(row): k for k, row in enumerate(base)}
    assert len(lookup) == 20
    witnesses = set()
    for a, b in zip(*np.where(adj), strict=True):
        for c in np.flatnonzero(adj[b]):
            if c == a:
                continue
            p = [lookup[tuple(row)] for row in dist[[a, b, c]].T]
            assert sorted(p) == list(range(20))
            assert np.array_equal(adj[np.ix_(p, p)], adj)
            assert [p[a], p[b], p[c]] == [0, 1, 2]
            for h in range(20):
                if p[h] in (2, 3, 9, 8, 18, 13):
                    witnesses.add((tuple(sorted((int(a), int(b)))), h))
    assert len(witnesses) == 30 * 18


def geometry(graph, dist, face, rows):
    source = [list(map(int, e)) for e in graph[0].pair if not set(face).intersection(e)]
    table = [r["distances"] for r in rows]
    readings = []
    for edge in source:
        ids = [table.index(sorted(map(int, dist[edge, h]))) for h in face]
        readings.append(dict(edge=edge, bands=ids))
    assert len(readings) == 20
    counts = []
    for n in (1, 2, 3):
        counts.append(
            sorted(
                {
                    len({tuple(r["bands"][h] for h in subset) for r in readings})
                    for subset in combinations(range(5), n)
                }
            )
        )
    assert counts == [[6], [14, 19], [20]]
    return readings, counts


def opening(graph, a, b):
    loads = np.ones(20, int)
    loads[a], loads[b] = 0, 2
    sim = law.ExponentialRepair(loads, *graph)
    sim.reserve2.fill(6)
    sim.energy2 = sim.total()
    sim.hands[:] = np.eye(5)[4]
    sim.check()
    return sim


def native(graph, face):
    """Check the strict and silent comparisons and both sources of a receipt."""
    minima = []
    for (a, b), sign, choice in product(graph[0].pair.tolist(), (-1, 1), (0, 1)):
        sim = opening(graph, a, b) if sign == 1 else opening(graph, b, a)
        rec, answers = ask(sim, a, b, "load", choice, 3, 3, 4, 4)
        assert rec["outcome"] == "strict" and rec["after"] == dict(
            load=[1, 1], reserve2=[7, 7], electric=[sign]
        )
        assert max(abs(sim.cycles.T @ sim.electric)) == 1
        both = answers[4]["probabilities"][4] * answers[5]["probabilities"][4]
        assert both > 0.87
        minima.append(float(both))
    quiet = opening(graph, 0, 5)
    assert not {0, 5}.intersection(face)
    for edge in graph[0].pair.tolist():
        for bit in (0, 1):
            trial = deepcopy(quiet)
            rec, _ = ask(trial, *edge, "load", bit)
            assert rec["outcome"] in ("quiet", "insufficient_reserve")
            assert rec["before"] == rec["after"]
    assert quiet.energy2 == sim.energy2

    receipts = []
    for delayed in (True, False):
        start = opening(graph, 0, 1)
        if delayed:
            ask(start, 0, 1, "load", 0, 3, 3, 4, 4)
        else:
            start.load[:] = start.initial[:] = 1
            start.reserve2[:2] += 1
            start.energy2 = start.total()
            start.check()
        for path in ((1, 2), (1, 2, 3), (1, 2, 3, 8), (1, 2, 9), (1, 2, 9, 18)):
            trial = deepcopy(start)
            h = path[-1]
            assert h in face
            marker, _ = trial.compare(
                law.Opportunity("face", FACE, 0), Branch((1, 0, 0, 0, 0))
            )
            assert marker["outcome"] == "waiting"
            for i, j in zip(path, path[1:]):
                assert trial.reserve2[h] == 6
                rec, _ = ask(trial, i, j, "reserve", i > j)
                assert rec["outcome"] == "transferred"
            assert trial.reserve2[h] == 7
            receipts.append(dict(delayed=delayed, path=list(path), questions=1))
    return dict(minimum_double_four=min(minima), probes=receipts)


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    assert (
        law.OFFER_WEIGHTS == (0.65, 0.25, 0.10)
        and law.BETA == 1 / 16
        and law.MINIMUM2 == 6
    )
    graph = law.graph()
    adj = graph[1] @ graph[1].T < 0
    dist = shortest_path(adj).astype(int)
    face = opening(graph, 0, 1).face_homes[FACE]
    assert face == (2, 3, 8, 9, 18)
    maps(adj, dist)
    rows = bands(adj, dist)
    sources, counts = geometry(graph, dist, face, rows)
    # Hoeffding for three bounded readings. Check 6 exp(-2 n epsilon^2) < .01.
    designs = [(20, 40000, 90), (40, 810000, 20), (60, 1700000, 14)]
    for _, n, eps in designs:
        exponent = 2 * n * F(eps, 10000) ** 2
        assert sum(exponent**j / factorial(j) for j in range(15)) > 600
    return dict(
        detectors=list(face[:3]),
        held=list(face[3:]),
        deadline=DEADLINE,
        bands=rows,
        sources=sources,
        distinguishable=counts,
        designs=[
            dict(classes=k, openings=n, tolerance=eps / 10000) for k, n, eps in designs
        ],
        native=native(graph, face),
    )


def verify():
    data = collect()
    if not same(data, json.loads(RECEIPT.read_text())):
        raise ValueError("First receipt forecasts changed")
    return data


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
