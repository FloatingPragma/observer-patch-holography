"""Decode a blank opening from twelve late signed pentagon sums on Duet L0."""

from collections import Counter, defaultdict
from itertools import combinations, product
import json
from math import prod
from pathlib import Path
import sys

import numpy as np

from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.quantum.instrument import Branch, event
from model.candidate_laws.duet.receipts import same

OUT = Path(__file__).with_suffix(".json")


def calibration(graph):
    mesh, d, c = graph
    lap = d @ d.T
    dist = np.where(lap < 0, 1, 99)
    np.fill_diagonal(dist, 0)
    for k in range(20):
        dist = np.minimum(dist, dist[:, k, None] + dist[k, :])
    g = np.array([0, -19, -27, -32, -34, -35])[dist]
    assert np.array_equal(g @ lap, 60 * np.eye(20, dtype=int) - 3)
    g = g - g[0]
    # Solve W C^T = G D mod 60 along the dual graph, in raw face orientations.
    h = g @ d
    w = np.zeros((20, 12), int)
    known = {0}
    for _ in range(11):
        for k, row in enumerate(c):
            a, b = np.flatnonzero(row)
            if b in known:
                a, b = b, a
            if a in known and b not in known:
                w[:, b] = row[b] * (h[:, k] - row[a] * w[:, a])
                known.add(b)
    assert len(known) == 12 and not np.any((w @ c.T - h) % 60)
    neighbours = [set(np.flatnonzero(row < 0).tolist()) for row in lap]
    assert (
        len({frozenset((neighbours[u] | neighbours[v]) - {u, v}) for u, v in mesh.pair})
        == 30
    )
    return g, w % 60, neighbours


def small_cuts(graph):
    """Every cut meets each pentagon an even number of times."""
    mesh, d, c = graph
    masks = [sum(1 << int(i) for i in np.flatnonzero(row)) for row in c]
    boundary = {tuple(np.flatnonzero(r)) for r in d}
    boundary.update(tuple(np.flatnonzero(d[u] + d[v])) for u, v in mesh.pair)
    found = set()
    for size in range(1, 5):
        for edges in combinations(range(30), size):
            parity = 0
            for k in edges:
                parity ^= masks[k]
            if not parity:
                found.add(edges)
    assert found == boundary and len(found) == 50
    return len(found)


def dictionary(g):
    lookup = defaultdict(list)
    for n in range(3):
        for p in combinations(range(20), n):
            for m in combinations(sorted(set(range(20)) - set(p)), n):
                key = g[:, list(p)].sum(1) - g[:, list(m)].sum(1)
                lookup[tuple(key % 60)].append((p, m))
    return lookup


def trial(graph, p, m, word, prices=None):
    """Reconstruct from participant reports. Use every named operation at first approval."""
    loads = np.ones(20, int)
    loads[list(p)] = 0
    loads[list(m)] = 2
    sim = law.ExponentialRepair(loads, *graph)
    sim.hands[:] = np.eye(5)[4]
    sim.reserve2[:] = 6
    if prices is not None:
        sim.reserve2[:] = prices
    sim.energy2 = sim.total()
    e = np.zeros(30, int)
    chance = 1.0
    for kind, a, b in word:
        if kind == "face":
            op = law.Opportunity("face", a, b)
            want = "released"
        else:
            if kind == "reserve":
                bit = int(a > b)
                want = "transferred"
            else:
                bit = int((a < b) == (sim.load[a] == 0)) if kind == "odd" else 0
                want = kind
            op = event(
                sim,
                tuple(sorted((a, b))),
                bit,
                "reserve" if kind == "reserve" else "load",
            )
        draw = Branch((0,) * len(sim.actors(op)))
        rec, reports = sim.compare(op, draw)
        assert rec["outcome"] == want
        chance *= law.OFFER_WEIGHTS[("load", "face", "reserve").index(op.kind)] / 60
        chance *= prod(
            r["probabilities"][b] for r, b in zip(reports, draw.indices, strict=True)
        )
        edges = np.flatnonzero(graph[2][:, op.index]) if kind == "face" else [op.index]
        assert e[edges].tolist() == rec["before"]["electric"]
        e[edges] = rec["after"]["electric"]
    sums = graph[2].T @ e
    assert np.all(sim.load == 1) and max(abs(sums)) <= 2 and chance > 0
    return sums, e, sim.reserve2.tolist(), float(chance)


def ambiguity(graph, neighbours, lookup, w):
    checked = set()
    witnesses = {}
    for u, v in graph[0].pair.tolist():
        inner = (u, v)
        outer = sorted((neighbours[u] | neighbours[v]) - set(inner))
        assert len(outer) == 4
        for m in combinations(outer, 2):
            p = tuple(x for x in outer if x not in m)
            first, second = (inner, m), (p, inner)

            def acts(a, b):
                x, y = (u, v) if a in neighbours[u] else (v, u)
                if b in neighbours[y]:
                    return [("strict", x, a), ("strict", y, b)]
                return [
                    ("strict", x, a),
                    ("reserve", a, x),
                    ("reserve", x, b),
                    ("odd", b, x),
                    ("strict", x, y),
                ]

            word1, word2 = acts(*m), acts(*p)
            f, e, r, prob1 = trial(graph, *first, word1)
            h, z, t, prob2 = trial(graph, *second, word2)
            assert np.array_equal(f, h)
            assert np.array_equal(e - z, graph[1][[u, v]].sum(0))
            key = tuple((w @ f) % 60)
            assert set(lookup[key]) == {first, second} and key not in checked
            checked.add(key)
            if len(word1) == 5:
                assert r == t
            witnesses.setdefault(
                str(len(word1)),
                dict(
                    openings=[[list(a), list(b)] for a, b in (first, second)],
                    words=[list(map(list, word)) for word in (word1, word2)],
                    common_sums=f.tolist(),
                    prices_match=r == t,
                    positive_word_probabilities=[prob1, prob2],
                ),
            )
    assert checked == {key for key, group in lookup.items() if len(group) > 1}
    return dict(classes=len(checked), examples=witnesses)


def recovery(graph, lookup, w):
    prices = np.full(20, 6)
    prices[[0, 1, 5, 19, 14, 6, 15]] += [4, 1, 1, 1, 1, 1, 1]
    word = [("odd", a, b) for a, b in zip((0, 1, 5, 19), (1, 5, 19, 14))]
    word += [("strict", 14, 10), ("strict", 6, 15), ("face", 9, 0)]
    result = []
    for s, t in product((1, -1), repeat=2):
        signs = {0: s, 10: -s, 15: t, 6: -t}
        opening = tuple(
            tuple(sorted(i for i in signs if signs[i] == k)) for k in (-1, 1)
        )
        sequence = word + ([("face", 5, 0)] if s == t else [])
        f, _, _, probability = trial(graph, *opening, sequence, prices)
        matches = lookup[tuple((w @ f) % 60)]
        assert matches == [opening]
        result.append(
            dict(
                s=s,
                t=t,
                sums=f.tolist(),
                recovered=list(map(list, matches[0])),
                positive_word_probability=probability,
            )
        )
    return result


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    graph = law.graph()
    g, w, neighbours = calibration(graph)
    lookup = dictionary(g)
    counts = Counter(
        (len(p), len(group)) for group in lookup.values() for p, m in group
    )
    return dict(
        nonempty_cuts_of_size_at_most_four=small_cuts(graph),
        opening_counts_by_pairs={
            str(n): dict(unique=counts[n, 1], ambiguous=counts[n, 2]) for n in range(3)
        },
        collisions=ambiguity(graph, neighbours, lookup, w),
        recovery=recovery(graph, lookup, w),
    )


def verify():
    result = collect()
    if not same(result, json.loads(OUT.read_text())):
        raise ValueError("Opening classification changed")
    return result


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        OUT.write_text(json.dumps(collect(), indent=2) + "\n")
    else:
        print(json.dumps(verify(), indent=2))
