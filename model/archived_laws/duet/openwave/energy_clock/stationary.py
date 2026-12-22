"""Equilibrium of the two spare halves and local edge records after cancellation."""

from collections import Counter, deque
from copy import deepcopy
from itertools import combinations_with_replacement
import json
from math import log
from pathlib import Path
import sys

import numpy as np

from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.quantum.instrument import Branch, event
from model.candidate_laws.duet.receipts import same
from . import prepare, echo

OUT = Path(__file__).with_suffix(".json")
SMALL = (0, 1)
LARGE = (0, 1, 2, 4, 5, 6)
# Home 1 sees both outer questions before sharing its earlier receipts with 0.
SURVEY = ((1, 2), (1, 5), (0, 1), (0, 4), (0, 6))


def placements():
    """Positive paths and exact reversal of every directed payment."""
    mesh, _, _ = prepare.graph()
    places = list(combinations_with_replacement(range(20), 2))
    adj = {k: {} for k in places}
    tests = Counter()
    for pair in places:
        for edge in mesh.pair.tolist():
            for i, j in (edge, edge[::-1]):
                if i not in pair:
                    continue
                other = list(pair)
                other.remove(i)
                moved = tuple(sorted(other + [j]))
                assert moved not in adj[pair]
                adj[pair][moved] = (i, j)
                # The price exponent is identical on the reverse offer.
                assert moved.count(i) + moved.count(j) == pair.count(i) + pair.count(j)
                tests[pair.count(i) + pair.count(j)] += 1
    for pair, row in adj.items():
        for moved, (i, j) in row.items():
            assert adj[moved][pair] == (j, i)
    return adj, dict(sorted(tests.items()))


def routes(adj, initial):
    q = deque([initial])
    paths = {initial: []}
    while q:
        y = q.popleft()
        for z, op in adj[y].items():
            if z not in paths:
                paths[z] = paths[y] + [op]
                q.append(z)
    assert len(paths) == 210
    return paths


def strict(edge):
    loads = np.ones(20, int)
    loads[list(edge)] = [0, 2]
    sim = law.ExponentialRepair(loads, *prepare.graph())
    sim.reserve2.fill(6)
    sim.hands[:] = np.eye(5)[4]
    sim.energy2 = sim.total()
    result, answers = sim.compare(event(sim, edge, 0), Branch((0, 0, 2, 2, 4, 4)))
    assert result["outcome"] == "strict"
    assert [r["answer"] for r in answers[2:]] == [3, 3, 4, 4]
    assert result["before"]["reserve2"] == [6, 6] and result["after"]["reserve2"] == [
        7,
        7,
    ]
    assert (sim.load == 1).all() and max(abs(sim.cycles.T @ sim.electric)) == 1
    np.testing.assert_allclose(abs(sim.hands[:, 4]), 1, rtol=0, atol=1e-12)
    return sim


def route(sim, target, path):
    for a, b in path:
        op = event(sim, tuple(sorted((a, b))), int(a > b), "reserve")
        r, _ = sim.compare(op, Branch((0, 0)))
        assert r["outcome"] == "transferred"
    assert np.array_equal(sim.reserve2 - 6, np.bincount(target, minlength=20))


def survey(sim):
    """Retain only the internal seam component, one reading per address."""
    read = {}
    for pair in SURVEY:
        r, _ = sim.compare(event(sim, pair, 0), Branch((0, 0)))
        assert r["outcome"] == "quiet"
        read[pair] = r["before"]["electric"][0]
    return read


def entropy(records, region):
    inside = [k for k in SURVEY if set(k) <= set(region)]
    labels = {writer: tuple(rec[k] for k in inside) for writer, rec in records.items()}
    counts = Counter(labels.values())
    assert sorted(counts.values()) == [1] * len(inside) + [30 - len(inside)]
    source, compensator = labels[prepare.A], labels[prepare.B]
    assert sum(x * x for x in source) - sum(x * x for x in compensator) == 1

    def S(t):
        masses = {k: n / 30 for k, n in counts.items()}
        masses[source] += t
        masses[compensator] -= t
        return -sum(x * log(x) for x in masses.values())

    d = log(counts[compensator] / counts[source])
    t = 1 / 90
    # Check strict increase for a finite positive shift as well.
    assert S(-t) < S(0) < S(t)
    return dict(
        homes=list(region),
        edges=[list(x) for x in inside],
        multiplicities=sorted(counts.values()),
        derivative=d,
        at_minus_zero_plus=[S(-t), S(0), S(t)],
    )


def aperture(edges, sim, region):
    inside = set(region)
    faces = [i for i, row in enumerate(sim.face_homes) if inside.intersection(row)]
    pools = dict(
        internal=[e for e in edges if set(e) <= inside],
        incident=[e for e in edges if inside.intersection(e)],
        direct=[e for i, e in enumerate(edges) if any(sim.cycles[i, f] for f in faces)],
    )
    result = {}
    for name, seen in pools.items():
        assert prepare.A in seen and prepare.B not in seen
        result[name] = dict(
            edges=[list(e) for e in seen], derivative=log(30 - len(seen))
        )
    return dict(faces=faces, readings=result)


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    mesh, D, _ = prepare.graph()
    edges = list(map(tuple, mesh.pair.tolist()))
    adj, counts = placements()
    assert len(adj) == 210
    words = Counter()
    records = {}
    for edge in edges:
        sim = strict(edge)
        assert np.count_nonzero(sim.electric) == 1
        paths = routes(adj, edge)
        words.update(map(len, paths.values()))
        # All paths consist of the verified directed moves. Replay one
        # longest example at every writer, then read the five receipts.
        target = max(paths, key=lambda k: len(paths[k]))
        route(sim, target, paths[target])
        read = survey(sim)
        assert all(int(a == edge) == x for a, x in read.items())
        records[edge] = read
    # A native incoming reserve half at each available directed slot is
    # tested again using one common signed edge. No other edge can affect it.
    trial = strict(prepare.A)
    all_paths = routes(adj, prepare.A)
    for h, moves in adj.items():
        s = deepcopy(trial)
        route(s, h, all_paths[h])
        for target, op in moves.items():
            route(deepcopy(s), target, [op])
    occupation = [sum(h.count(0) == k for h in adj) for k in range(3)]
    assert occupation == [190, 19, 1]
    tick = echo.D * sum(n * echo.Z**i for i, n in enumerate(occupation)) / 210
    # Reconstruct the squared work at every home, using half of each
    # incident cost. The crossed arms have equal energy point by point.
    work = {}
    for i in "AB":
        for j in "AB":
            s = prepare.prepare(i, j)
            work[i + j] = (s.reserve2 - 6 + abs(D) @ (s.electric**2)).tolist()
    assert work["AB"] == work["BA"]
    assert work["AA"] != work["BA"]
    for R in (SMALL, LARGE):
        assert sum(work["AA"][k] - work["BA"][k] for k in R) == 2
        assert [k for k in edges if set(k) <= set(R)] == [
            k for k in edges if k in SURVEY and set(k) <= set(R)
        ]
    rows = [entropy(records, R) for R in (SMALL, LARGE)]
    apertures = [aperture(edges, trial, region) for region in (SMALL, LARGE)]
    errors = {}
    for name, expected in (
        ("internal", (1, 5)),
        ("incident", (5, 13)),
        ("direct", (15, 25)),
    ):
        u, v = [a["readings"][name] for a in apertures]
        assert all(e in v["edges"] for e in u["edges"])
        assert (len(u["edges"]), len(v["edges"])) == expected
        errors[name] = (u["derivative"] - v["derivative"]) / 2
        assert errors[name] > 0
    return dict(
        apertures=apertures,
        min_slope_errors=errors,
        placements=len(adj),
        directed_by_exponent={str(k): v for k, v in counts.items()},
        paths_by_length={str(k): words[k] for k in sorted(words)},
        marginal=occupation,
        ready=tick,
        excess_halves=work,
        regions=rows,
    )


def verify():
    result = collect()
    assert same(result, json.loads(OUT.read_text()))
    return result


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        result = collect()
        OUT.write_text(json.dumps(result, indent=2) + "\n")
    else:
        result = verify()
    print(result["ready"], result["regions"])
