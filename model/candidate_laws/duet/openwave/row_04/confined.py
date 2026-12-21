"""One balanced pair at two separations, with the same two spare halves."""

from collections import defaultdict, deque
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
import json
from math import exp
from pathlib import Path

import numpy as np

from ... import candidate as duet
from ...quantum.instrument import Branch, event
from ...receipts import same
from .. import sectors
from ..histories import distances
from ..release import touch

RECEIPT = Path(__file__).with_suffix(".json")


def opening(graph, partner):
    loads = np.ones(20, int)
    loads[0], loads[partner] = 0, 2
    law = duet.ExponentialRepair(loads, *graph)
    law.reserve2[:] = 6
    law.reserve2[:2] = 7
    law.energy2 = law.total()
    assert law.energy2 == 126 and not law.electric.any()
    return law


def steps(edges, starts):
    distance = dict.fromkeys(starts, 0)
    queue = deque(starts)
    while queue:
        x = queue.popleft()
        for y in edges[x]:
            if y not in distance:
                distance[y] = distance[x] + 1
                queue.append(y)
    assert distance.keys() == edges.keys()
    return max(distance.values())


def reach(graph, peers, partner):
    """Enumerate changes of classical record. No Markov assumption on these records."""
    law = opening(graph, partner)
    edges = defaultdict(set)
    excursions = {}
    pairs = list(combinations_with_replacement(range(20), 2))
    sites = [(a, h) for a in (0, partner) for h in peers[a]]
    assert partner not in peers[0] and len(sites) == 6
    # At zero field only a funded reserve transfer or an odd exchange
    # can change the classical record. Check every nonempty donor.
    for i, j in pairs:
        x = (i, j)
        law.reserve2.fill(6)
        law.reserve2[i] += 1
        law.reserve2[j] += 1
        for a in set(x):
            for h in peers[a]:
                op = event(law, sorted((a, h)), int(a > h), "reserve")
                assert law.apply(op)["outcome"] == "transferred"
                y = tuple(sorted((i + j - a, h)))
                assert np.array_equal(law.reserve2 - 6, np.bincount(y, minlength=20))
                edges[x].add(y)
                law.reserve2[a] += 1
                law.reserve2[h] -= 1
        for a, h in sites:
            pair = sorted((a, h))
            move = event(law, pair, int(law.load[pair[1]] > law.load[pair[0]]))
            affordable = all(min(law.load_branch(move.index, k)[3:]) >= 6 for k in (0, 1))
            assert affordable == (list(x) == pair)
            if not affordable:
                continue
            hold = duet.Opportunity("load", move.index, 1 - move.choice)
            result = law.apply(hold)
            assert result["outcome"] == "odd" and result["before"] == result["after"]
            assert law.apply(move)["outcome"] == "odd"
            assert law.load[h] == law.initial[a] and law.load[a] == 1
            assert np.all(law.reserve2 == 6) and law.electric @ law.electric == 1
            assert max(abs(law.cycles.T @ law.electric)) == 1
            y = ("away", a, h)
            edges[x].add(y)
            excursions[y] = law.load.copy(), law.electric.copy()
            law.load[:] = law.initial
            law.electric.fill(0)
            law.reserve2[[i, j]] = 7
    assert len(pairs) == 210 and len(excursions) == 6

    # No spare remains away from home. Check all load proposals, including
    # holds, blocked exchanges and, in the close control, strict exits.
    exits = set()
    for x, (loads, field) in excursions.items():
        for i, bit in product(range(len(law.mesh.pair)), range(2)):
            law.load[:], law.electric[:] = loads, field
            law.reserve2.fill(6)
            row = law.apply(duet.Opportunity("load", i, bit))
            if row["outcome"] == "strict":
                assert np.all(law.load == 1) and law.electric @ law.electric == 2
                exits.add(x)
            elif row["after"] != row["before"]:
                assert row["outcome"] == "odd" and np.array_equal(law.load, law.initial)
                assert not law.electric.any()
                y = tuple(sorted(x[1:]))
                assert np.array_equal(law.reserve2 - 6, np.bincount(y, minlength=20))
                edges[x].add(y)
        assert len(edges[x]) == 1
    assert len(edges) == 216 and all(x in edges[y] for x in edges for y in edges[x])
    assert sum(map(len, edges.values())) == 1212
    assert exits == ({("away", 0, 1), ("away", 2, 1)} if partner == 2 else set())
    return dict(
        blank=len(pairs),
        away=len(excursions),
        reachable=len(edges),
        directed_changes=sum(map(len, edges.values())),
        maximum_steps_to_an_individual_excursion=max(steps(edges, [x]) for x in excursions),
        strict_exits=[list(x[1:]) for x in sorted(exits)],
        maximum_steps_to_strict=1 + steps(edges, exits) if exits else None,
    )


def probe(graph, peers, d, a, h, label):
    """Two positive visits. At the first probe the visitor waits, at the next it returns."""
    law = opening(graph, 13)
    law.hands[[a, 13 - a]] = np.eye(5)[[3, 0] if label == "D" else [0, 3]]
    clock = 0

    def ask(op, wait=False):
        nonlocal clock
        homes = law.actors(op)
        row, answers = law.compare(op, Branch([int(wait and i == h) for i in homes]))
        if h in homes:
            clock += answers[homes.index(h)]["answer"] == "ready"
        return row, answers

    for u, dest in [(0, a), (1, h)]:
        while u != dest:
            v = next(v for v in peers[u] if d[v][dest] == d[u][dest] - 1)
            row, _ = ask(event(law, sorted((u, v)), int(u > v), "reserve"))
            assert row["outcome"] == "transferred"
            u = v
    assert law.reserve2[a] == law.reserve2[h] == 7
    pair = sorted((a, h))
    forward = int(law.load[pair[1]] > law.load[pair[0]])
    back = event(law, pair, 1 - forward)
    rates, stamps = [], []
    for wait in (True, False):
        row, reads = ask(event(law, pair, forward))
        assert row["outcome"] == "odd" and [q["home"] for q in reads[2:]] == [a, a]
        arrival = clock
        row, reads = ask(back, wait)
        assert row["before"]["load"][pair.index(h)] == law.initial[a]
        assert row["before"]["reserve2"] == [6, 6]
        p = reads[pair.index(h)]["probabilities"][0]
        assert p > 0.976 if label == "D" else p < 0.883
        rates.append(p)
        stamps.append([arrival, clock])
        if wait:
            assert row["outcome"] == "waiting"
            row, reads = ask(back)
        assert row["outcome"] == "odd" and [q["home"] for q in reads[2:]] == [h, h]
        assert np.array_equal(law.load, law.initial) and not law.electric.any()
    return dict(origin=a, receiver=h, block=label, ticks=stamps, ready=rates)


def collect():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    graph = duet.graph()
    peers = [np.flatnonzero(row < 0).tolist() for row in graph[1] @ graph[1].T]
    d = distances(peers)
    assert d[0][2] == 2 and [h for h in range(20) if d[0][h] == 5] == [13]
    assert duet.OFFER_WEIGHTS == (0.65, 0.25, 0.10)
    sectors.check_turns(graph)
    probes = [
        probe(graph, peers, d, a, h, label) for a in (0, 13) for h in peers[a] for label in ("D", "T")
    ]
    law = opening(graph, 13)
    assert all(touch(law, {r["receiver"]}) == F(11, 80) for r in probes)
    rate = F(13, 1200) / F(11, 80)
    test = sectors.envelope(384, 362, 3, 976, F(9814, 10000))
    return dict(
        antipodes=reach(graph, peers, 13),
        close=reach(graph, peers, 2),
        distances=[d[0][13], d[0][2]],
        return_setting=str(rate),
        return_probability_lower=float(rate) * exp(-3 / 8),
        return_probability_upper=float(rate) * exp(-(3 - duet.GAMMA) / 8),
        clock_test={
            k: v
            for k, v in test.items()
            if k
            in ("questions", "doublet_threshold", "triplet_as_doublet_bound", "doublet_as_triplet_bound")
        },
        probes=probes,
    )


def verify():
    result = collect()
    if not same(result, json.loads(RECEIPT.read_text())):
        raise ValueError("Confined pair receipt changed")
    return result


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
