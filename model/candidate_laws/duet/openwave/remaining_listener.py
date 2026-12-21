"""Persistent local load comparisons after the first of two possible cancellations."""

from collections import Counter, defaultdict
from itertools import permutations
import json
from math import exp
from pathlib import Path

import numpy as np

from .. import candidate as law
from ..quantum.instrument import Branch, event
from . import second_meeting as second

RECEIPT = Path(__file__).with_suffix(".json")


def post_first(adj, faces, c, d):
    """Forward closure from the blank opening, including every first strict route."""
    start = ((0, c), (1, d), (0,) * 30, 0)
    todo = [start]
    seen = {start}
    reverse = defaultdict(set)
    for x in todo:
        for y in second.successors(adj, faces, x, 1):
            assert y[0]  # these 48 openings have no second cancellation
            if y not in seen:
                seen.add(y)
                todo.append(y)
            if len(x[0]) == 1:
                reverse[y].add(x)
    return [x for x in todo if len(x[0]) == 1], reverse


def depths(reverse, targets):
    """Number of ledger changes to reach a member of targets, or absent if impossible."""
    todo = list(targets)
    result = {x: 0 for x in todo}
    for y in todo:
        for x in reverse[y]:
            if x not in result:
                result[x] = result[y] + 1
                todo.append(x)
    return result


def mark(row, reply):
    before = row["before"]
    a, b = before["load"]
    return (
        reply["answer"] == "ready"
        and abs(a - b) == 1
        and before["reserve2"] == [6, 6]
        and before["electric"] == [0]
    )


def prefix(graph, c):
    """A shared finite prefix at 11, even for openings with different late limits."""
    loads = np.ones(20, int)
    loads[[0, c]] = 0
    loads[[1, 11]] = 2
    sim = law.ExponentialRepair(loads, *graph)
    sim.hands[:] = np.eye(5)[4]
    sim.reserve2.fill(6)
    sim.reserve2[:2] += 1
    sim.energy2 = sim.total()
    sim.check()
    first, _ = sim.compare(event(sim, (0, 1), 0), Branch([0, 0]))
    assert first["outcome"] == "strict"
    result = []
    for choice in (0, 1, 0, 1):
        rec, replies = sim.compare(event(sim, (10, 11), choice), Branch([0, 0]))
        assert mark(rec, replies[1]) and rec["outcome"] == "insufficient_reserve"
        assert rec["after"] == rec["before"] and len(replies) == 2
        result.append([choice, rec["before"], replies[1]["answer"]])
    return result


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    graph = law.graph()
    mesh, _, cycles = graph
    adj = [{} for _ in range(20)]
    pairs = mesh.pair.tolist()
    for k, (a, b) in enumerate(pairs):
        adj[a][b], adj[b][a] = (k, 1), (k, -1)
    faces = [[(k, s) for k, s in enumerate(row) if s] for row in cycles.T.tolist()]
    dist = second.distances(adj)
    for start in range(20):
        seen = {start}
        for _ in range(5):
            seen.update({j for i in seen for j in adj[i]})
        assert len(seen) == 20
    assert law.MINIMUM2 == 6 and law.BETA == 1 / 16
    assert all(a + b * law.GAMMA >= 0 for a, b in law.HAND_ENERGIES)
    assert (len(pairs), len(faces)) == (30, 12)
    assert all(
        weight * exp(-6 * n / 16) / 60 > 1 / 2000
        for weight, n in zip(law.OFFER_WEIGHTS, (2, 5, 2), strict=True)
    )
    target = pairs.index([10, 11])
    fixed = [0] * 30
    any_edge = [0] * 20
    own = [[] for _ in range(20)]
    counts = Counter()
    n_cases = 0
    total = 0

    for c, d in permutations(range(2, 20), 2):
        if second.threshold(dist, c, d) <= 1:
            continue
        n_cases += 1
        states, reverse = post_first(adj, faces, c, d)
        total += len(states)
        targets = [set() for _ in pairs]
        live = set()
        for x in states:
            (vac,), (dbl,), e, cost = x
            live.update((vac, dbl))
            if cost != 3:
                continue
            # At this cost no spare half remains. Every such incoming pair earns a mark.
            for a, b in ((vac, dbl), (dbl, vac)):
                for j, (k, _) in adj[a].items():
                    if j != b and e[k] == 0:
                        targets[k].add(x)
        for k, goals in enumerate(targets):
            routes = depths(reverse, goals)
            if len(routes) < len(states):
                fixed[k] = None
            elif fixed[k] is not None:
                fixed[k] = max(fixed[k], max(routes.values()))
            if k == target:
                assert len(routes) == len(states)
                counts.update(routes.values())
        for h in range(20):
            goals = set().union(*(targets[k] for k, _ in adj[h].values()))
            routes = depths(reverse, goals)
            assert len(routes) == len(states)
            any_edge[h] = max(any_edge[h], max(routes.values()))
            if h not in live:
                own[h].append([c, d])
    assert n_cases == 48 and total == 1504 and sum(counts.values()) == total
    assert fixed[target] == 6 and max(any_edge) == 6 and all(own)
    assert second.threshold(dist, 2, 11) == 1 and second.threshold(dist, 3, 11) == 2
    witness = prefix(graph, 3)
    assert witness == prefix(graph, 2)
    return dict(
        unfinished=n_cases,
        finished=306 - n_cases,
        one_pair_ledgers=total,
        depth_counts_10_11=[counts[d] for d in range(7)],
        fixed_contacts=[
            [a, b, n] for (a, b), n in zip(pairs, fixed, strict=True) if n is not None
        ],
        any_contact_depth_by_home=any_edge,
        own_load_misses_by_home=own,
        shared_prefix_10_11=witness,
    )


def verify():
    result = collect()
    if json.loads(RECEIPT.read_text()) != result:
        raise ValueError("Remaining-pair listener comparison changed")
    return result


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
