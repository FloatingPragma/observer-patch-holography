"""Recover signed unit passages with payments to a third observer."""

from collections import deque
from copy import deepcopy
import json
from math import exp, prod
from pathlib import Path

import numpy as np

from .. import candidate as d
from ..quantum.instrument import Branch, event
from ..receipts import same

RECEIPT = Path(__file__).with_suffix(".json")
RING = (0, 1, 2, 9, 18, 13, 12, 11, 16, 6)
OUT = dict(zip(RING, (4, 5, 3, 19, 8, 14, 17, 10, 7, 15), strict=True))
PEER = {4: 7, 5: 15, 3: 8, 19: 5, 8: 17, 14: 19, 17: 8, 10: 15, 7: 4, 15: 10}


def neighbors(mesh):
    adj = [set() for _ in range(20)]
    for i, j in mesh.pair.tolist():
        adj[i].add(j)
        adj[j].add(i)
    return adj


def routes(adj, start, omit):
    paths = {start: [start]}
    queue = deque([start])
    while queue:
        i = queue.popleft()
        for j in sorted(adj[i] - omit - paths.keys()):
            paths[j] = paths[i] + [j]
            queue.append(j)
    return paths


def max_distance(adj):
    worst = 0
    for b in range(20):
        for j in range(b):
            for k in set(range(20)) - {b, j}:
                paths = routes(adj, k, {b, j})
                assert len(paths) == 18
                worst = max(worst, max(map(len, paths.values())) - 1)
    assert worst == 6
    return worst


def ask(sim, op, skipped=False):
    n = len(sim.actors(op))
    if skipped:
        held, _ = sim.compare(op, Branch([1] + [0] * (n - 1)))
        assert held["outcome"] == "waiting" and held["before"] == held["after"]
    return sim.compare(op, Branch([0] * n))[0]


def load(sim, i, j, sign, skipped=False):
    op = event(sim, sorted((i, j)), int((j < i) == (sign > 0)))
    return ask(sim, op, skipped)


def receive(sim, i, r, skipped=False):
    """Read the reserve change only at the recipient of a completed offer."""
    op = event(sim, sorted((i, r)), int(i > r), "reserve")
    row = ask(sim, op, skipped)
    ix = sim.actors(op).index(r)
    gain = row["after"]["reserve2"][ix] - row["before"]["reserve2"][ix]
    assert gain in (0, 1)
    return gain


def opening(graph, step, source, probe, k, b, compact=True, extra=False):
    loads = np.ones(20, int)
    loads[k], loads[b] = 1 + probe, 1 - probe
    for n, h in enumerate(RING):
        loads[h] += source * (-1) ** n
    sim = d.ExponentialRepair(loads, *graph)
    sim.hands[:] = np.eye(5)[4]
    if compact:
        sim.reserve2[:] = 6
        sim.reserve2[list(RING)] = 7
        sim.reserve2[k] += int(extra)
        sim.energy2 = sim.total()
    for n in range(0, 10, 2):
        i, j = RING[n], RING[(n + step) % 10]
        assert load(sim, i, j, source)["outcome"] == "strict"
    if compact:
        for i, r in OUT.items():
            assert receive(sim, i, r) == 1
        assert np.all(np.delete(sim.reserve2, k) == 7) and sim.reserve2[k] == 7 + extra
    return sim


def clock(sim, r, partner, k, arrival):
    """Record first-answer probabilities on each continuation before any retries."""
    def rates(state):
        op = event(state, sorted((r, partner)), int(r > partner), "reserve")
        _, reports = deepcopy(state).compare(op, Branch((0, 0)))
        by_home = {a["home"]: a["probabilities"][0] for a in reports}
        return [float(by_home[h]) for h in (r, partner)]

    drained = deepcopy(sim)
    for _ in range(2 * arrival):
        assert receive(drained, r, k) == 1
    blank = rates(drained)
    p = exp((d.GAMMA - 3.5) / 16)
    np.testing.assert_allclose(blank, [p, p], atol=1e-12, rtol=0)
    splits = []
    branch = deepcopy(sim)
    for n in range(1 + 2 * arrival):
        if n:
            assert receive(branch, r, partner) == 1
        observed = rates(branch)
        predicted = [p * exp(-(2 * arrival - n) / 32), p * exp(-n / 32)]
        np.testing.assert_allclose(observed, predicted, atol=1e-12, rtol=0)
        ratio = prod(observed) / prod(blank)
        assert abs(ratio - exp(-arrival / 16)) < 1e-12
        splits.append(dict(moved=n, ready=observed, joint_ratio=ratio))
    return dict(pair=[r, partner], blank=blank, splits=splits)


def small(graph, step, source, probe, i, j, skipped=False):
    k = OUT[i]
    b = OUT[RING[(RING.index(i) + 4) % 10]]
    r = PEER[k]
    sim = opening(graph, step, source, probe, k, b)
    assert load(sim, k, i, probe)["outcome"] == "odd"
    load(sim, i, j, probe, skipped)
    seen = []
    for _ in range(3):
        receive(sim, i, k)
        seen.append(receive(sim, k, r, skipped))
    assert seen in ([1, 1, 0], [0, 0, 0])
    record = dict(start=k, opposite=b, detector=r, paid=seen)
    if i in (1, 12):
        partner = 10 if i == 1 else 3
        record["clock"] = clock(sim, r, partner, k, seen[0])
    return record


def face(graph, step, probe):
    sim = opening(graph, step, 1, probe, 3, 10, extra=True)
    for i, j in ((3, 4), (4, 0)):
        assert load(sim, i, j, probe)["outcome"] == "odd"
    op = d.Opportunity("face", 0, sim.face_homes[0].index(3))
    ask(sim, op)
    seen = [receive(sim, 3, 8) for _ in range(3)]
    assert seen in ([1, 1, 0], [0, 0, 0])
    return seen


def ledger(sim):
    # Audit restoration only. Neither the decoder nor the schedule reads this.
    return (sim.load.tolist(), sim.electric.tolist(), sim.reserve2.tolist())


def trial(sim, adj, probe, i, j):
    """Route, test, reverse. Both probes live on the same ledger."""
    k, b = (5, 14) if probe == 1 else (14, 5)
    path = routes(adj, k, {b, j})[i]
    start = ledger(sim)
    for a, c in zip(path, path[1:]):
        assert load(sim, a, c, probe)["outcome"] == "odd"

    # Separate prediction check at full funding before the controlled drain.
    funded = deepcopy(sim)
    r = path[-2]
    drain = [receive(sim, i, r) for _ in range(40)]
    assert drain[-1] == 0
    load(sim, i, j, probe)
    paid = receive(sim, i, r)
    if paid:
        assert receive(sim, r, i) == 1
        assert load(sim, j, i, probe)["outcome"] == "odd"
    for _ in range(sum(drain)):
        assert receive(sim, r, i) == 1
    for a, c in zip(path[::-1], path[-2::-1]):
        assert load(sim, a, c, probe)["outcome"] == "odd"
    assert ledger(sim) == start

    row = load(funded, i, j, probe)
    assert row["outcome"] == "odd"
    cost2 = sum(row["before"]["reserve2"]) - sum(row["after"]["reserve2"])
    return dict(path=path, paid=paid, drained=sum(drain), funded_cost=cost2 / 2)


def collect():
    graph = d.graph()
    adj = neighbors(graph[0])
    arms = {}
    for step, label in [(-1, "P"), (1, "S")]:
        sim = opening(graph, step, 1, 1, 5, 14, compact=False)
        recovered = np.zeros(30, int)
        panel = []
        for n, i in enumerate(RING):
            j = RING[(n + 1) % 10]
            plus = trial(sim, adj, 1, i, j)
            minus = trial(sim, adj, -1, i, j)
            x = minus["paid"] - plus["paid"]
            assert plus["funded_cost"] == 1 + 2 * x
            assert minus["funded_cost"] == 1 - 2 * x
            idx = sim.mesh.pair.tolist().index(sorted((i, j)))
            recovered[idx] = x if j < i else -x
            small_tests = []
            for source in (1, -1):
                for probe in (1, -1):
                    obs = small(graph, step, source, probe, i, j, skipped=source < 0)
                    assert sum(obs["paid"]) == 2 * int(probe * source * x == -1)
                    small_tests.append(obs)
            panel.append(dict(edge=[i, j], plus=plus, minus=minus, signed=x, relay=small_tests))
        assert sum(abs(recovered)) == 5
        np.testing.assert_array_equal(sim.divergence @ recovered, sim.load - sim.initial)
        np.testing.assert_array_equal(recovered, sim.electric)
        curls = sim.cycles.T @ recovered
        incidence = abs(sim.cycles.T) @ abs(recovered)
        held = [face(graph, step, t) for t in (1, -1)]
        assert sorted(held) == [[0, 0, 0], [1, 1, 0]]
        arms[label] = dict(edges=panel, curl=curls.tolist(), incidence=incidence.tolist(), face=held)
    p, s = arms["P"], arms["S"]
    assert p["incidence"] == s["incidence"] == [1] * 9 + [0, 0, 1]
    assert p["curl"] == [-c for c in s["curl"]]
    assert p["face"] == s["face"][::-1]
    for n, row in enumerate(p["edges"]):
        assert abs(row["signed"]) + abs(s["edges"][n]["signed"]) == 1
        assert abs(row["signed"]) == abs(s["edges"][(n + 5) % 10]["signed"])
    return dict(max_distance=max_distance(adj), arms=arms)


def verify():
    result = collect()
    assert same(result, json.loads(RECEIPT.read_text()))
    return result


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
