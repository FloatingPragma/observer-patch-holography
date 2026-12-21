"""Can a later observer resolve a signed circuit at fixed prices and local tick counts?"""

from collections import deque
from copy import deepcopy
from itertools import product
import json
from math import exp
from pathlib import Path

import numpy as np

from .. import candidate as d
from ..quantum.instrument import Branch, event
from ..receipts import same
from .copy_work import circuit
from .loop import move

RECEIPT = Path(__file__).with_suffix(".json")


def restart(graph):
    """Finite paths from every pair to the origins and from every stable trail to blank."""
    mesh, _, cycles = graph
    links = {tuple(pair): i for i, pair in enumerate(mesh.pair.tolist())}
    adj = [sorted(a + b - h for a, b in links if h in (a, b)) for h in range(20)]
    start = (0, 13)
    distance = {start: 0}
    queue = deque([start])
    while queue:
        homes = queue.popleft()
        for a, b in (homes, homes[::-1]):
            for j in adj[a]:
                pos = tuple(sorted((j, b)))
                if j != b and pos not in distance:
                    distance[pos] = distance[homes] + 1
                    queue.append(pos)
    assert len(distance) == 190

    signs = next(s for s in product((1, -1), repeat=12) if not np.any(cycles @ s))
    c = cycles * signs
    closed = 6 * np.eye(12, dtype=int) - c.T @ c
    rings = closed @ c.T
    assert len(np.unique(rings, axis=0)) == 12 and np.all(
        abs(rings @ c).max(axis=1) == 2
    )
    lengths = []
    for ring in rings:
        # A moving double from a to b subtracts the oriented unit a -> b.
        outgoing = {
            (b, a) if ring[i] < 0 else (a, b) for (a, b), i in links.items() if ring[i]
        }
        forward = dict(outgoing)
        assert len(forward) == len(outgoing) == 10
        assert (0 in forward) == (13 in forward)
        spur = []
        if 0 in forward:
            spare = next(j for j in adj[13] if j not in forward)
            spur.append((13, spare))
            root = 0
        else:
            root = next(j for j in adj[0] if j in forward)
            spur.append((0, root))
        walk = spur.copy()
        at = root
        for _ in range(10):
            walk.append((at, forward[at]))
            at = forward[at]
        assert at == root
        walk.extend((b, a) for a, b in reversed(spur))
        field = ring.copy()
        positions = set(start)
        for a, b in walk:
            assert a in positions and b not in positions
            positions.remove(a)
            positions.add(b)
            field[links[tuple(sorted((a, b)))]] -= 1 if a < b else -1
            assert field @ field <= 11
        assert positions == set(start) and not np.any(field)
        lengths.append(len(walk))
    return dict(
        pairs=len(distance), most_moves=max(distance.values()), erasure_moves=lengths
    )


def prepare(graph, direction, halves, sign, *, single_tag=4):
    loads = np.ones(20, int)
    loads[[0, 13]] += sign
    sim = d.ExponentialRepair(loads, *graph)
    sim.hands[:] = np.eye(5)[4]
    sim.hands[[0, 13]] = np.eye(5)[3]
    ticks = np.zeros(20, int)

    def take(op, key, outcome):
        row, _ = sim.compare(op, Branch(key))
        assert row["outcome"] == outcome
        ticks[list(sim.actors(op))] += 1 - np.array(key[:2])

    path = circuit(0, direction)
    for a, b in zip(path, path[1:]):
        tag = single_tag if a in (8, 9) else 4
        take(move(sim, a, b, sign), (0, 0, 2, tag), "odd")
    assert max(abs(sim.cycles.T @ sim.electric)) == 2
    assert np.array_equal(sim.load, loads)
    # The last ring neighbour has paid twice. Keep this difference
    # in the record and balance it with one half from 6 in each arm.
    last = path[-3]
    assert sim.reserve2[last] == 36 and sim.reserve2[path[2]] == 37
    for neighbour in (15, 16):
        wait = int(neighbour != last)
        take(
            event(sim, [6, neighbour], 0, "reserve"),
            (wait, 0),
            "waiting" if wait else "transferred",
        )
    assert np.all(sim.reserve2[[6, 15, 16]] == 37)
    take(move(sim, 13, 18, sign), (0, 0, 2, 4), "odd")
    for _ in range(37 - halves):
        take(event(sim, [13, 18], 1, "reserve"), (0, 0), "transferred")
    assert sim.reserve2[18] == halves and sim.reserve2[8] == sim.reserve2[9] == 37
    assert ticks[18] == 40 - halves and ticks[8] == ticks[9] == 2
    scalar = dict(
        ticks=ticks.tolist(),
        occupied=np.abs(sim.load - 1).tolist(),
        prices2=sim.reserve2.tolist(),
        edge_squares=(sim.electric**2).tolist(),
    )
    return sim, scalar


def test_edge(sim, b, sign, blocked, bill):
    transfer = move(sim, 18, b, sign)
    probability = 0.0
    outcomes = {}
    for bit, i, j in product(range(2), repeat=3):
        op = d.Opportunity("load", transfer.index, bit)
        row, reports = deepcopy(sim).compare(op, Branch([i, j]))
        p = reports[0]["probabilities"][i] * reports[1]["probabilities"][j] / 2
        before, after = row["before"], row["after"]
        moved = before["load"] != after["load"]
        if i or j:
            assert row["outcome"] == "waiting"
        elif blocked:
            assert row["outcome"] == "insufficient_reserve"
        else:
            assert row["outcome"] == "odd"
        assert moved == (not (i or j or blocked) and bit == transfer.choice)
        if moved:
            assert (sum(before["reserve2"]) - sum(after["reserve2"])) == 2 * bill
            probability += p
        key = "moved" if moved else row["outcome"]
        outcomes[key] = outcomes.get(key, 0.0) + p
    assert abs(sum(outcomes.values()) - 1) < 1e-12
    both = exp(-d.BETA * (sum(before["reserve2"]) / 2 - 2 * d.GAMMA))
    assert abs(probability - (0 if blocked else both / 2)) < 1e-12
    return outcomes


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    graph = d.graph()
    report = dict(restart=restart(graph), comparisons=[])
    for q in (8, 9):
        reference = None
        results = []
        for sign in (1, -1):
            answers = {}
            for direction in (1, -1):
                sim, scalar = prepare(graph, direction, q, sign)
                if reference is None:
                    reference = scalar
                assert scalar == reference
                for target in (8, 9):
                    same_way = (target == 8) == (direction == 1)
                    outcomes = test_edge(
                        sim, target, sign, q == 8 and same_way, 3 if same_way else -1
                    )
                    answers[f"{direction}_to_{target}"] = outcomes
            results.append(answers)
        assert same(*results)
        report["comparisons"].append(
            dict(halves=q, common=reference, responses=results[0])
        )
    return report


def verify():
    result = collect()
    if not same(result, json.loads(RECEIPT.read_text())):
        raise ValueError("The gate after a closed circuit changed")
    return result


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
