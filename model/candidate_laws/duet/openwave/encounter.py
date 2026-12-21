"""Every possible first meeting at minimum reserve, on the complete L0 contact graph."""

from collections import Counter, deque
import json
from pathlib import Path

import numpy as np

from .. import candidate as law
from ..receipts import same

RECEIPT = Path(__file__).with_suffix(".json")


def shortest_paths(neighbours, origin):
    """Retain multiplicities of shortest walks. They specify different final edge records."""
    distances = {origin: 0}
    pending = deque([(origin,)])
    while pending:
        path = pending.popleft()
        for j in neighbours[path[-1]]:
            if distances.setdefault(j, len(path)) == len(path):
                pending.append(path + (j,))
                yield path + (j,)
    assert len(distances) == 20 and max(distances.values()) == 5


def handoff(sim, edges, i, j):
    key = tuple(sorted((i, j)))
    a, b = sim.load[list(key)]
    assert sim.load[i] != 1 and sim.load[j] == 1
    offer = law.Opportunity("load", edges[key], int(a < b))
    record = sim.apply(offer)
    assert record["outcome"] == "odd" and sim.load[i] == 1 and sim.load[j] != 1


def witness(graph, edges, path, split):
    """Move the vacancy from the left and the double from the right to the missing edge."""
    d = len(path) - 1
    loads = np.ones(20, int)
    loads[path[0]] = 0
    loads[path[-1]] = 2
    sim = law.LocalRepair(loads, *graph)
    sim.reserve2[:] = law.MINIMUM2
    walks = [path[: split + 1], path[:split:-1]]
    for walk in walks:
        sim.reserve2[walk[0]] += len(walk) - 1
        for j in walk[1:]:
            sim.reserve2[j] += 1
    sim.energy2 = sim.total()
    assert sim.energy2 == 120 + 4 + 2 * (d - 1)
    for walk in walks:
        for i, j in zip(walk[:-1], walk[1:], strict=True):
            handoff(sim, edges, i, j)
    u, v = path[split : split + 2]
    edge = edges[tuple(sorted((u, v)))]
    assert np.all(sim.reserve2 == 6) and sim.load[u] == 0 and sim.load[v] == 2
    assert sim.electric[edge] == 0 and int(sim.electric @ sim.electric) == d - 1
    assert sim.load_branch(edge, 0) == sim.load_branch(edge, 1)
    row = sim.apply(law.Opportunity("load", edge, 0))
    assert row["outcome"] == "strict" and np.all(sim.load == 1)
    assert sim.reserve2.sum() == 122 and sim.reserve2[u] == sim.reserve2[v] == 7
    assert np.max(abs(sim.cycles.T @ sim.electric)) <= 2
    expected = np.zeros(30, int)
    for i, j in zip(path[:-1], path[1:], strict=True):
        expected[edges[tuple(sorted((i, j)))]] = 1 if i < j else -1
    assert np.array_equal(sim.electric, expected)
    return tuple(int(x) for x in sim.electric)


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    graph = law.graph()
    pairs = graph[0].pair.tolist()
    edges = {tuple(pair): k for k, pair in enumerate(pairs)}
    neighbours = [sorted(a + b - h for a, b in pairs if h in (a, b)) for h in range(20)]
    # No circulation of total cost <=4. A triangle would give adjacent
    # homes a common neighbour. A square gives two common neighbours.
    for i in range(20):
        assert len(neighbours[i]) == 3
        for j in range(i):
            assert len(set(neighbours[i]) & set(neighbours[j])) <= int(j not in neighbours[i])
    stats = {str(i): Counter() for i in range(1, 6)}
    origins = set()
    terminal = set()
    for v in range(20):
        for path in shortest_paths(neighbours, v):
            d = len(path) - 1
            key = (v, path[-1])
            row = stats[str(d)]
            row["openings"] += int(key not in origins)
            origins.add(key)
            row["paths"] += 1
            for split in range(d):
                signed_edges = witness(graph, edges, path, split)
                assert (signed_edges, split) not in terminal
                terminal.add((signed_edges, split))
                row["meeting_records"] += 1
    assert len(origins) == 20 * 19
    assert all(
        (tuple(-x for x in e), int(sum(abs(x) for x in e)) - s - 1) in terminal for e, s in terminal
    )
    return dict(
        opening_pairs=len(origins),
        meeting_records=len(terminal),
        distances={d: dict(counts) for d, counts in stats.items()},
    )


def verify():
    result = collect()
    if not same(result, json.loads(RECEIPT.read_text())):
        raise ValueError("Minimum-reserve encounter changed")
    return result


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
