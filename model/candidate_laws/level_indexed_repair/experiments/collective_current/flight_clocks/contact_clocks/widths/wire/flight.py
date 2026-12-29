"""What can half-return times identify with one unknown dwell at each station?"""

from collections import Counter, deque
from pathlib import Path
import runpy

tickets = runpy.run_path(str(Path(__file__).with_name("tickets.py")))
clock = tickets["clock"]


def edge(u, v):
    return min(u, v), max(u, v)


def returns():
    """Find both directions of every comparison in the original receipts."""
    direct = Counter()
    for _, sites in clock["records"]():
        adj = tickets["network"](sites)
        for (u, v, n), arcs in adj.items():
            for mid, _, sign in arcs:
                if sign != 1 or mid[:2] != (v, u):
                    continue
                for end, _, direction in adj[mid]:
                    if direction == 1 and end[:2] == (u, v):
                        assert end[2] == n + 1
                        direct[u, v] += 1
    return direct


def survey(sites):
    """Orient the tree from 0, checking connectedness and the two colours."""
    graph = {h: {p for p in near if p in sites} for h, (near, _, _) in sites.items()}
    assert all(h in graph[p] for h in graph for p in graph[h])
    parent = {0: None}
    colour = {0: 1}
    queue = deque([0])
    while queue:
        h = queue.popleft()
        for v in sorted(graph[h]):
            if v not in parent:
                parent[v] = h
                colour[v] = -colour[h]
                queue.append(v)
            assert colour[v] == -colour[h]
    assert parent.keys() == sites.keys()
    edges = {edge(h, v) for h in graph for v in graph[h]}
    return parent, edges


def infer(parent, edges, known, origin=0):
    """Recover every sum of two endpoint dwells from the tree sums only."""
    dwell = {0: origin}
    for v, u in parent.items():
        if u is not None:
            dwell[v] = known[edge(u, v)] - dwell[u]
    return {(u, v): dwell[u] + dwell[v] for u, v in edges}


def audit():
    _, sites = next(clock["records"]())
    parent, edges = survey(sites)
    found = returns()
    assert set(found) == edges | {(v, u) for u, v in edges}
    tree = {edge(u, v) for v, u in parent.items() if u is not None}
    # Units chosen just for exact integer witnesses. One half-return is 32.
    uniform = {h: 8 for h in sites}
    changed = {**uniform, 0: 24}
    for b in (uniform, changed, {h: 2 * (1 + h % 15) for h in sites}):
        f = {(u, v): 32 - (b[u] + b[v]) // 2 for u, v in edges}
        known = {e: 64 - 2 * f[e] for e in tree}
        expected = {(u, v): b[u] + b[v] for u, v in edges}
        assert infer(parent, edges, known) == infer(parent, edges, known, 2) == expected
        for (u, v), travel in f.items():
            assert 0 < travel and 2 * travel + b[u] + b[v] == 64
            assert travel + b[v] == 32 + b[v] // 2 - b[u] // 2
    # A shift on one contact must violate at least one compatibility equation.
    visible = set()
    for e in edges:
        data = {a: int(a == e) for a in edges}
        if infer(parent, edges, {a: data[a] for a in tree}) != data:
            visible.add(e)
    ring = (0, 3, 12, 15, 10, 1, 2, 7, 8, 5, 0)
    assert all(edge(u, v) in visible for u, v in zip(ring, ring[1:]))
    return len(edges), len(tree), len(edges - tree), len(visible), min(found.values())


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(audit())
