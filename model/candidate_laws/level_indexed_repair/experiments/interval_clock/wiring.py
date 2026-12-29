"""Enrol the instrument on a declared roster, before looking at any clock."""

from collections import deque
from itertools import combinations, product


def distances(graph, start, radius=None):
    todo = deque([start])
    seen = {start: 0}
    while todo:
        u = todo.popleft()
        if seen[u] == radius:
            continue
        for v in graph[u]:
            if v in graph and v not in seen:
                todo.append(v)
                seen[v] = seen[u] + 1
    return seen


def regular(graph, start):
    """Last consecutive ring with 3j stations. Check up to the test radius."""
    last, seen = {start}, {start}
    for r in range(1, 13):
        last = {v for u in last for v in graph[u] if v in graph and v not in seen}
        if len(last) != 3*r:
            return r-1
        seen.update(last)
    return 12


def clearance(graph):
    boundary = [u for u, row in graph.items() if any(v not in graph for v in row)]
    dist = {u: 1 for u in boundary}
    todo = deque(boundary)
    while todo:
        u = todo.popleft()
        for v in graph[u]:
            if v in graph and v not in dist:
                todo.append(v)
                dist[v] = dist[u] + 1
    assert dist.keys() == graph.keys()
    return dist


def arms(graph, o, d):
    dist = distances(graph, o, d)
    tips = sorted(u for u in dist if dist[u] == d)
    pairs = sorted((a, b) for b in tips for a in graph[b] if dist.get(a) == d-1)
    hops = {a: distances(graph, a, 2*d-1) for a, _ in pairs}
    for triplet in combinations(pairs, 3):
        if not all(hops[a].get(other) == 2*d-1
                   for a, b in triplet for _, other in triplet if b != other):
            continue
        if len({b for a, b in triplet}) != 3:
            continue
        for cs in product(*(sorted(c for c in graph[a] if dist.get(c) == d-2)
                            for a, b in triplet)):
            if len(set(cs)) == 3:
                return [[a, b, c] for (a, b), c in zip(triplet, cs, strict=True)]


def mount(graph):
    margin = clearance(graph)
    candidates = sorted((regular(graph, u), margin[u], -u)
                        for u in graph if u % 2 == 0)
    for d in (5, 3):
        for size, space, minus_o in reversed(candidates):
            o = -minus_o
            table = arms(graph, o, d)
            if table:
                return dict(origin=o, regular=size, clearance=space, arms=table, d=d)
    raise ValueError("Neither arm layout exists")


def links(mounting):
    o, table, d = (mounting[k] for k in ("origin", "arms", "d"))
    for a, b, c in table:
        yield o, b, d
        yield o, c, d-2
        yield a, c, 1
        for _, other, _ in table:
            yield a, other, 1 if b == other else 2*d-1
