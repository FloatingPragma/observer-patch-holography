"""Forecast which last payers deliver a persistent label at first opportunity."""

from collections import defaultdict


def fronts(graph, path, distance, gap, *, timed=False):
    """Grow out from the receiver. Keep only shortest routes with a live payment."""
    cut = set()
    for i in range(1, gap+1):
        if timed or gap == distance:
            cut.add((i+distance-gap if timed else None, path[i], path[i-1]))
    tip = path[0]
    layer = {tip: (set(), 1, 0)}
    visited = {tip}
    for depth in range(1, distance+1):
        reach = defaultdict(set)
        good = defaultdict(int)
        lost = defaultdict(int)
        for u, (last, count, blocked) in layer.items():
            for v in graph[u]:
                if v not in graph or v in visited:
                    continue
                if (depth if timed else None, v, u) in cut:
                    lost[v] += count+blocked
                else:
                    good[v] += count
                    lost[v] += blocked
                    reach[v].update({v} if depth == 1 else last)
        layer = {v: (reach[v], good[v], lost[v]) for v in sorted(good.keys() | lost.keys())}
        visited.update(layer)
    return layer


def select(graph, path, distance):
    live = fronts(graph, path, distance, distance)
    full = fronts(graph, path, distance, distance-2)
    choices = {}
    for u, (_, good, blocked) in live.items():
        group = (0 if len(full[u][0]) > 1 else 1) if not good else (2 if blocked else 3)
        choices.setdefault(group, u)
    first = [choices[i] for i in sorted(choices)]
    return (first + [u for u in live if u not in first])[:5]


def challenge(graph, path, distance):
    live = fronts(graph, path, distance, distance+2, timed=True)
    lost = [u for u in live if not live[u][1]]
    assert 0 < len(lost) <= 5
    return (lost + [u for u in live if u not in lost])[:5]
