"""Use the opening roster for placement only. No measured dates enter here."""

from collections import deque
from itertools import combinations


def distances(graph, u, radius):
    todo = deque([u])
    dist = {u: 0}
    while todo:
        v = todo.popleft()
        if dist[v] < radius:
            for w in graph[v]:
                if w in graph and w not in dist:
                    dist[w] = dist[v]+1
                    todo.append(w)
    return dist


def choose(graph, origin, radius=2):
    extent = distances(graph, origin, 4*radius)
    panel = sorted(u for u, r in extent.items() if r % 2 == 0 and r <= 2*radius)
    assert len(panel) == 1+3*radius*(radius+1)
    border = sorted(u for u, r in extent.items() if r == 4*radius)
    # Choose sources over the middle of a side. On the roster each has
    # a unique nearest point of the inner ring only at a corner, so
    # instead require its nearest points to be the entire facing side.
    maps = {u: distances(graph, u, 6*radius) for u in border}
    beacons = [u for u in border if sum(maps[u].get(v) == 2*radius
                                        for v in panel) == radius+1]
    fits = [p for p in combinations(beacons, 3)
            if all(maps[u].get(v) == 6*radius for u, v in combinations(p, 2))]
    if not fits:
        raise ValueError((origin, panel, beacons))
    return panel, list(fits[0])


def opposite(graph, centre, panel, anchors):
    ring = distances(graph, centre, 8)
    remaining = [v for v, d in ring.items() if d == 8 and v not in anchors and
                 sum(distances(graph, v, 4).get(u) == 4 for u in panel) == 3]
    answer = []
    for beacon in anchors:
        dist = distances(graph, beacon, 16)
        station, = [v for v in remaining if dist.get(v) == 16]
        answer.append(station)
    assert len(set(answer)) == 3
    return answer
