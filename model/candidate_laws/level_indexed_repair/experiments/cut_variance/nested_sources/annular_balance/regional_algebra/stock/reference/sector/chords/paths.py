"""Register contact-only routes without access to a source setting or its outcome."""

from collections import deque
from itertools import combinations


def reachable(sites, start, allowed, goal=None):
    parent = {start: None}
    queue = deque([start])
    while queue:
        u = queue.popleft()
        if u == goal:
            path = []
            while u is not None:
                path.append(u)
                u = parent[u]
            return path[::-1]
        for v in sorted(sites[u]["near"]):
            if v not in parent and v in sites and allowed(u, v):
                parent[v] = u
                queue.append(v)
    return [] if goal is not None else parent


def register(sites, rays):
    dist = {0: 0}
    q = deque([0])
    while q:
        u = q.popleft()
        if dist[u] == 8:
            continue
        for v in sites[u]["near"]:
            if v in sites and v not in dist:
                dist[v] = dist[u] + 1
                q.append(v)
    measures = {}
    for r in (3, 4, 5):
        for i, j in combinations(range(3), 2):
            a, b = rays[i][r], rays[j][r]
            pa, pb = rays[i][r - 1], rays[j][r - 1]
            barred = {frozenset((a, pa)), frozenset((b, pb))}
            path = reachable(
                sites,
                a,
                lambda u, v: v != 0 and v in dist and frozenset((u, v)) not in barred,
                b,
            )
            name = f"{r}/{i}-{j}"
            if not path:
                measures[name] = dict(path=[], reason="no route")
                continue

            def pool(h, prev, other):
                return [
                    v
                    for v in dict.fromkeys([prev, *sites[h]["near"]])
                    if v in sites and v not in path and v not in sites[other]["near"]
                ]

            clocks = next(
                ([x, y] for x in pool(a, pa, b) for y in pool(b, pb, a) if x != y), None
            )
            if clocks is None:
                measures[name] = dict(path=path, reason="no clock pair")
                continue
            measures[name] = dict(
                path=path,
                clockPayers=clocks,
                parents=[pa, pb],
                depthRange=[min(dist[h] for h in path), max(dist[h] for h in path)],
                radialDoors=[sites[a]["near"].index(pa), sites[b]["near"].index(pb)],
                chordDoors=[
                    sites[a]["near"].index(path[1]),
                    sites[b]["near"].index(path[-2]),
                ],
            )
    return measures
