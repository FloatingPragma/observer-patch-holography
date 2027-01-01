"""Enrol the paths from the contact roster before reading any journal."""

from collections import deque
from itertools import combinations


CASES = {
    "whole": (3, 2302, False, 4),
    "reverse": (3, 2302, True, 4),
    "patch": (202, 1338, False, 4),
    "thin": (3, 2302, False, 2),
}


def routes(graph, source, limit):
    paths = {source: [source]}
    todo = deque([source])
    while todo:
        u = todo.popleft()
        if len(paths[u]) > limit:
            continue
        for v in sorted(graph[u]):
            if v in graph and v not in paths:
                paths[v] = paths[u]+[v]
                todo.append(v)
    return paths


def enrol(graph, origin):
    arms = routes(graph, origin, 7)
    tips = sorted(u for u, path in arms.items() if len(path) == 8)
    short = {u: routes(graph, u, 13) for u in tips}
    choices = [arms[u][:0:-1] + arms[v] for u, v in combinations(tips, 2)
               if v not in short[u]]
    return list(min(((a, b) for a, b in combinations(choices, 2)
                     if len({a[0], a[-1], b[0], b[-1]}) == 4),
                    key=lambda lines: len(set(lines[0]) & set(lines[1]))))
