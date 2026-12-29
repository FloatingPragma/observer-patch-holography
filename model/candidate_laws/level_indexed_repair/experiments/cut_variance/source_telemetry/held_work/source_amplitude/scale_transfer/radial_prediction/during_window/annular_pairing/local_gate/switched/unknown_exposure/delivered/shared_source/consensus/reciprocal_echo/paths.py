"""Choose the two disjoint routes solely from the contact record."""

from collections import deque


def shortest(sites, u, v, blocked=()):
    queue = deque([(u,)])
    seen = {u, *blocked}
    while queue:
        path = queue.popleft()
        for h in sorted(sites[path[-1]]["near"]):
            if h == v:
                return (*path, v)
            if h in sites and h not in seen:
                seen.add(h)
                queue.append((*path, h))
    raise ValueError("No route")


def route(sites, target, reciprocal):
    short = shortest(sites, 43, target)
    long = shortest(sites, target, 43, short[1:-1])
    if reciprocal:
        short, long = short[::-1], long[::-1]
    path = short + long[1:]
    assert path.count(path[0]) == 2 and len(set(path)) == len(path) - 1
    tip = short[-1]
    (helper,) = set(sites[tip]["near"]) - {short[-2], long[1]}
    assert helper not in path and path[0] not in sites[helper]["near"]
    return path, tip, helper
