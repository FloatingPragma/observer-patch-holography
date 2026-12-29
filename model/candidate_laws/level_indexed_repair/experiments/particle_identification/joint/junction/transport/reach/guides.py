"""Prescribed contacts for a launch at a vacancy, independent of the service code."""

from collections import deque


def guides(weights, contacts, working):
    """Pairs (S, T) with the second path from S to the junction J."""
    for s in sorted(weights):
        for j in contacts(s):
            if not working(j):
                continue
            for t in contacts(j):
                if weights[s] + weights.get(t, 0) != 3:
                    continue
                route = alternate(s, j, weights, contacts, working)
                if route:
                    yield s, t, route


def alternate(s, j, weights, contacts, working):
    queue = deque([(s,)])
    seen = {s}
    while queue:
        path = queue.popleft()
        for v in contacts(path[-1]):
            if v == j:
                if len(path) > 1:
                    assert len(path) in (5, 11)
                    return path + (v,)
            elif len(path) < 11 and v not in seen and v not in weights and working(v):
                seen.add(v)
                queue.append(path + (v,))


def targets(t, path, contacts, working):
    s, k, j = path[0], path[1], path[-1]
    first = j if next_after(s, j, contacts) == k else k
    witness = next(v for v in contacts(t) if v != j and working(v))
    return {**dict(zip(path[1:], path[2:])), s: first, j: s, t: witness}


def next_after(u, v, contacts):
    doors = contacts(u)
    return doors[(doors.index(v) + 1) % 3]
