"""Verify the comparison chart from the supplied local contact lists."""

from collections import deque


def shell(point):
    i, j = point
    return max(abs(i), abs(j), abs(i + j))


def neighbors(point):
    i, j = point
    return {
        (i + di, j + dj)
        for di, dj in ((1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1))
    }


def stencil(adj, u):
    sink = len(adj) - 1
    if sink in adj[u] or any(sink in adj[v] for v in adj[u]):
        return None
    around = [w for v in adj[u] for w in adj[v] if w != u]
    assert len(around) == 6 and len(set(around)) == 6
    return set(around)


def chart(adj, root, radius):
    """Grow through triangles. Only vertices strictly inside need a full star."""
    if radius < 2:
        raise ValueError("Use a regular comparison patch of radius at least two")
    start = (0, 0)
    sites = {start: root}
    positions = {root: start}
    seed = sorted(x for x in adj[min(adj[root])] if x != root)
    for x, p in zip(seed, ((1, 0), (0, 1)), strict=True):
        sites[p] = x
        positions[x] = p
    work = deque([(start, (1, 0)), (start, (0, 1)), ((1, 0), (0, 1))])
    done = set()
    while work:
        p, q = work.popleft()
        pair = frozenset((p, q))
        if pair in done or max(shell(p), shell(q)) >= radius:
            continue
        done.add(pair)
        a, b = sites[p], sites[q]
        left = neighbors(p) & neighbors(q)
        right = stencil(adj, a) & stencil(adj, b)
        assert len(left) == len(right) == 2 and any(l in sites for l in left)
        for l in left & sites.keys():
            right.remove(sites[l])
        for l in left - sites.keys():
            x = right.pop()
            assert x not in positions
            sites[l] = x
            positions[x] = l
        for l in left:
            work.extend([(p, l), (q, l)])
    for p, x in list(sites.items()):
        if shell(p) >= radius:
            continue
        star = stencil(adj, x)
        assert star is not None
        missing = neighbors(p) - sites.keys()
        if missing:
            assert len(missing) == 1
            rest = star - positions.keys()
            assert len(rest) == 1
            loc, u = missing.pop(), rest.pop()
            sites[loc] = u
            positions[u] = loc
        assert {sites[e] for e in neighbors(p)} == star
    assert len(positions) == len(sites) == 1 + 3 * radius * (radius + 1)
    return positions


def modes(loc):
    i, j = loc
    return 2 if (i - j) % 3 == 0 else -1, 1 if i % 2 == 0 else -1
