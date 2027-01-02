from collections import deque

SIDES = ((1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1))
PANEL = ((-2, 0), (-8, 4), (-9, 0))
GO = ((0, 0), (1, 2), (2, 4), (0, 11))
BACK = ((0, 0), (2, 2), (1, 6), (0, 11))


def at(i, k):
    x, y = PANEL[i]
    return x+k, y


def norm(p):
    x, y = p
    return max(abs(x), abs(y), abs(x+y))


def distance(adj, origins):
    d = dict.fromkeys(origins, 0)
    todo = deque(d)
    while todo:
        u = todo.popleft()
        for v in adj[u]:
            if v not in d:
                d[v] = d[u]+1
                todo.append(v)
    return d


def chart(adj, origin, x, y):
    # Start with one triangle. Reflect its third corner across each edge.
    sites = {(0, 0): origin, (1, 0): x, (0, 1): y}
    todo = deque(sites)
    while todo:
        i, j = p = todo.popleft()
        for n, (a, b) in enumerate(SIDES):
            q = i+a, j+b
            if q not in sites:
                continue
            l, r = SIDES[n-1], SIDES[(n+1) % 6]
            c, d = (i+l[0], j+l[1]), (i+r[0], j+r[1])
            if d in sites:
                c, d = d, c
            if c not in sites or d in sites or norm(d) > 9:
                continue
            other = (adj[sites[p]] & adj[sites[q]]) - {sites[c]}
            if len(other) != 1:
                return None
            sites[d] = next(iter(other))
            todo.append(d)
    if len(set(sites.values())) != len(sites) or len(sites) != 271:
        return None
    return sites


def layout(adj):
    # Geometry only. Require actual shortest lengths, including outside shortcuts.
    depth = distance(adj, (v for v in adj if len(adj[v]) != 6))
    wanted = {at(i, k) for i in range(3) for k in range(12)}
    for origin in sorted(adj, key=lambda u: (-depth[u], u)):
        if depth[origin] < 9:
            break
        for x in sorted(adj[origin]):
            for y in sorted(adj[x] & adj[origin]):
                chart_map = chart(adj, origin, x, y)
                if not chart_map:
                    continue
                panel = {p: chart_map[p] for p in wanted}
                if min(panel.values()) == 0:
                    continue
                if all(all(d[v] == norm((i-a, j-b)) for (a, b), v in panel.items())
                       for (i, j), u in panel.items() for d in [distance(adj, [u])]):
                    return origin, x, y, panel
    raise ValueError("No complete survey")
