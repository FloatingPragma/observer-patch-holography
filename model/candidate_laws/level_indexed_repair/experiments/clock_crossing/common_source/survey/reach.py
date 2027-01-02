"""Bounds before seeing a single outgoing hand, from the recovered operator."""


def complete(graph, load, starts, last):
    """First 'last' exchanges. Count a full visit only when forced by balance."""
    issued = [0]*len(graph)
    forced = [set()]
    for n in range(1, last+1):
        active = starts if n % 2 else set(range(len(graph)))-starts
        assert all(v not in active for u in active for v in graph[u])
        full = set()
        for u in active:
            incoming = sum(issued[v]//3 for v in graph[u])
            issued[u] = min(issued[u]+3, load[u]+incoming)
            if issued[u] == 3*((n+1)//2):
                full.add(u)
        forced.append(full)
    return forced


def covered(graph, busy, start, end, first, steps):
    """Can a mark cross this separation using only guaranteed full issues?"""
    frontier = {start}
    for t in range(first+1, first+steps+1):
        frontier = {v for u in frontier & busy[t] for v in graph[u]}
    return end in frontier


def predict(plan, load, starts, require_close=False):
    graph = plan["graph"]
    busy = complete(graph, load, starts, 18)
    truth = set()
    for u, row in enumerate(plan["distance"]):
        for j in (1, 2, 3):
            first = 2*j-int(u not in starts)
            if not set(graph[u]) <= busy[first]:
                continue
            for v, d in enumerate(row):
                if require_close and not set(graph[u]) <= busy[first+2*d]:
                    continue
                if u != v and u in busy[first+2*d-1] and (
                    covered(graph, busy, u, v, first, d) and
                    covered(graph, busy, v, u, first+d, d)
                ):
                    truth.add((u, v, j))
    return truth


def check(plan, load, starts, pressure):
    graph = plan["graph"]
    busy = complete(graph, load, starts, 18)
    first = {u for u in starts if len(graph[u]) == 2}
    assert len(first) == 3
    assert all(len(set(row) & first) <= 1 for row in graph)
    assert all(not set(row) & first for row in graph if len(row) == 2)
    for n in range(1, 19):
        active = starts if n % 2 else set(range(len(graph)))-starts
        short = first if n % 2 and n > 2*(pressure+1) else set()
        assert busy[n] == active-short
    for u, row in enumerate(plan["distance"]):
        for v, d in enumerate(row):
            if not d:
                continue
            for j in (1, 2, 3):
                start = 2*j-int(u not in starts)
                assert covered(graph, busy, u, v, start, d)
                assert covered(graph, busy, v, u, start+d, d)


def certify(plan):
    sides = [{i for i, d in enumerate(plan["distance"][0]) if d % 2 == k} for k in (0, 1)]
    graph = plan["graph"]
    for starts in sides:
        for p in (6, 7, 8):
            check(plan, [3+p*(3-len(row)) for row in graph], starts, p)
        assert all(len(g) == len(starts) for g in complete(graph, [12]*len(graph), starts, 18)[1:])
    a, b = [predict(plan, [3]*len(graph), side) for side in sides]
    assert len(a) == len(b) == 1983 and len(a & b) == 1560
    x, y = [predict(plan, [3]*len(graph), side, True) for side in sides]
    assert len(x) == len(y) == 1413 and len(x & y) == 912
    assert x <= a and y <= b
    return a & b, x & y
