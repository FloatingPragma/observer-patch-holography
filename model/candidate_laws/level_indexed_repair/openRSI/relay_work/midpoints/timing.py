"""Exact witnesses for the signed orders recovered by verify.py.

All dates in this file are hypothetical. A launch or a receipt can tie
another local event. No service index enters the data reader.
"""

from collections import deque


def circuit(graph, arrows):
    """Shortest simple directed cycle avoiding every two-door station."""
    def first(start):
        seen = {start}
        queue = deque([[start]])
        while queue:
            path = queue.popleft()
            for v in sorted(arrows[path[-1]]):
                if v == start:
                    return path
                if len(graph[v]) == 3 and v not in seen:
                    seen.add(v)
                    queue.append(path + [v])
        return None

    return min((p for u in graph if len(graph[u]) == 3 and (p := first(u))),
               key=lambda p: (len(p), p))


def slots(first, second, width):
    """Two rotations in half units, centred to minimise the largest shift."""
    t = first.index(second[0])
    assert 0 < t < len(first) and second == first[t:] + first[:t]
    return ({v: width*(2*j+len(first)-2*t) for j, v in enumerate(first)},
            {v: width*2*j for j, v in enumerate(second)})


def sensitivity(graph, orders, reversed_orders, arrows, doors, rev_doors, issue, receipt):
    """A closed walk lower bound and a matching full graph assignment."""
    cycle = circuit(graph, arrows)
    n = len(cycle)
    assert n >= 4
    lower = 0
    for i, u in enumerate(cycle):
        pred, succ = cycle[i-1], cycle[(i+1) % n]
        assert u in arrows[pred] and succ in arrows[u]
        for rows, opposite, width in ((orders, reversed_orders, receipt),
                                      (doors, rev_doors, issue)):
            x = rows[u].index(succ) - rows[u].index(pred)
            y = opposite[u].index(pred) - opposite[u].index(succ)
            assert x > 0 and y > 0 and x+y == 3
            lower += width*(x+y)

    send, take = {}, {}
    for u, row in orders.items():
        p = len(row) - len(arrows[u])
        assert reversed_orders[u] == row[p:] + row[:p]
        take[u] = slots(row, reversed_orders[u], receipt)
        send[u] = slots(doors[u], rev_doors[u], issue)
    # Half units throughout. Translate each set of slots into disjoint windows.
    step = 10*(issue + receipt + 1)
    tables = []
    for side in range(2):
        durations = {}
        for u, adj in graph.items():
            for v in adj:
                d = step + take[v][side][u] - send[u][side][v]
                assert step//2 < d < 2*step
                durations[u, v] = d
        tables.append(durations)
    a, b = tables
    edges = list(zip(cycle, cycle[1:] + cycle[:1]))

    def skew(table):
        return sum(table[u, v]-table[v, u] for u, v in edges)

    assert skew(b) - skew(a) == 2*lower == 6*n*(issue+receipt)
    assert max(abs(a[e] - b[e]) for e in a) == 3*(issue+receipt)
    return cycle


def calendars(graph, count):
    """Two incompatible interval ratios and a drift invisible to circulation."""
    schedules = (list(range(0, 20*count, 20)), [20*j*j for j in range(count)])
    assert count >= 3
    for centres in schedules:
        for drift in (False, True):
            previous = {}
            elapsed = {}
            for k, t in enumerate(centres):
                dates = {}
                for u in graph:
                    shift = int(drift and u == 0 and k == 1)
                    half = -2 if u % 2 else 6
                    s, r = t + shift - half, t + shift + half
                    assert min(s, r) > previous.get(u, -100)
                    previous[u] = max(s, r)
                    dates[u] = s, r
                    if k == 1:
                        elapsed[u] = (s+r)//2 - centres[0]
                for u, neighbours in graph.items():
                    for v in neighbours:
                        f = dates[v][1] - dates[u][0]
                        b = dates[u][1] - dates[v][0]
                        assert min(f, b) > 0 and f+b == 8
                        assert f-b == sum(dates[v]) - sum(dates[u])
                        if not drift:
                            assert f == b
            assert len(set(elapsed.values())) == 1 + drift
