"""Extremal local spreads allowed by one unit of directional error."""

from collections import deque


def distances(orders, station):
    # At (u,v) the value is S + R for contact uv at u.
    # An arrow from x to y bounds value(y) by value(x) plus its cost.
    origin = (station, orders[station][0])
    todo = deque([origin])
    costs = {origin: 0}
    while todo:
        u, v = todo.popleft()
        i = orders[u].index(v)
        if i:
            lower = (u, orders[u][i-1])
            if costs.get(lower, float("inf")) > costs[u, v]:
                costs[lower] = costs[u, v]
                todo.appendleft(lower)
        if costs.get((v, u), float("inf")) > costs[u, v]+1:
            costs[v, u] = costs[u, v]+1
            todo.append((v, u))
    return costs


def sharp(orders):
    result = {}
    for station, row in orders.items():
        witness = distances(orders, station)
        # Verify the simultaneous upper and lower certificates directly.
        for u, adj in orders.items():
            values = [witness[u, v] for v in adj]
            assert values == sorted(values)
            assert all(abs(witness[u, v] - witness[v, u]) <= 1 for v in adj)
        assert witness[station, row[0]] == 0
        result[station] = witness[station, row[-1]]
    return result


def control(near, sink):
    """Choose one global ordering of contacts consistent with cyclic doors."""
    adj = {u: set(row) - {sink} for u, row in near.items()}
    root = min(u for u, row in adj.items() if len(row) == 2)
    order = [root]
    seen = {root}
    for u in order:
        for v in sorted(adj[u] - seen):
            order.append(v)
            seen.add(v)
    assert seen == adj.keys()

    edges = []
    result = {}
    for u in reversed(order):
        row = near[u]
        for j in range(3):
            doors = row[j:] + row[:j]
            contacts = [tuple(sorted((u, v))) for v in doors if v != sink]
            old = [edges.index(e) for e in contacts if e in edges]
            if old != sorted(old):
                continue
            result[u] = (j, [v for v in doors if v != sink])
            start = 0
            for edge in contacts:
                if edge not in edges:
                    edges.insert(start, edge)
                start = edges.index(edge) + 1
            break
        assert u in result
    for u, (_, row) in result.items():
        ranks = [edges.index(tuple(sorted((u, v)))) for v in row]
        assert ranks == sorted(set(ranks))
    return result, edges
