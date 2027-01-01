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


def measure(graph, intake, walks):
    """Check that the incidence paths improve or attain the directed walk bound."""
    limits = sharp(intake)
    assert limits.keys() == graph.keys()
    assert all(0 < n <= walks[u] for u, n in limits.items())
    print("worst spread", max(limits.values()), "at 0", limits[0])


def read_control(item, control_row, forecast, match):
    level, _, sink, writers, raw_layout, _ = item
    level2, sources, drain, _, sites = control_row
    assert (level, writers, sink) == (level2, sources, drain)
    layout = {int(u): r[:2] for u, r in sites.items()}
    books = {int(u): bytes.fromhex(r[2]) for u, r in sites.items()}
    assert sites.keys() == raw_layout.keys()
    assert all(sites[k][0] == raw_layout[k][0] for k in sites)
    transfers = match(layout, books, sink)

    near = {u: a[0] for u, a in layout.items()}
    plan, edges = control(near, sink)
    rank = {e: j for j, e in enumerate(edges)}
    scale = 4*(1+len(edges))
    count = 4 if not level else 7
    intake = {}
    for u, (door, row) in plan.items():
        assert layout[u][1] == row + [-1]*(3-len(row))
        intake[u] = row
        send = [(door+j) % 3 for j in range(3)]
        take = list(range(3, 3+len(row)))
        block = bytes(take + send if u % 2 else send + take)
        assert bytes(x % 8 for x in books[u][:len(block)*count]) == block*count

        # Give each contact a distinct centre. Insert sink issues between
        # consecutive ranks, or just beyond the corresponding extreme.
        dates = []
        for i, d in enumerate(send):
            v = near[u][d]
            if v == sink:
                t = dates[-1] + 1 if i else -1
            else:
                t = 2*rank[tuple(sorted((u, v)))]
            dates.append(t)
        assert dates[0] < dates[1] < dates[2]
        assert max(dates)-min(dates) < scale
    changes = 0
    for (u, j), (k, credit, arms) in forecast.items():
        bit = 1 << j
        row = intake[u]
        received = [(row[x % 8 - 3], x >> 3) for x in books[u] if x % 8 >= 3]
        first = next(i for i, (_, mask) in enumerate(received) if mask & bit)
        assert 1 + first//len(row) == k
        group = received[(k-1)*len(row):k*len(row)]
        assert {v for v, mask in group if mask & bit} == set(arms)
        changes += first+1 != credit
    print("other order", transfers, "transfers,", changes, "new receipt ranks")
    assert changes > 0
