"""Check the finite inputs and grant bounds of MINIMUM.md on the paid survey."""

from itertools import combinations, combinations_with_replacement


def _connected(neighbours, omitted=()):
    seen = {0}
    todo = [0]
    while todo:
        u = todo.pop()
        for v in neighbours[u]:
            if v not in seen and (min(u, v), max(u, v)) not in omitted:
                seen.add(v)
                todo.append(v)
    return len(seen) == len(neighbours)


def check(chart):
    """Return the number of two-edge deletions checked on the augmented graph.

    A starts with 27 ready to pay 16, B with 27 ready to pay 36.
    Both have already made the six payments in the failed first delivery.
    The caller checks the actual purchases and the positive matching witness.
    """
    if not __debug__:
        raise RuntimeError("Enable assertions for the ledger checks.")
    sink = len(chart)
    assert sink == 38
    sites = range(sink)
    working = []
    for u, doors in enumerate(chart):
        assert len(doors) == len(set(doors)) == 3
        adjacent = {v for v in doors if v is not None}
        assert all(v in sites and (u ^ v) & 1 and u in chart[v] for v in adjacent)
        working.append(adjacent)
    assert _connected(working)

    # The first release uses only the five senders below. The other ready
    # doors start on their first working contact, except for the switch at 27.
    issued = {3: (0,), 0: (5,), 5: (16, 8), 8: (7,), 16: (19,)}
    for u, payments in issued.items():
        start = chart[u].index(payments[0])
        assert (
            tuple(chart[u][(start + i) % 3] for i in range(len(payments))) == payments
        )
    ready19 = next(i for i, v in enumerate(chart[19]) if v is not None)
    assert chart[19][ready19] == 10
    assert chart[19][ready19 - 1] == 16 and issued[16][-1] == 19
    start_a, start_b = (chart[27].index(v) for v in (16, 36))
    assert (start_a + 1) % 3 == start_b

    # Ground the exterior at zero. Two deleted edges can never isolate a
    # nonempty group of stations from the exterior, so each cut costs >= 3.
    boundary = {u for u in sites if None in chart[u]}
    assert boundary == set(range(32, 38))
    graph = [adjacent.copy() for adjacent in working] + [boundary]
    for u in boundary:
        graph[u].add(sink)
    edges = [(u, v) for u, row in enumerate(graph) for v in row if u < v]
    assert len(edges) == 60
    checked = 0
    for omitted in combinations(edges, 2):
        assert _connected(graph, omitted)
        checked += 1
    assert checked == 1770

    # After the fixed purchases, Lk = a - b - e_27. A positive maximum
    # needs >= 3 units of positive supply. A negative minimum needs >= 3
    # units of negative supply. When a is empty, nonzero -k must be positive
    # on the entire working graph, raising that requirement to six.
    # Check the extremum bounds on every pair of purchase multisets.
    candidates = []
    for size in range(3):
        for grants in combinations_with_replacement(range(2 * sink), size):
            rhs = [0] * sink
            rhs[27] = -1
            for address in grants:
                bank, site = divmod(address, sink)
                rhs[site] += 1 if bank == 0 else -1
            positive = sum(x for x in rhs if x > 0)
            negative = sum(-x for x in rhs if x < 0)
            assert positive < 3
            if negative >= 3:
                assert positive == 0 and negative < len(boundary)
            # Both extrema excluded. With k = 0 the entire right side vanishes.
            if not any(rhs):
                candidates.append(grants)
    assert candidates == [(27,)]
    return checked
