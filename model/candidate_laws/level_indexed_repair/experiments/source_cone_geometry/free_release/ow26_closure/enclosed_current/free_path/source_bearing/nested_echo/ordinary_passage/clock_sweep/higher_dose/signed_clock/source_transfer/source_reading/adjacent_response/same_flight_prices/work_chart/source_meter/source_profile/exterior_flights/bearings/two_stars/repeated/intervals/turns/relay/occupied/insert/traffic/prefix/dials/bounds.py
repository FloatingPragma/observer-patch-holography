"""Bound the measured inputs and the target contacts without replaying a controller.

The laboratory supplies the opening at U51. The prediction in read.py has no
access to this table. Indices in the recurrence are repair order only.
"""
from itertools import product


def cases():
    # X says whether 52 fills its first visit. At 54 the four cases
    # (Y,Z,W) classify the first and third visits, in that order.
    return product((0, 1), ((0, 0, 0), (0, 1, 0), (1, 1, 0), (1, 1, 1)))


def bound(rows, x, y, z, w):
    """Propagate count intervals and lower/upper limits on heard reports."""
    nodes = {int(k): v for k, v in rows.items()}
    assert (y, z, w) in ((0, 0, 0), (0, 1, 0), (1, 1, 0), (1, 1, 1))
    assert x in (0, 1)
    for u, hand in ((52, 1), (54, 2)):
        assert nodes[u]["extra"] == 2 and nodes[u]["hand"] == hand
    assert nodes[180]["in"] == [141, 223, 227]
    assert nodes[180]["credit"] == 35 and nodes[180]["extra"] == 0
    assert nodes[104]["out"][0] == 141
    assert nodes[141]["out"][0] == nodes[227]["out"][0] == 180

    # Influence travels at most one edge per half-service. Shrink the region
    # after each step. The extra outer ring supplies incoming door numbers.
    layers = [{52, 54, 79, 104, 141, 180, 223, 227}]
    for _ in range(15):
        last = layers[-1]
        layers.append(last | {u for v in last for u in nodes[v]["in"] if u >= 0})
    assert layers[-1] == set(nodes)
    for v in layers[14]:
        for u in nodes[v]["in"]:
            if u >= 0:
                assert u % 2 != v % 2 and nodes[u]["out"].count(v) == 1
    totals = {u: (0, 0) for u in nodes}
    reports = {u: (n["heard"],) * 2 for u, n in nodes.items()}

    def offset(u, v):
        row = nodes[u]
        return (row["out"].index(v) - row["hand"]) % 3

    incoming = {
        v: [(u, offset(u, v)) for u in nodes[v]["in"] if u >= 0]
        for v in layers[14]
    }

    def through(n, distance):
        return (n + 2 - distance) // 3

    def tickets(u, v, i):
        row = nodes[u]
        old = row["sent"][row["out"].index(v)]
        return old + through(totals[u][i], offset(u, v))

    def gains(v, i):
        return sum(through(totals[u][i], d) for u, d in incoming[v])

    def issues(u, i, step):
        prev = totals[u][i]
        # Amount carried forward in the lower trajectory. For the upper
        # trajectory the payer may fill every subsequent unconstrained visit.
        added = 0
        if u == 52:
            if step == 0:
                return 2 + x
            if i:
                return prev + 3
            added = x
        if u == 54:
            if step == 0:
                return 2 + y
            added = y
            if step > 4:
                if i:
                    return prev + 3
                added += z - y + 2 * w
        available = max(0, nodes[u]["extra"] + added + gains(u, i))
        count = min(prev + 3, available)
        if u == 54 and step == 2:
            assert count == prev + 3
        if u == 54 and step == 4:
            assert count == prev + 1
            if not y:
                return prev + (1 + z, 1 + 2*z)[i]
            return prev + (1 + 2*w, 2 + w)[i]
        return count

    def heard(v, i):
        if v == 79:
            return nodes[v]["credit"] + gains(v, i)
        # A compulsory payment raises the lower bound. Any possible
        # payment can raise the upper bound. Only the opposite lane pays.
        values = [reports[v][i]]
        for u, d in incoming[v]:
            if through(totals[u][i], d) > through(before[u][1-i], d):
                values.append(reports[u][i])
        return max(values)

    readings = []
    for step in range(14):
        lane = step % 2
        before = totals.copy()
        for u in layers[14-step]:
            if u % 2 == lane:
                totals[u] = issues(u, 0, step), issues(u, 1, step)
                assert totals[u][0] <= totals[u][1]
        for v in layers[13-step]:
            if v % 2 != lane:
                reports[v] = heard(v, 0), heard(v, 1)
        if lane == 0:
            previous = nodes[104]["sent"][0]
            for k in (29, 30):
                # Require the earliest and latest possible crossing to coincide.
                d = offset(104, 141)
                if through(before[104][0], d) < k-previous <= through(totals[104][1], d):
                    assert through(before[104][1], d) < k-previous <= through(totals[104][0], d)
                    local = tuple(nodes[104]["credit"] + gains(104, i) for i in (0, 1))
                    readings.append((k, local, reports[104]))
        if step in (7, 9, 11, 13):
            target = {
                7: (21+w, 7, 10), 9: (22, 7, 10),
                11: (22+y, 7+x*z, 10), 13: (23, 8, 10),
            }[step]
            for i in (0, 1):
                assert tuple(tickets(u, 180, i) for u in (141, 227, 223)) == target
    assert readings == [
        (29, (87+y,)*2, (106+4*y,)*2),
        (30, (90+z-w,)*2, (113+x-3*w,)*2),
    ]
