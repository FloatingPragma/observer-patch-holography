"""Return two identified weak partners while placing a signed circulation."""

from collections import deque
from ....electric import swap_term


def paths(g, start):
    prev = {start: []}
    queue = deque([start])
    while queue:
        a, b = queue.popleft()
        for i, j in ((0, 1), (1, 0)):
            v = (a, b)[i]
            for w in sorted(g[v]):
                u = [a, b]
                u[i] = w
                if w == u[j]:
                    u[j] = v
                if tuple(u) not in prev:
                    prev[tuple(u)] = prev[a, b] + [(v, w)]
                    queue.append(tuple(u))
    return prev


def drive(patch, pair, *, common=False, internal=False):
    # The two selected strict contacts both moved +3 to their first
    # endpoint, so it now holds the upper single and the other the lower.
    g = {}
    lookup = {}
    for i, r in enumerate(patch["taps"]):
        a, b = r[0], r[3]
        g.setdefault(a, set()).add(b)
        g.setdefault(b, set()).add(a)
        lookup[a, b] = i, 1
        lookup[b, a] = i, -1
    (source,) = [i for i, row in enumerate(pair[8]) if row[6]]
    assert [i for i, row in enumerate(patch["taps"][: len(pair[8])]) if row[-1]] == [
        source
    ]
    assert pair[8][source][7] == -1
    tap = patch["taps"][source]
    assert tap[-1] and patch["before"][source] == -3 and patch["e"][source] == 3
    start = (tap[0], tap[3])
    if internal:
        local = {edge[j] for edge in pair[8] for j in (0, 3)}
        routes = paths({x: g[x] & local for x in local}, start)
    else:
        routes = paths(g, start)
    operations = []
    for f in (0, 1):
        # In the first face's direction the lower travels forward. On
        # the second face invert for the difference, keep for the sum.
        nxt = {}
        for i, (a, b) in enumerate(zip(patch["left"], patch["right"], strict=True)):
            if f not in (a, b):
                continue
            u, _, _, v, *_ = patch["taps"][i]
            if b == f:
                u, v = v, u
            if f == 1 and not common:
                u, v = v, u
            nxt[u] = v
        assert len(nxt) == 6
        route, u, v = min(
            ((routes[v, u], u, v) for u, v in nxt.items() if (v, u) in routes),
            key=lambda z: (len(z[0]), z[1]),
        )
        # Transpose endpoints first on the shared edge, then via the
        # other five edges, restoring intermediate labels in reverse.
        walk = [v]
        while walk[-1] != u:
            walk.append(nxt[walk[-1]])
            assert len(walk) <= 6
        along = list(zip(walk, walk[1:]))
        assert len(along) == 5
        operations += route + [(u, v)] + along + along[-2::-1] + route[::-1]
    target = [3 * e[7] for e in pair[8]] + [0] * (len(patch["taps"]) - len(pair[8]))
    if common:
        target = [
            3 * (int(a in (0, 1)) - int(b in (0, 1)))
            for a, b in zip(patch["left"], patch["right"], strict=True)
        ]
    for first in (4, 5):
        # Coefficients are linear in the endpoint charges. Testing every
        # spectator with a unique symbol checks its current cancels.
        labels = {k: k for k in g}
        coeff = {k: [0] * len(target) for k in g}
        stocks = {k: k % 7 for k in g}
        stocks[start[0]], stocks[start[1]] = first, 9 - first
        before = stocks.copy()
        net = [0] * len(target)
        for a, b in operations:
            i, d = lookup[a, b]
            z = swap_term(stocks[a], stocks[b])
            net[i] += d * z.flux
            stocks[a], stocks[b] = z.left, z.right
            coeff[labels[b]][i] += d
            coeff[labels[a]][i] -= d
            labels[a], labels[b] = labels[b], labels[a]
        assert all(labels[k] == k for k in g)
        assert all(not any(coeff[k]) for k in g if k not in start)
        assert coeff[start[0]] == [x // 3 for x in target]
        assert coeff[start[1]] == [-x // 3 for x in target]
        assert stocks == before and net == [
            x * (1 if first == 4 else -1) for x in target
        ]
    return dict(formed=start, bookings=operations, drive=target)
