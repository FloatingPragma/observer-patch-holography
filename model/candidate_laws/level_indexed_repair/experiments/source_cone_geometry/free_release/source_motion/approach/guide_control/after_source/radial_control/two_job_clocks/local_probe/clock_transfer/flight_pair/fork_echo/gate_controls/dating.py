"""Extend a calibration to every signed event, including all direct O–Y tickets."""

from collections import deque


def assignment(graph, tickets, axes, quarters, strict):
    """Integer dates; differences along direct tickets are quarters/4 K periods."""
    scale = 4 * (len(graph) + 1)
    hop = quarters * (scale // 4)
    margin = int(strict)
    # All three pilots have unit periods in this admissible reconstruction.
    # K is read at O. F and X have the same half-period offset on every arm.
    reference = None
    owner = {n: n for n in graph}
    offset = dict.fromkeys(graph, 0)
    for axis, half_phase in zip(axes, (0, -1, -1), strict=True):
        for j, n in enumerate(axis, 1):
            owner[n] = reference
            offset[n] = (2 * j + half_phase) * (scale // 2)
    for start, stop in tickets:
        assert owner[start] == start and owner[stop] == stop
        owner[stop] = start
        offset[stop] = hop

    # Each edge is a lower bound on the date of its target. Sharing a
    # representative gives exact equalities for clock marks and ticket flight.
    edges = {node: {} for node in owner.values()}
    for n, parents in graph.items():
        for p in parents:
            a, b = owner[p], owner[n]
            bound = margin + offset[p] - offset[n]
            if a == b:
                assert bound <= 0
                continue
            if b not in edges[a] or bound > edges[a][b]:
                edges[a][b] = bound
    time = dict.fromkeys(edges, -2 * scale)
    time[reference] = 0
    queue = deque(edges)
    queued = set(edges)
    while queue:
        a = queue.popleft()
        queued.remove(a)
        for b, extra in edges[a].items():
            date = time[a] + extra
            if date > time[b]:
                assert b is not reference and date < 160 * scale
                time[b] = date
                if b not in queued:
                    queued.add(b)
                    queue.append(b)
    dates = {n: time[owner[n]] + offset[n] for n in graph}
    assert all(dates[n] >= dates[p] + margin for n, ps in graph.items() for p in ps)
    assert all(dates[b] - dates[a] == hop for a, b in tickets)
    for axis, half_phase in zip(axes, (0, -1, -1), strict=True):
        assert all(
            dates[n] == (2 * j + half_phase) * (scale // 2)
            for j, n in enumerate(axis, 1)
        )
