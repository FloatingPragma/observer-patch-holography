"""Short comparisons on the two charts, with no numerical optimiser needed."""
from collections import Counter

from . import reader

# (missed walk, successful recipient of the author's page, positive seal walk)
BALANCES = {
    20: (
        ((10, 3, 1), 16, (6, 1)),
        ((11, 10, 16, 12), 17, (19, 16, 12)),
        ((11, 17, 14, 15), 6, (19, 18, 15)),
        ((16, 12, 4, 2), 19, (13, 8, 2)),
        ((16, 19, 17, 14), 10, (14, 15, 14)),
        ((17, 11, 6, 1), 14, (10, 3, 1)),
        ((18, 15, 14), 19, (17, 14)),
        ((18, 19, 16, 10), 13, (17, 11, 10)),
        ((19, 18, 13, 8, 2), 17, (16, 12, 4, 2)),
    ),
    80: (
        ((9, 11, 10, 34, 52), 2, (34, 35, 34, 52)),
        ((10, 17, 48), 34, (52, 48)),
        ((11, 9, 2, 22), 10, (32, 36, 22)),
        ((32, 36, 22), 9, (2, 22)),
        ((34, 35, 32, 9, 2), 52, (9, 11, 9, 2)),
        ((35, 34, 52, 48), 32, (10, 17, 48)),
    ),
}
RINGS = {20: (0, 1, 3, 4, 2), 80: (0, 4, 12, 16, 8)}


def verify(chart, comparisons):
    """Check every directed term, seal offset and missing page."""
    if not __debug__:
        raise RuntimeError("Enable certificate checks")
    logs = reader.first_arrivals(chart)
    slow, fast, start, end = Counter(), Counter(), Counter(), Counter()
    witnesses = []
    for path, z, back in comparisons:
        h, j = path[0], path[-1]
        m = len(back)-1
        assert m >= 0 and len(path) == m+2 and back[-1] == j
        k = chart[h].index(z)
        reached = set().union(*logs[j][:m+1])
        assert reached.isdisjoint([h, *chart[h][k:]])
        for route, total in ((path, slow), ((h, z), fast), (back, fast)):
            for a, b in zip(route, route[1:]):
                assert b in chart[a]
                total[a, b] += 1
        start[z] += 1
        end[back[0]] += 1
        witnesses.append((h, k+1, j, m))
    assert slow and slow == fast and start == end
    return witnesses, sum(slow.values())


def ring(chart):
    """The earlier recipient around the ring lacks the later recipient's page."""
    cycle = RINGS[len(chart)]
    checks = []
    for i, h in enumerate(cycle):
        early, late = cycle[(i+1) % len(cycle)], cycle[i-1]
        a, b = chart[h].index(early), chart[h].index(late)
        if a >= b:
            raise ValueError("The receipt order breaks the cycle")
        checks.append((h, b+1, early, 0))
    return checks
