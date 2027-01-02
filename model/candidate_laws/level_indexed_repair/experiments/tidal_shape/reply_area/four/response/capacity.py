"""Count low-cost ambiguities of a known total grant on grounded paths."""

from collections import defaultdict
from itertools import combinations_with_replacement


def collisions(size, amount):
    d = [1, 3]
    for _ in range(2, size + 1):
        d.append(3 * d[-1] - d[-2])
    by_phase = defaultdict(list)
    for sites in combinations_with_replacement(range(size), amount):
        by_phase[sum(d[i] for i in sites) % d[size]].append(sites)
    return [v for v in by_phase.values() if len(v) > 1]


def check():
    assert collisions(3, 3) == [[(0, 0, 0), (2, 2, 2)]]
    assert collisions(4, 4) == [[(0, 0, 0, 2), (1, 3, 3, 3)]]
    for n in range(4, 27):
        for amount in (1, 2, 3):
            assert not collisions(n, amount)
        a = (0, 0, 0, n - 2)
        b = (1, n - 1, n - 1, n - 1)
        assert any(a in group and b in group for group in collisions(n, 4))
