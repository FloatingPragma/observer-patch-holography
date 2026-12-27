"""Cross-check the reflected sparse rule against the executable sign rotation."""

from collections import defaultdict

from . import regular
from .. import law


def by_contact(occupied, origin_a, turns=(1, -1)):
    incoming = defaultdict(lambda: [1, 1, 1])
    for x, y, k in occupied:
        assert incoming[x, y][k] == 1
        incoming[x, y][k] = -1
    result = []
    for (x, y), row in incoming.items():
        out = law.rotate(row, turns[0] if sum(row) > 0 else turns[1])
        for k, s in enumerate(out):
            if s < 0:
                delta = -1 if origin_a else 1
                result.append((x+delta*(k == 1), y+delta*(k == 2), k))
    return sorted(result)


def test_five_or_fewer():
    assert list(regular.inventory()) == [
        (1, 3, 1, 6), (2, 18, 1, 18), (3, 318, 14, 24),
        (4, 6159, 171, 90), (5, 142272, 1928, 2316),
    ]


def test_six_move():
    shifts = [(0, -1), (0, 2), (0, -2), (-3, 6), (0, 1),
              (1, 1), (0, -3), (-9, 9), (0, 1)]
    for (period, start), (dx, dy) in zip(regular.EXAMPLES, shifts, strict=True):
        assert len(set(start)) == 6 and all(0 <= k < 3 for _, _, k in start)
        assert regular.displacement(period, start) == (dx, dy)
        history = start
        for r in range(period):
            history = by_contact(history, r % 2 == 0)
        assert history == [(x+dx, y+dy, k) for x, y, k in start]
