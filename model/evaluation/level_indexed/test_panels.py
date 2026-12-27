"""Sharp terminal-count errors on the Level 0 contact chart."""

from itertools import product
from math import ceil

from .test_dose import N, NEAR, green


BOUNDARY = tuple(i for i, row in enumerate(NEAR) if 40 in row)


def settle(start, grants):
    """Spend one surplus unit at a time, keeping the resident implicit."""
    hand, left = list(start), list(grants)
    sent = [[0, 0, 0] for _ in NEAR]
    ready = [i for i in range(N) if left[i]]
    while ready:
        i = ready.pop()
        while left[i]:
            side = hand[i]
            j = NEAR[i][side]
            hand[i] = (side + 1) % 3
            left[i] -= 1
            sent[i][side] += 1
            if j != 40:
                if not left[j]:
                    ready.append(j)
                left[j] += 1
    assert sum(sent[b][1] for b in BOUNDARY) == sum(grants)
    return hand, sent


def tree_grants(root, start, turns):
    # Attach the interior to one exit. Other boundaries finish on side 0.
    parent, queue = {root: 40}, [root]
    for j in queue:
        for i in NEAR[j]:
            if i < 32 and i not in parent:
                parent[i] = j
                queue.append(i)
    assert len(parent) == 33
    end = [(row.index(parent[i]) + 1) % 3 if i in parent else 1
           for i, row in enumerate(NEAR)]
    grants = [3 * turns[i] + (end[i] - start[i]) % 3 for i in range(N)]
    for i, count in enumerate(grants.copy()):
        for offset in range(3):
            j = NEAR[i][(start[i] + offset) % 3]
            if j != 40:
                grants[j] -= (count + 2 - offset) // 3
    assert min(grants) >= 0
    actual, sent = settle(start, grants)
    assert actual == end
    return grants, sent


def test_sharp_panel_error():
    def phase(j, h):
        return -int(h == 1) if j == 0 else int(h == 2)

    for j, h in product((0, 2), range(3)):
        assert phase(j, (h + 1) % 3) - phase(j, h) == (h == 1) - (h == j)

    start, _ = settle([i % 3 for i in range(N)], [3] * N)
    # Rounding up loses less than three units at the receiving neighbours.
    turns = [ceil(6 * sum(row)) for row in green().tolist()]
    plans = {b: tree_grants(b, start, turns) for b in BOUNDARY}
    for flags in product((False, True), repeat=6):
        missing = {b for b, flag in zip(BOUNDARY, flags, strict=True) if flag}
        root = min(set(BOUNDARY) - missing, default=BOUNDARY[0])
        low, a = plans[root]
        high = [v + int(i in missing and i != root) for i, v in enumerate(low)]
        _, b = settle(start, high)
        # Even every register outside the missing set sees identical counts.
        changed = {(i, j) for i in range(N) for j in range(3) if a[i][j] != b[i][j]}
        assert changed == {(i, 1) for i in missing if i != root}
        assert sum(high) - sum(low) == min(len(missing), 5)
        for choices in product((0, 2), repeat=len(missing)):
            sides = dict(zip(sorted(missing), choices, strict=True))
            count = sum(a[i][sides.get(i, 1)] for i in BOUNDARY)
            origin = sum(phase(j, start[i]) for i, j in sides.items())
            assert sum(low) - count + origin == -choices.count(0) + (len(missing) == 6)
            assert sum(high) - count + origin == choices.count(2)
