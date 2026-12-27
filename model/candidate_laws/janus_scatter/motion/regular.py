"""Exact finite checks for the sign operation on a regular chart.

An incoming slot is (x, y, k). At each exchange the occupied sublattice
changes. Reflect the new coordinates so both steps have the same formula.
"""

from collections import Counter


OFFSETS = ((0, 0), (1, 0), (0, 1))


def advance(state):
    counts = Counter((x, y) for x, y, _ in state)
    out = []
    for x, y, k in state:
        j = (k + (1 if counts[x, y] == 1 else -1)) % 3
        dx, dy = OFFSETS[j]
        out.append((dx-x, dy-y, j))
    return tuple(sorted(out))


def shift(state, dx, dy):
    return tuple((x+dx, y+dy, k) for x, y, k in state)


def canonical(state):
    x, y, _ = state[0]
    return shift(state, -x, -y)


def meetings(a, b):
    """All placements at first contact, preserving every shared slot constraint."""
    positions = {(x-u, y-v) for x, y, _ in a for u, v, _ in b}
    for dx, dy in positions:
        other = shift(b, dx, dy)
        if set(a).isdisjoint(other):
            yield canonical(tuple(sorted(a+other)))


def packets(previous, size):
    if size == 1:
        yield ((0, 0, 0),)
    for left in range(1, size//2+1):
        for a in previous[left]:
            for b in previous[size-left]:
                if left*2 != size or a <= b:
                    yield from meetings(a, b)


def inventory(limit=5):
    """Enumerate joins through size five. Fail on any unchecked flight or shift."""
    if limit not in range(1, 6):
        raise ValueError("The zero-displacement certificate stops at five")
    phases = {}
    for size in range(1, limit+1):
        seen = set()
        cycles = longest = 0
        for start in packets(phases, size):
            if start in seen:
                continue
            cycles += 1
            state = start
            for period in range(1, 2317):
                seen.add(canonical(state))
                state = advance(state)
                if canonical(state) == start:
                    if period % 2:
                        # The second reflected displacement cancels the first.
                        for _ in range(period):
                            state = advance(state)
                        period *= 2
                    if state != start:
                        raise ValueError("A packet moved")
                    longest = max(longest, period)
                    break
            else:
                raise ValueError("Unresolved history")
        phases[size] = seen
        yield size, len(seen), cycles, longest


# Incoming contacts, all on the same sublattice. These examples were selected
# in a search. The checks use exact coordinates without a box or a boundary.
EXAMPLES = (
    (592, ((0, 0, 2), (0, 1, 0), (1, 1, 1), (2, 1, 1), (3, -1, 1), (3, -1, 2))),
    (2754, ((0, 0, 1), (0, 0, 2), (1, -3, 0), (2, -3, 0), (3, -3, 1), (3, -2, 0))),
    (3162, ((0, 0, 0), (1, -2, 1), (1, -1, 1), (1, -1, 2), (2, -3, 0), (2, -1, 1))),
    (3390, ((0, 0, 1), (2, -3, 0), (2, -2, 0), (2, -2, 2), (3, -4, 0), (3, -2, 1))),
    (5568, ((0, 0, 2), (1, -2, 1), (1, -2, 2), (3, -4, 1), (3, -4, 2), (3, -3, 2))),
    (6534, ((0, 0, 0), (1, -1, 2), (2, -2, 2), (2, 0, 1), (3, 0, 1), (3, 0, 2))),
    (6750, ((0, 0, 0), (0, 3, 1), (1, 1, 1), (2, 0, 1), (2, 0, 2), (3, 0, 1))),
    (9702, ((0, 0, 0), (1, -1, 2), (2, -2, 2), (2, 0, 1), (2, 0, 2), (3, 0, 1))),
    (16532, ((0, 0, 1), (0, 0, 2), (1, -1, 2), (2, -3, 0), (2, -1, 2), (3, -4, 0))),
)


def displacement(period, start):
    """Check recurrence including slot orientations, testing every earlier phase."""
    state = start
    for r in range(1, period+1):
        state = advance(state)
        if r % 2 == 0 and canonical(state) == start:
            if r != period:
                raise ValueError("Earlier repeat")
            return state[0][:2]
    raise ValueError("No translated copy")


if __name__ == "__main__":
    for row in inventory():
        print(*row)
    for period, start in EXAMPLES:
        print(period, *displacement(period, start))
