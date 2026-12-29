"""What can observer 1 predict before seeing any of the other books?"""

from functools import cache
from itertools import product

BRANCH = (4, 15, 30, 47)
# Supplied cyclic orders. No initial direction is supplied.
DOORS = {4: (13, 15, 1), 15: (28, 4, 30), 30: (15, 47, 51), 47: (70, 30, 26)}
ENROL, FIRST, LAST = 75, 77, 156


def fraction(depth):
    p, q = 0, 1
    for _ in range(depth):
        p, q = q, 3 * q - p
    return p, q


def word(depth, phase, size):
    p, q = fraction(depth)
    return tuple((p * i + phase) // q - (p * (i - 1) + phase) // q
                 for i in range(1, size + 1))


def identify(bits, depths):
    """Intersect the integer intervals for the phase using only this prefix."""
    for depth in depths:
        p, q = fraction(depth)
        low, high, returns = 0, q - 1, 0
        for n, bit in enumerate(bits, 1):
            returns += bit
            gap = q * returns - n * p
            low, high = max(low, gap), min(high, gap + q - 1)
        for phase in range(low, high + 1):
            yield depth, phase


def phase_of(orders, branch=BRANCH, reader=1):
    """Compute the return phase from hypothetical rotations, inside out."""
    p, q, phase = 0, 1, 0
    for i in reversed(range(len(orders))):
        doors = orders[i]
        parent = branch[i - 1] if i else reader
        back = doors.index(parent)
        after = i + 1 < len(orders) and doors.index(branch[i + 1]) > back
        phase += q * (2 - back) - p * int(after)
        p, q = q, 3 * q - p
        assert 0 <= phase < q
    return phase


def predict_routes(orders, size):
    """Serial itinerary implied by one choice of cyclic order origins."""
    count = [0] * len(orders)
    inside = BRANCH[:len(orders)]
    for _ in range(size):
        path = [1, 4]
        while path[-1] in inside:
            i = inside.index(path[-1])
            path.append(orders[i][count[i] % 3])
            count[i] += 1
        yield tuple(path)


@cache
def forecasts(depth):
    """Intersect the forecast over *all* starts, including transient ones."""
    rows = {}
    choices = []
    for h in BRANCH[:depth]:
        doors = DOORS[h]
        choices.append([doors[i:] + doors[:i] for i in range(3)])
    for orders in product(*choices):
        phase = phase_of(orders)
        routes = tuple(predict_routes(orders, LAST))
        assert tuple(int(path[-1] == 1) for path in routes) == word(depth, phase, LAST)
        future = routes[FIRST - 1:]
        saved = rows.setdefault(phase, future)
        assert saved == future
    assert set(rows) == set(range(fraction(depth)[1]))
    return rows


def decisions(local, door, slot):
    """A return counts only when the next receipt resolves the question."""
    asked = False
    for index, value in enumerate(local):
        op = value & 7
        if asked:
            if op < 3 or op > 5:
                raise ValueError("Unresolved branch issue")
            yield index, int(op == slot)
        asked = op == door


def forecast(local):
    seen = (bit for _, bit in decisions(local, 1, 4))
    bits = tuple(next(seen) for _ in range(ENROL))
    (depth, phase), = identify(bits, (2, 3, 4))
    return depth, phase, forecasts(depth)[phase]


# (outgoing door, incoming slot plus three, number of downstream relays).
MOUNTS = {1: (1, 4, 4), 4: (1, 3, 3), 15: (2, 3, 2), 30: (1, 4, 1)}


def shift(home, local):
    """The cut is hidden. Report the two window edges so another reader can audit it."""
    door, slot, depth = MOUNTS[home]
    p, q = fraction(depth)
    positions, bits = zip(*decisions(local, door, slot))
    k = q - 1
    assert len(bits) >= 2 * k
    (_, first), = identify(bits[:k], [depth])
    (_, last), = identify(bits[-k:], [depth])
    advance = (last - first - (len(bits) - k) * p) % q
    return advance, positions[k - 1], positions[-k] - 1
