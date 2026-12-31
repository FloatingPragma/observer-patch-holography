"""Exact local calculation and receiver-only decoder. No simulator or journals."""

from itertools import product

DOORS = {
    520: (609, 527, 273), 273: (520, 2560, 368),
    524: (275, 527, 537), 275: (284, 2560, 524), 537: (524, 542, 514),
}
LEFT, RIGHT = (520, 273), (524, 275, 537)
WEIGHT = {520: 3, 273: 1, 524: 3, 275: 1, 537: 8}
LENGTH = 168


def step(cells, state):
    """One local transition, assuming every external working input pays once."""
    hub, *leaves = cells
    hand, stock = (dict(zip(cells, part)) for part in state)
    delivered = []

    def pay(u):
        for _ in range(min(3, stock[u])):
            v = DOORS[u][hand[u]]
            hand[u] = (hand[u]+1) % 3
            stock[u] -= 1
            if v in cells:
                stock[v] += 1
            else:
                delivered.append(v)

    def feed(u):
        stock[u] += sum(v != 2560 and v not in cells for v in DOORS[u])

    pay(hub)
    for u in leaves:
        feed(u)
        pay(u)
    feed(hub)
    return (tuple(hand.values()), tuple(stock.values())), tuple(delivered)


def coordinate(cells, state, period):
    """Account for each partial turn so only an external grant changes the residue."""
    hands, available = state
    total = 0
    for u, h, n in zip(cells, hands, available):
        total += n * WEIGHT[u]
        for v in DOORS[u][:h]:
            total += WEIGHT[u] - WEIGHT.get(v, 0)
    return total % period


def cycle(cells, period):
    """Return one certified orbit indexed by decreasing residue."""
    empty = (0,) * len(cells)
    start = empty, empty
    for _ in range(32):
        start, _ = step(cells, start)
    state = start
    orbit = {}
    for _ in range(period):
        j = -coordinate(cells, state, period) % period
        assert j not in orbit
        nxt, delivered = step(cells, state)
        orbit[j] = state, delivered
        state = nxt
    assert state == start and len(orbit) == period
    return orbit


def prove(cells, period):
    """Bound the transient for every hand and up to three extra units per cell."""
    orbit = cycle(cells, period)
    for u in cells:
        assert (3*WEIGHT[u] - sum(WEIGHT.get(v, 0) for v in DOORS[u])) % period == 0
    total = sum(WEIGHT[u] for u in cells for v in DOORS[u] if v not in cells and v != 2560)
    assert total % period == period-1
    worst = 0
    for angles in product(range(3), repeat=len(cells)):
        for extra in product(range(4), repeat=len(cells)):
            state = angles, extra
            phase = -coordinate(cells, state, period)
            for i in range(33):
                if state == orbit[(phase+i) % period][0]:
                    worst = max(worst, i)
                    break
                state, _ = step(cells, state)
            else:
                raise AssertionError((cells, angles, extra))
    return worst


def pattern(reverse):
    """The coprime periods allow a single circular list for all starting phases."""
    left, right = cycle(LEFT, 8), cycle(RIGHT, 21)
    pairs = []
    for t in range(LENGTH):
        pulses = (("L" if 527 in left[t % 8][1] else "") +
                  ("R" if 527 in right[t % 21][1] else ""))
        pairs.extend((letter, t) for letter in (pulses[::-1] if reverse else pulses))
    letters = "".join(c for c, t in pairs)
    assert letters.count("L") == 147 and letters.count("R") == 144
    return letters, tuple(t for c, t in pairs)


def calibrate(reverse):
    letters, times = pattern(reverse)
    cyclic = letters * 2
    partial = {cyclic[i:i+45] for i in range(len(letters))}
    lookup = {cyclic[i:i+46]: i for i in range(len(letters))}
    assert len(partial) < len(letters) == len(lookup)
    return lookup, letters, times


def predict(table, sample, count=400):
    """Only payer order enters. No door states, totals, dates or marker pulses."""
    lookup, letters, times = table
    if sample not in lookup:
        return None
    start = lookup[sample] + len(sample)
    forecast = []
    for i in range(start, start+count):
        lap, position = divmod(i, len(letters))
        forecast.append((letters[position], lap*LENGTH+times[position]))
    return [(letter, date-forecast[0][1]) for letter, date in forecast]
