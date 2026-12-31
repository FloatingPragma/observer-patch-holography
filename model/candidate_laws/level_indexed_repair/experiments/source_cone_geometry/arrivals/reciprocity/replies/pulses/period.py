"""Exact local calculation and receiver-only decoder. No simulator or journals."""

from itertools import product

DOORS = {
    520: (609, 527, 273), 273: (520, 2560, 368),
    524: (275, 527, 537), 275: (284, 2560, 524), 537: (524, 542, 514),
    542: (539, 541, 537), 541: (516, 542, 530),
}
# Relabel the second installation by the same roles for the finite check.
MIRROR = {520: 524, 273: 275, 609: 537, 368: 284, 275: 273, 524: 520, 537: 609,
          284: 368, 542: 560, 514: 614, 539: 329, 541: 567, 516: 562, 530: 564}
REFLECTED = {**DOORS, 520: (273, 527, 609), 273: (368, 2560, 520),
             524: (537, 527, 275), 275: (524, 2560, 284), 537: (542, 514, 524),
             541: (516, 530, 542)}
LEFT, RIGHT = (520, 273), (524, 275, 537)
LONG = (275, 524, 537, 542, 541)
WEIGHT = {520: 3, 273: 1, 524: 3, 275: 1, 537: 8, 542: 21, 541: 55}


def step(cells, state, doors=DOORS):
    """One local transition, assuming every external working input pays once."""
    hand, stock = (dict(zip(cells, part)) for part in state)
    delivered = []

    def pay(u):
        for _ in range(min(3, stock[u])):
            v = doors[u][hand[u]]
            hand[u] = (hand[u]+1) % 3
            stock[u] -= 1
            if v in cells:
                stock[v] += 1
            else:
                delivered.append(v)

    def feed(u):
        stock[u] += sum(v != 2560 and v not in cells for v in doors[u])

    for lane in (0, 1):
        for u in cells:
            if u % 2 == lane:
                pay(u)
            else:
                feed(u)
    return (tuple(hand.values()), tuple(stock.values())), tuple(delivered)


def coordinate(cells, state, period, doors=DOORS):
    """Account for each partial turn so only an external grant changes the residue."""
    hands, available = state
    total = 0
    for u, h, n in zip(cells, hands, available):
        total += n * WEIGHT[u]
        for v in doors[u][:h]:
            total += WEIGHT[u] - (WEIGHT[v] if v in cells else 0)
    return total % period


def cycle(cells, period, doors=DOORS):
    """Return one certified orbit indexed by decreasing residue."""
    empty = (0,) * len(cells)
    start = empty, empty
    for _ in range(144):
        start, _ = step(cells, start, doors)
    state = start
    orbit = {}
    for _ in range(period):
        j = -coordinate(cells, state, period, doors) % period
        assert j not in orbit
        nxt, delivered = step(cells, state, doors)
        orbit[j] = state, delivered
        state = nxt
    assert state == start and len(orbit) == period
    return orbit


def prove(cells, period, doors=DOORS):
    """Enumerate all hands. Check the stated extra stock menu for each path."""
    orbit = cycle(cells, period, doors)
    for u in cells:
        assert (3*WEIGHT[u] - sum(WEIGHT[v] for v in doors[u] if v in cells)) % period == 0
    total = sum(WEIGHT[u] for u in cells for v in doors[u] if v not in cells and v != 2560)
    assert total % period == period-1
    worst = 0
    for angles in product(range(3), repeat=len(cells)):
        if cells == LONG:
            extras = (tuple(int(u == site) for u in cells) for site in (0, *cells))
        elif cells == LEFT:
            extras = product(range(4), range(8))
        else:
            extras = product(range(4), repeat=len(cells))
        for extra in extras:
            state = angles, extra
            phase = -coordinate(cells, state, period, doors)
            for i in range(33):
                if state == orbit[(phase+i) % period][0]:
                    worst = max(worst, i)
                    break
                state, _ = step(cells, state, doors)
            else:
                raise AssertionError((cells, angles, extra))
    return worst


def calibrate(reverse, long=False, reflected=False):
    """Index the circular records. Only the longer path has several relative phases."""
    doors = REFLECTED if reflected else DOORS
    left = cycle(LEFT, 8, doors)
    right = cycle(LONG, 144, doors) if long else cycle(RIGHT, 21, doors)
    length, phases, width = (144, 8, 238) if long else (168, 1, 46)
    if reflected:
        width += 8
    partial, lookup = set(), {}
    for d in range(phases):
        pairs = []
        for t in range(length):
            pulses = (("L" if 527 in left[(d+t) % 8][1] else "") +
                      ("R" if 527 in right[t % len(right)][1] else ""))
            pairs.extend((c, t) for c in (pulses[::-1] if reverse else pulses))
        letters = "".join(c for c, t in pairs)
        assert letters.count("L") == length*7//8
        assert letters.count("R") == (123 if long else 144)
        cyclic, times = letters*2, tuple(t for c, t in pairs)
        for i in range(len(pairs)):
            sample = cyclic[i:i+width]
            assert sample not in lookup
            lookup[sample] = d, i+width, letters, times, length
            partial.add(sample[:-1])
    assert len(partial) < len(lookup)
    return lookup


def predict(table, sample, count=400):
    """Only payer order enters. No door states, totals, dates or marker pulses."""
    if sample not in table:
        return None
    _, start, letters, times, length = table[sample]
    forecast = []
    for i in range(start, start+count):
        lap, position = divmod(i, len(letters))
        forecast.append((letters[position], lap*length+times[position]))
    return [(letter, date-forecast[0][1]) for letter, date in forecast]
