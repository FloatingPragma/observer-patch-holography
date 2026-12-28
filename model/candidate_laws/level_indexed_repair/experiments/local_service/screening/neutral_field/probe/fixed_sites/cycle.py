"""Forecast each fixed-site marginal from a settled all-one opening."""

from itertools import product

SOURCE, PROBE = 22, 26
ADDRESSES = ((17, 18), (0, 11))
HISTORICAL = (1879, 1901)
HELD = tuple(range(6200, 6208))
CYCLE = 2160


def pay_one(doors, hands, station):
    """One surplus moves by the next local door until it reaches the common collector."""
    counts = [0] * (3 * len(doors))
    while station < len(doors):
        side = hands[station]
        counts[3 * station + side] += 1
        hands[station] = (side + 1) % 3
        station = doors[station][side]
    return counts


def forecast(doors, initial):
    hands = initial.copy()
    probe_counts = []
    source_totals = [0] * (3 * len(doors))
    first_return = None
    for n in range(CYCLE + 1):
        probe_counts.append(pay_one(doors, hands.copy(), PROBE))
        if n and hands == initial and first_return is None:
            first_return = n
        if n < CYCLE:
            counts = pay_one(doors, hands, SOURCE)
            source_totals = [a + b for a, b in zip(source_totals, counts)]
    if hands != initial:
        raise ValueError("The enrolled length does not close on this opening")
    return probe_counts, source_totals, first_return


def address_index(doors, u, v):
    return 3 * u + doors[u].index(v)


def witness_doses(doors, probe_counts):
    witnesses = {}
    for u, v in ADDRESSES:
        i = address_index(doors, u, v)
        differences = [b[i] - a[i] for a, b in zip(probe_counts, probe_counts[1:])]
        witnesses[u, v] = {
            sign: next((n for n, d in enumerate(differences) if sign * d > 0), None)
            for sign in (-1, 1)
        }
    return witnesses


def same_residue(doors, probe_counts):
    selected = {}
    for u, v in ADDRESSES:
        i = address_index(doors, u, v)
        first = {}
        for n, (a, b) in enumerate(zip(probe_counts, probe_counts[1:])):
            change = b[i] - a[i]
            if not change:
                continue
            sign = 1 if change > 0 else -1
            other = first.get((n % 3, -sign))
            if other is not None:
                selected[u, v] = (other, n)
                break
            first.setdefault((n % 3, sign), n)
    return selected


def settings(seed, witnesses, matched):
    selected = set(product(range(3), repeat=2))
    for doses in witnesses.values():
        for n in doses.values():
            if n is not None:
                selected.update(product((n, n + 1), (0, 1)))
    for doses in matched.values():
        for n in doses:
            selected.update(product((n, n + 1), (0, 1)))
    if seed in HISTORICAL:
        selected.update(product((CYCLE, CYCLE + 1), (0, 1)))
    return sorted(selected)
