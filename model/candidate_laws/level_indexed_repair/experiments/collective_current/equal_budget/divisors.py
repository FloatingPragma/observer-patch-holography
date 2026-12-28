"""Use the measured contact map to bound when two paid-door responses can coincide."""

from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import lcm


def inverse_balance(near):
    sites = sorted(near)
    count = len(sites)
    # Each column is the local balance caused by one complete turn at its station.
    balance = [
        [3 * int(u == v) - near[v].count(u) for v in sites] for u in sites
    ]
    work = [
        list(map(Fraction, row)) + [Fraction(i == j) for j in range(count)]
        for i, row in enumerate(balance)
    ]
    for i in range(count):
        pivot = next(j for j in range(i, count) if work[j][i])
        work[i], work[pivot] = work[pivot], work[i]
        divisor = work[i][i]
        work[i] = [value / divisor for value in work[i]]
        for j, row in enumerate(work):
            if j != i and row[i]:
                scale = row[i]
                work[j] = [a - scale * b for a, b in zip(row, work[i], strict=True)]
    inverse = [row[count:] for row in work]
    # Independent exact multiplication checks the inverse, including its orientation.
    assert all(
        sum(balance[i][k] * inverse[k][j] for k in range(count)) == int(i == j)
        for i in range(count) for j in range(count)
    )
    return inverse


def equal_dose_divisors(near):
    sites = sorted(near)
    count = len(sites)
    inverse = inverse_balance(near)
    orders = {}
    for i, j in combinations(range(count), 2):
        vector = [row[i] - row[j] for row in inverse]
        orders[sites[i], sites[j]] = lcm(*(f.denominator for f in vector))
    minimum = min(orders.values())
    pair = min(pair for pair, value in orders.items() if value == minimum)
    i, j = (sites.index(v) for v in pair)
    cycles = [minimum * (row[i] - row[j]) for row in inverse]
    assert all(v.denominator == 1 for v in cycles)
    summary = {
        "pairCount": len(orders),
        "divisors": dict(sorted(Counter(orders.values()).items())),
        "selectedPair": list(pair),
        "minimumDose": minimum,
        "extraFullTurnsAtMinimum": {
            str(u): int(n) for u, n in zip(sites, cycles, strict=True) if n
        },
    }
    return summary
