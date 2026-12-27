"""Finite transfer calculation on the contact charts, over the two-element field."""

from collections import Counter

from ..reader import distances


def inverse(near):
    """Eliminate all rows of the relay update. Return rank and inverse row costs."""
    n = len(near)
    rows = [sum(1 << j for j in row) | (1 << (n+h)) for h, row in enumerate(near)]
    rank = 0
    for i in range(n):
        k = next((k for k in range(rank, n) if rows[k] & (1 << i)), None)
        if k is None:
            continue
        rows[k], rows[rank] = rows[rank], rows[k]
        for j in range(n):
            if j != rank and rows[j] & (1 << i):
                rows[j] ^= rows[rank]
        rank += 1
    costs = Counter()
    if rank == n:
        for h, row in enumerate(rows):
            use = [j for j in range(n) if row & (1 << (n+j))]
            d = distances(near, h)
            costs[len(use), max(d[j] for j in use)] += 1
    return rank, costs


def response(near, length):
    """One unit source on every possible contact home in separate columns."""
    last = [0]*len(near)
    current = [1 << i for i in range(len(near))]
    for _ in range(length):
        yield current
        last, current = current, [last[h] ^ current[h] ^ current[a] ^ current[b] ^ current[c]
                                  for h, (a, b, c) in enumerate(near)]


def arrival(near, length):
    """Compare first pulse sensitivity with the minimum number of links."""
    seen = [set() for _ in near]
    d = [distances(near, h) for h in range(len(near))]
    timing = Counter()
    for step, rows in enumerate(response(near, length)):
        for h, row in enumerate(rows):
            for j in range(len(near)):
                if j not in seen[h] and row & (1 << j):
                    seen[h].add(j)
                    timing[step-d[h][j]] += 1
    return timing, len(near)**2 - sum(timing.values())
