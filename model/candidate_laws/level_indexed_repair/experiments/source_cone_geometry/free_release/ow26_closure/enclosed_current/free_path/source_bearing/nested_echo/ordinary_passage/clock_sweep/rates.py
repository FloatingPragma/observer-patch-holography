"""Test local credit calendars using just two books and signed causal order."""

from collections import defaultdict
from fractions import Fraction
from itertools import product
from math import lcm

HOMES = (35, 18)


def cycles(books, links):
    """Write each simple clock constraint as a + b*r <= K*(c + d*r).

    r is the lower period at 18 in units of the lower period at 35.
    The fifth coefficient counts strict causal comparisons in the cycle.
    """
    marks = [(u, i) for u in HOMES for i in range(1, 1 + sum(
        op >= 3 for op in bytes.fromhex(books.get(str(u), ""))))]
    pairs = set(links) | {(u, (u[0], u[1] + 1)) for u in marks
                          if (u[0], u[1] + 1) in marks}
    # Transitive reduction keeps the family of short cycles small.
    reach = {u: {v for x, v in pairs if x == u} for u in marks}
    for pivot in marks:
        for u in marks:
            if pivot in reach[u]:
                reach[u].update(reach[pivot])
    assert all(u not in reach[u] for u in marks)
    edges = defaultdict(list)
    for u, v in links:
        if not any(v in reach[mid] for mid in reach[u]):
            edges[u].append((v, (0, 0, 0, 0, 1)))
    for u, i in marks:
        v = (u, i + 1)
        if v in reach:
            forward = (1, 0, 0, 0, 0) if u == 35 else (0, 1, 0, 0, 0)
            backward = (0, 0, 1, 0, 0) if u == 35 else (0, 0, 0, 1, 0)
            edges[u, i].append((v, forward))
            edges[v].append(((u, i), backward))
    rows = set()
    def visit(start, at, used, cost):
        for dest, add in edges[at]:
            total = tuple(x + y for x, y in zip(cost, add))
            if dest == start:
                rows.add(total)
            elif dest > start and dest not in used:
                visit(start, dest, used | {dest}, total)
    for start in marks:
        visit(start, start, {start}, (0, 0, 0, 0, 0))
    return rows


def ratio_bounds(rows, spread):
    """Exact interval of possible r at a rational K, allowing ties at the limits."""
    low, high = Fraction(0), None
    for a, b, c, d, _ in rows:
        rhs, coeff = spread*c - a, b - spread*d
        if coeff > 0:
            cap = Fraction(rhs, coeff)
            high = cap if high is None else min(high, cap)
        elif coeff < 0:
            low = max(low, Fraction(rhs, coeff))
        elif rhs < 0:
            return None
    if high is not None and (high <= 0 or low > high):
        return None
    return low, high


def fits(rows, spread, rate):
    for a, b, c, d, crossings in rows:
        margin = spread * (c + d*rate) - (a + b*rate)
        if margin < 0 or (margin == 0 and crossings):
            return False
    return True


def dates_for(books, links, spread, rate):
    """Construct a rational witness using the full signed order, or detect a conflict."""
    units = {35: Fraction(1), 18: Fraction(rate)}
    marks = [(u, i) for u in HOMES for i in range(1, 1 + sum(
        op >= 3 for op in bytes.fromhex(books.get(str(u), ""))))]
    denominator = lcm(*(x.denominator for v in units.values() for x in (v, spread*v)))
    # A simple cycle with any slack has at least one denominator unit to spare.
    epsilon = Fraction(1, denominator * (len(marks) + 1))
    edges = [(u, v, epsilon) for u, v in links]
    values = dict.fromkeys(marks, Fraction(0))
    for u, i in marks:
        if (u, i+1) in values:
            edges.extend([((u, i), (u, i+1), units[u]),
                          ((u, i+1), (u, i), -spread*units[u])])
    for _ in range(len(marks)):
        changed = False
        for src, dest, step in edges:
            earliest = values[src] + step
            if earliest > values[dest]:
                values[dest] = earliest
                changed = True
        if not changed:
            assert all(values[dest] - values[src] >= step for src, dest, step in edges)
            return values
    return None


def feasible_calendar(books, links, weights):
    """Each arriving door earns its weight. Origins are free per preparation."""
    dates = {}
    for u in HOMES:
        t = n = 0
        for op in bytes.fromhex(books.get(str(u), "")):
            if op >= 3:
                n += 1
                t += weights[u][op - 3]
                dates[u, n] = t
    lower = [dates[u] - dates[v] for u, v in links if u[0] == 35]
    upper = [dates[v] - dates[u] for u, v in links if u[0] == 18]
    return not lower or not upper or max(lower) < min(upper)


def calendars(observations):
    triples = list(product(range(1, 5), repeat=3))
    winners = []
    for first, second in product(triples, repeat=2):
        weights = dict(zip(HOMES, (first, second)))
        if all(feasible_calendar(b, links, weights) for b, links in observations):
            winners.append((first, second))
    return sorted(winners, key=lambda w: (max(w[0] + w[1]), sum(w[0] + w[1]), w))
