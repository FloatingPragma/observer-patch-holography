"""Integer eliminations valid for every abelian charge group."""

from collections import defaultdict
from heapq import heappop, heappush
from itertools import combinations
from math import gcd


def reduce_units(variables, neighbours, working):
    """Eliminate an unknown only by an equation with coefficient +1 or -1."""
    rows, columns, priority = {}, defaultdict(set), []
    adjacent = {v for u in variables for v in neighbours(u) if working(v)}
    for u in sorted(variables | adjacent):
        row = {v: 1 for v in neighbours(u) if v in variables}
        if u in variables:
            row[u] = -3
        if row:
            rows[u] = row
            for v in row:
                columns[v].add(u)

    def queue(u):
        row = rows[u]
        candidates = [v for v, a in row.items() if abs(a) == 1]
        if candidates:
            v = min(candidates, key=lambda w: (len(columns[w]), w))
            heappush(priority, (len(row), len(columns[v]), u, v))

    for u in rows:
        queue(u)
    eliminated = set()
    while priority:
        _, _, u, v = heappop(priority)
        if u not in rows or abs(rows[u].get(v, 0)) != 1:
            continue
        eliminated.add(v)
        equation = rows.pop(u)
        for k in equation:
            columns[k].remove(u)
        for i in sorted(columns[v]):
            row = rows[i]
            multiple = row[v] * equation[v]
            for k, b in equation.items():
                value = row.get(k, 0) - multiple * b
                if value:
                    if k not in row:
                        columns[k].add(i)
                    row[k] = value
                elif k in row:
                    columns[k].remove(i)
                    del row[k]
            queue(i)
    surviving = sorted(variables - eliminated)
    matrix = [tuple(r.get(v, 0) for v in surviving) for r in rows.values() if r]
    return surviving, matrix


def determinant_gcd(rows):
    """The adjugate of each two-row system annihilates both unknowns by its determinant."""
    assert rows and all(len(row) == 2 for row in rows)
    return gcd(*(a * d - b * c for (a, b), (c, d) in combinations(rows, 2)))
