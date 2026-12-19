"""Exact bounds for a supplied six-station echo table. No generated signals.

The station names 0..5 stand for an assigned order in each protocol.
The two groups are 0,1,2 and 3,4,5. A row key is the sorted pair of
non-anchor stations on a triangular tour, or (anchor, relay) sorted on
a simple return. A missing response is recorded as None.
"""

from fractions import Fraction
from itertools import combinations, product
from math import comb

PAIRS = tuple(combinations(range(6), 2))


def margins(intervals):
    """Lower margins for all 18 comparisons. Pass exact rational endpoints."""
    if set(intervals) != set(PAIRS):
        raise ValueError("retain all 15 settings, including failures")
    bounds = {}
    for pair, row in intervals.items():
        if row is not None:
            lo, hi = map(Fraction, row)
            if not 0 <= lo <= hi:
                raise ValueError("invalid elapsed interval")
            bounds[pair] = lo, hi
    result = {}
    for (a, b), (c, d) in product(
        combinations(range(3), 2), combinations(range(3, 6), 2)
    ):
        for i, j in ((c, d), (d, c)):
            keys = ((a, b), (c, d), (a, i), (b, j))
            result[keys] = (
                bounds[a, b][0] + bounds[c, d][0] - bounds[a, i][1] - bounds[b, j][1]
                if all(pair in bounds for pair in keys)
                else None
            )
    return result


def repeated(tables):
    """Intersection–union test. Requires the exchangeability in README.md."""
    rows = [margins(table) for table in tables]
    n = len(rows)
    if not n:
        raise ValueError("empty panel")
    # The least successful comparison has the largest binomial tail.
    k = min(
        sum(row[key] is not None and row[key] > 0 for row in rows) for key in rows[0]
    )
    return Fraction(sum(comb(n, i) for i in range(k, n + 1)), 2**n)
