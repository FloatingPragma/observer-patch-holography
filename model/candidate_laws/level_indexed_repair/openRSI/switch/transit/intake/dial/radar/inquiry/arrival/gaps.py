"""An exact obstruction to uniform clocks in a single preparation."""

from bisect import bisect_left
from fractions import Fraction

# Relative to a reference issue at 40, bracket all four receipts at 23
# by the last 40 issue in their past and the first 40 issue in their future.
EARLY = ((-2, 0), (1, 6), (4, 6), (7, 12))
LATE = ((0, 5), (0, 5), (3, 5), (3, 5))


def bounds(p, issues, start, origin):
    # Every path into or out of 40 on the eight books uses 23.
    result = []
    for c in range(start, start + 4):
        entry = p[4][c - 1][0]
        lo = max(i for _, u, i in p[4][:c] if u == 7)
        hi = min(r for r, v, i in p[7] if v == 4 and i > entry)
        result.append(
            (bisect_left(issues, lo) - origin, bisect_left(issues, hi) - origin)
        )
    return tuple(result)


def check(books, p, n):
    assert n >= 2
    assert all(v == 4 for _, v, _ in p[7])
    assert not any(v == 7 for u, row in enumerate(p) if u != 4 for _, v, _ in row)
    issues = [i for i, x in enumerate(books[7]) if x < 3]
    s, r = 23 + 6 * (n - 2), 8 + 2 * (n - 2)
    # 23's first tick precedes 40's receipt, and its last comes from 40.
    a, _, source = p[7][r - 1]
    stop, owner, b = p[4][s + 2]
    assert p[4][s - 1][0] < source < stop and owner == 7
    assert books[7][a : b + 1] == bytes(map(int, "3120120312"))
    i = bisect_left(issues, a)
    assert issues[i + 7] == b and bounds(p, issues, s, i) == EARLY
    s, r = s + 12, r + 4
    # 40's issue starts the second span. Its receipt follows that span.
    _, owner, c = p[4][s - 1]
    d, _, source = p[7][r]
    assert p[4][s + 2][0] < source and owner == 7
    assert books[7][c : d + 1] == books[7][a + 2 : b - 1] == bytes(map(int, "201203"))
    j = bisect_left(issues, c)
    assert issues[j] == c and issues[j + 4] < d < issues[j + 5]
    assert bounds(p, issues, s, j) == LATE and i + 12 < j
    # As epsilon tends to zero the two means approach a ratio of 7/5.
    # Affine interpolation checks the strict brackets for 0 < eps <= 1/2.
    for eps in (Fraction(0), Fraction(1, 2)):
        for brackets, lo, hi in ((EARLY, -eps, 7 + eps), (LATE, eps, 5 - eps)):
            for k, (left, right) in enumerate(brackets):
                value = lo + (hi - lo) * k / 3
                assert left <= value <= right
                if eps:
                    assert left < value < right
