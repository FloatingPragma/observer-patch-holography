"""Sharp interval errors for two counters compared at a third payer's tickets."""

from fractions import Fraction


def prefix(tape, a, b, marker):
    """Cumulative A+B and B through each marked credit."""
    n = y = 0
    out = []
    for p in tape:
        if p == marker:
            out.append((n, y))
        if p == a or p == b:
            n += 1
        if p == b:
            y += 1
    return out


def widest(points, t):
    """Return a supporting line c + m*t, and its two marks in receipt order."""
    d, q = t.denominator, t.numerator
    values = [d*y-q*n for n, y in points]
    i, j = values.index(max(values)), values.index(min(values))
    return points[i][1]-points[j][1], points[j][0]-points[i][0], i+1, j+1


def fit(points):
    """Exact minimum range of B - t(A+B). Return a two-interval certificate."""
    assert points and points[-1][1] > points[0][1]
    assert points[-1][0]-points[0][0] > points[-1][1]-points[0][1]
    left = widest(points, Fraction(0))
    right = widest(points, Fraction(1))
    while True:
        assert left[1] < 0 < right[1]
        t = Fraction(left[0]-right[0], right[1]-left[1])
        assert 0 < t < 1
        err = left[0]+left[1]*t
        line = widest(points, t)
        if line[0]+line[1]*t == err:
            return t, err, left, right
        if line[1] < 0:
            left = line
        else:
            right = line
