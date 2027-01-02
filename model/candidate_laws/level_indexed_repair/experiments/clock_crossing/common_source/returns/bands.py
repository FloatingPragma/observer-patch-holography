"""Two chains of latest foreign credits. No dates, shared clock or network input."""

from fractions import Fraction
from itertools import accumulate


def valid(a, b):
    """a[i-1] is the last B credit known on A credit i. Zero denotes none."""
    for x, y in ((a, b), (b, a)):
        if not x or any(u > v for u, v in zip(x, x[1:])):
            return False
        for i, j in enumerate(x, 1):
            if not (0 <= j <= len(y)) or (j and y[j-1] >= i):
                return False
    return True


def enclosures(a, b):
    """Tight A[i] < B[k] < B[l] < A[j] for each k,j. Include latest marks only."""
    for k, i in enumerate(b, 1):
        if i:
            for j in range(i+1, len(a)+1):
                l = a[j-1]
                if l > k:
                    yield i, k, l, j


def biggest(a, b):
    return max(((Fraction(l-k, j-i), (i, k, l, j)) for i, k, l, j in enclosures(a, b)),
               default=(Fraction(0), None))


def fits(a, b, first, second):
    """Each band lists the allowed closed interval for each consecutive gap."""
    assert valid(a, b)
    for x, row in ((a, first), (b, second)):
        assert len(row) == len(x)-1 and all(0 < lo <= hi for lo, hi in row)
    for x, y, outer, inner in ((a, b, first, second), (b, a, second, first)):
        limit = list(accumulate((hi for _, hi in outer), initial=0))
        floor = list(accumulate((lo for lo, _ in inner), initial=0))
        for i, k, l, j in enclosures(x, y):
            if limit[j-1]-limit[i-1] <= floor[l-1]-floor[k-1]:
                return False
    return True


def dates(a, b, first, second):
    """Independent witness by relaxation, for integer bands. Return None if infeasible."""
    assert valid(a, b)
    n = len(a)+len(b)
    unit = n+1
    arcs = []
    for reports, bounds, here, there in ((a, first, 0, len(a)), (b, second, len(a), 0)):
        assert len(bounds) == len(reports)-1
        for i, (lo, hi) in enumerate(bounds, here):
            assert 0 < lo <= hi and isinstance(lo, int) and isinstance(hi, int)
            arcs.extend([(i, i+1, lo*unit), (i+1, i, -hi*unit)])
        for i, j in enumerate(reports, here):
            if j:
                arcs.append((there+j-1, i, 1))
    # Every simple cycle has at most n strict edges. One extra unit
    # per strict edge cannot outweigh a single unit of integer slack.
    t = [0]*n
    for _ in range(n):
        changed = False
        for u, v, w in arcs:
            if t[v] < t[u]+w:
                t[v] = t[u]+w
                changed = True
        if not changed:
            assert all(t[v] >= t[u]+w for u, v, w in arcs)
            return tuple(Fraction(z, unit) for z in t)
    return None
