"""Strict extensions and sharp clock bounds from the signed order."""
from fractions import Fraction as F
from math import lcm


def train(w, u, v):
    return {i: x for i, x in enumerate(((u, j) for j, pair in enumerate(w[u])
                                       if pair == (1, v)), 1)}


def regular(pulses, first, period):
    return {x: first+(i-1)*period for i, x in pulses.items()}


def fixed(dates):
    return {x: (s, s) for x, s in dates.items()}


def extend(pred, order, windows, strict=True):
    """Fit the entire partial order between exact lower and upper endpoints."""
    step = int(strict)
    scale = lcm(*(x.denominator for pair in windows.values() for x in pair))*(len(order)+1)
    start = min(int(left*scale) for left, _ in windows.values())-len(order)-1
    dates = {}
    for y in order:
        earliest = max((dates[x]+step for x in pred[y]), default=start)
        if y in windows:
            a, b = windows[y]
            earliest = max(earliest, int(a*scale))
            assert earliest <= b*scale
        dates[y] = earliest
    assert len(dates) == len(pred)
    assert all(dates[x]+step <= dates[y] for y in pred for x in pred[y])


def bands(past, remote, column, local, own):
    """Last remote predecessor and first remote successor of each local pulse."""
    for x in local.values():
        below = [i for i, y in remote.items() if y[1] < past[x][column]]
        above = [i for i, y in remote.items() if x[1] < past[y][own]]
        yield max(below), min(above)


def compare(pred, order, u, v, x):
    # All three pairs admit common regular dates on every purchase.
    reference = regular(u, 1, 1)
    second = regular(v, F(19, 6), F(5, 3))
    extend(pred, order, fixed(reference | second))
    extend(pred, order, fixed(reference | regular(x, F(5, 34), F(15, 17))))
    extend(pred, order, fixed(regular(v, 1, 1) | regular(x, F(-29, 26), F(7, 13))))

    # Endpoints of the open range for X17-X8 in units of X11-X8.
    # The outer intervals also equal the span from V3 to V8.
    for a, b, c, first, s, ratio in (
        (6, 9, 14, F(17, 5), F(8, 5), F(8, 3)),
        (F(20, 3), 8, 15, F(10, 3), F(5, 3), F(25, 4)),
    ):
        assert c-a == ratio*(b-a) == 5*s
        weak = reference | regular(v, first, s) | {x[8]: a, x[11]: b, x[17]: c}
        extend(pred, order, fixed(weak), strict=False)

    # Strict interior dates on the same pair of clocks, for three different ratios.
    for ratio in (F(3), F(35, 8), F(9, 2)):
        a = F(31, 5)
        span = F(25, 3)
        assert second[v[3]]-a == second[v[8]]-(a+span) == F(3, 10)
        times = {x[8]: a, x[11]: a+span/ratio, x[17]: a+span}
        extend(pred, order, fixed(reference | second | times))


def sharp(pred, order, u, v, x):
    """Boundary assignments. Convex interpolation with a strict witness gives sharpness."""
    reference = regular(u, 1, 1)
    dates = reference | regular(v, F(511, 153), F(5, 3)) | regular(x, F(1, 9), F(15, 17))
    e = F(1, 306)
    assert F(227, 17)-F(40, 3) == 6*e
    extend(pred, order, {y: (t-e, t+e) for y, t in dates.items()}, strict=False)

    for r, e in ((F(35, 8), F(231, 626)), (F(9, 2), F(7, 18))):
        s = (14-4*e)/16
        assert (3*r-9)*s == 2*r*e
        nominal = regular(x, 2+2*e-2*s, s)
        a = nominal[x[8]]+e
        b = nominal[x[11]]-e
        c = nominal[x[17]]+e
        assert c-a == r*(b-a)
        dv = (c-a)/5
        centres = reference | nominal | regular(v, a-2*dv, dv)
        exact = {x[8]: a, x[11]: b, x[17]: c, v[3]: a, v[8]: c}
        assert all(abs(t-centres[y]) <= e for y, t in exact.items())
        intervals = {y: (t-e, t+e) for y, t in centres.items()}
        extend(pred, order, intervals | fixed(exact), strict=False)


def check(data, order, past, matched):
    w, pred, rc, _ = data
    u, v, x = train(w, 75, 54), train(w, 81, 112), train(w, 54, 75)
    assert (len(u), len(v), len(x)) == (17, 9, 19)
    arrivals = {8: rc[54, 55], 11: rc[54, 63], 17: rc[54, 79]}
    assert all(x[i] == t for i, t in arrivals.items())
    if matched:
        assert (v[3], v[8]) == (rc[81, 34], rc[81, 51])
    assert list(bands(past, u, 1, v, 2)) == [
        (1, 4), (3, 5), (6, 7), (8, 10), (9, 11), (10, 12), (13, 14), (14, 15), (16, 17)]
    assert list(bands(past, u, 1, arrivals, 0)) == [(6, 7), (8, 9), (14, 15)]
    for left, right in ((v[2], u[5]), (v[8], u[15]), (u[1], x[2]), (u[16], x[19]),
                        (x[16], v[7]), (x[3], u[2]), (x[8], v[3]), (x[17], v[8])):
        assert left[1] < past[right][(54, 75, 81).index(left[0])]
    compare(pred, order, u, v, x)
    sharp(pred, order, u, v, x)
