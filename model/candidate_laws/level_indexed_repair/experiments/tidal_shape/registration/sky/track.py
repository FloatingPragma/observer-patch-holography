"""Finite sky and echo tests in the proposed observer reconstruction."""

from decimal import Decimal, localcontext
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from runpy import run_path

B = run_path(str(Path(__file__).with_name("bearing.py")))


def g(k, x):
    return (k - x) / (k * (k - x) - 1)


def ratio(values):
    a, b, c = values
    return (a - b) / (b - c)


def predicted(ks, x):
    return ratio([g(k, x) for k in ks])


def fit(ks, times):
    # Inputs in order of increasing stereographic bearing. The rational
    # fixtures have roots in this bracket and are reached by bisection.
    assert ks[0] < ks[1] < ks[2]
    observed = ratio(times)
    assert observed > 0
    lo, hi = Q(0), Q(1, 4)
    assert hi < ks[0]
    for k, x in product(ks, (lo, hi)):
        assert (k * (k - x) - 1) * (times[0] - times[1]) < 0
    assert predicted(ks, lo) < observed < predicted(ks, hi)
    # In the overturned axis the same timestamps in increasing k'
    # have reciprocal ratio. The common x=0 limit excludes that fit.
    reverse = [1 / k for k in reversed(ks)]
    assert ratio(times[::-1]) < predicted(reverse, Q(0))
    for _ in range(12):
        x = (lo + hi) / 2
        d = predicted(ks, x) - observed
        if d == 0:
            break
        if d > 0:
            hi = x
        else:
            lo = x
    assert predicted(ks, x) == observed
    scale = (times[0] - times[1]) / (g(ks[0], x) - g(ks[1], x))
    origin = times[0] - scale * g(ks[0], x)
    return scale, origin, x


def dec(q):
    return Decimal(q.numerator) / Decimal(q.denominator)


def root(w, x, d, *, future):
    c = (2 + x * x) * w - 2 * d
    det = c * c - 4 * w * (w - 2 * d)
    ans = (c + (1 if future else -1) * det.sqrt()) / 2
    assert (
        (w < ans < 0 and ans - w + 2 * d > 0)
        if future
        else (ans < w < 0 and w - ans - 2 * d > 0)
    )
    assert abs((ans - w) * (ans - w + 2 * d) - x * x * ans * w) < Decimal("1e-58")
    return ans


def echoes(scale, x, last):
    # On each leg solve the original future null equation. The inverse
    # return calculation gets only the first reflection as calibration.
    with localcontext() as c:
        c.prec = 66
        unit = abs(dec(scale))
        x = dec(x)
        d = dec(scale) * x / 2
        sends = [dec(last) * i / 10 for i in (9, 8)]
        at_b = [root(w, x, d, future=True) for w in sends]
        h = unit / 10000
        back = [root(v + h, x, -d, future=True) for v in at_b]
        assert dec(last) < sends[0] < sends[1] < 0
        assert all(a < v < v + h < z for a, v, z in zip(sends, at_b, back, strict=True))
        inferred = root(back[0], x, d, future=False) - at_b[0]
        held = root(at_b[1] + inferred, x, -d, future=True)
        assert abs(inferred - h) < Decimal("1e-58")
        assert abs(held - back[1]) < Decimal("1e-58")
        assert root(at_b[1] + 2 * h, x, -d, future=True) > held


def example(q, x, b, origin):
    # Choose sky directions and generate paired emission and receipt
    # times. Rebuild the sky with the null tangent and the local frame.
    sky = [Q(i, 20) for i in ((18, 16, 15, 14) if q > 0 else (31, 32, 34, 36))]
    length = x / b
    offset = q * length
    readings = []
    for k in sky:
        y = k - x
        det = k * y - 1
        w = 2 * q * y / (b * det)
        send = 2 * q * k / (b * det)
        a, z = B["ray"](b, length, offset, send, w)
        assert a / (1 + z) == k
        readings.append((a / (1 + z), w + origin))
        # Independent quotient-rule expansion of the mixed derivative.
        num = 2 * (
            2 * det * (1 + y * y) - (k + y) * ((k + y) * (1 + y * y) + 2 * y * det)
        )
        assert num == -2 * (x * x + 2 + y * y * (3 * k * k + 2 * k * y + y * y)) < 0
    assert all(v[1] < w[1] for v, w in zip(readings, readings[1:]))
    ks, ts = zip(*sorted(readings[:3]), strict=True)
    scale, epoch, found = fit(ks, ts)
    assert (epoch, found) == (origin, x)
    assert scale * found / 2 == offset
    # Changing both q and b by the same factor preserves all late predictions.
    assert 2 * q / scale == b
    assert 2 * (q / 2) / (b / 2) == scale
    # Solve the quadratic for the fourth bearing from A's date.
    observed, t = readings[3]
    p = (t - epoch) / scale
    # y^2 + (x - 1/p)y - 1 = 0 has one positive root.
    y = observed - found
    assert y > 0 and y * y + (found - 1 / p) * y - 1 == 0
    assert (y + Q(1, 100)) ** 2 + (found - 1 / p) * (y + Q(1, 100)) - 1 != 0
    echoes(scale, found, t - epoch)


def check():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    count = 0
    for sign, i, b in product((-1, 1), range(1, 32), (Q(1, 3), Q(7, 2))):
        example(Q(sign, 100), Q(i, 128), b, Q(13, 11))
        count += 1
    assert count == 124
    print(count, "signed tilted geometries, fourth bearings and later echoes")


if __name__ == "__main__":
    check()
