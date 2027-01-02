"""Recover the mixed free and supported comparison from dated directions."""

from collections import Counter
from decimal import Decimal, localcontext
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
from runpy import run_path

LATE = (186, 188, 190, 192, 194, 196, 198)


def links():
    menu = run_path(str(Path(__file__).with_name("menu.py")))
    base, x = menu["BASE"], menu["PANEL"]
    t, c, u = [base[k] for k in "TCU"]
    counts = Counter()
    for rowset in (t["records"](), c["records"](), u["records"](t), x["records"]()):
        for row in rowset:
            books = base["decode"](row)
            arriving, paying = base["groups"](books[8], row[6], 8)
            assert len(arriving) == 200 and all(19 in part for part in arriving)
            sent = base["occurrences"](paying, 19)
            issued, received = 0, []
            for event in books[19]:
                if event == -8:
                    issued += 1
                if event == 8:
                    received.append(issued)
            assert issued == 200 and sent == received
            assert sent[0] == 3 and sent[-1] == 200
            counts[tuple(sent[-8:-1])] += 1
    assert counts == {LATE: 992}
    print("Late responses", counts)


def strict_root(x):
    y = Q(isqrt(x.numerator), isqrt(x.denominator))
    assert y * y == x > 0
    return y


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def line(p, t):
    return tuple(p[i] + p[i + 2] * t + p[i + 4] * t**2 for i in range(2))


def kernel(data):
    """Exact nullspace of the bearing constraints, columns ordered by degree."""
    m = [[w * t**i for i in range(3) for w in (-y, x)] for t, (x, y) in data]
    pivots = []
    for i in range(6):
        j = len(pivots)
        k = next((k for k in range(j, len(m)) if m[k][i]), None)
        if k is None:
            continue
        m[k], m[j] = m[j], m[k]
        row = [v / m[j][i] for v in m[j]]
        for k, v in enumerate(m):
            m[k] = [p - v[i] * q for p, q in zip(v, row, strict=True)]
        m[j] = row
        pivots.append(i)
    basis = []
    for i in range(6):
        if i not in pivots:
            v = [Q(0)] * 6
            v[i] = Q(1)
            for j, p in enumerate(pivots):
                v[p] = -m[j][i]
            basis.append(v)
    return basis


def recover(data):
    (v,) = kernel(data)
    norm = strict_root(dot(v[4:], v[4:]))
    if dot(line(v, data[0][0]), data[0][1]) > 0:
        norm = -norm
    p = [x / norm for x in v]
    axis = p[4:]
    cross = [a - dot(p[2:4], axis) * u for a, u in zip(p[2:4], axis, strict=True)]
    diameter = strict_root(dot(cross, cross))
    epoch = -dot(p[:2], cross) / diameter**2
    slope = 1 / strict_root(dot(line(p, epoch), axis))
    offset = dot(p[2:4], axis) + 2 * epoch
    return p, axis, diameter / 2, epoch, slope, offset


def dec(x):
    return Decimal(x.numerator) / Decimal(x.denominator)


def cross_ratio(data, epoch, slope):
    (a, u), (b, v), (c, w), (d, z) = data

    def area(x, y):
        return x[0] * y[1] - x[1] * y[0]

    ratio = area(u, w) * area(v, z) / (area(u, z) * area(v, w))
    ratio /= (c - a) * (d - b) / ((d - a) * (c - b))
    k = 1 / slope**2
    denom = (k - (epoch - a) * (epoch - d)) * (k - (epoch - b) * (epoch - c))
    assert 0 < ratio < 1
    assert (1 - ratio) * denom == k * (b - a) * (d - c)
    mid = (d + epoch) / 2
    earlier = (k - (mid - a) * (mid - d)) * (k - (mid - b) * (mid - c))
    assert earlier > denom > 0


def example(b, scale, shift):
    # q=log F=b(t-151.5) on the tail, u_c = -1/b at supported 19.
    length, d = Q(1, 8), Q(1, 8)
    origin = 1 / b + Q(303, 2)
    axis = [Q(-4, 5), Q(3, 5)]
    transverse = [Q(3, 5), Q(4, 5)]
    data, direct = [], []
    for i in LATE:
        t = Q(2 * i + 1, 2)
        w = t - origin
        u = -1 / b - 1 / (b**2 * w)
        v = 1 / b + 2 * d + w
        z = (v - u) / 2
        ray = tuple(length * x + z * y for x, y in zip(transverse, axis, strict=True))
        data.append((scale * t + shift, ray))
        distance = dec(length**2 + z**2).sqrt()
        outgoing = dec((u + v) / 2) + distance
        incoming = outgoing - 2 * distance
        lo, hi = ((dec(b) * (Decimal(j) - Decimal("151.5"))).exp() for j in (i, i + 1))
        assert lo < 1 + dec(b) * incoming < 1 + dec(b) * outgoing < hi
        # Independently check that both legs are null.
        for a in (incoming, outgoing):
            assert abs((a - dec(u)) * (a - dec(v)) - dec(length**2)) < Decimal("1e-60")
        direct.append((1 + dec(b) * outgoing).ln() / dec(b))
    p, n, lateral, epoch, slope, offset = recover(data[:5])
    assert (n, lateral, epoch) == (axis, scale * length, scale * origin + shift)
    assert (slope, offset) == (b / scale, scale * (2 / b + 2 * d))
    cross_ratio(data[:4], epoch, slope)
    times = []
    for s, ray in data:
        w = s - epoch
        prediction = line(p, s)
        assert tuple(a / (2 * w * scale) for a in prediction) == ray
        f = -1 / (slope * w)
        assert f > 1
        z = dot(prediction, n) / (2 * w)
        radius = dec(lateral**2 + z**2).sqrt()
        arrival = dec(f) + dec(slope) * (radius + dec(z))
        times.append(arrival.ln() / dec(slope))
    for j in (5, 6):
        delta = (times[j] - times[4]) / dec(scale)
        assert abs(delta - direct[j] + direct[4]) < Decimal("1e-60")
    assert len(kernel(data[:4])) == 2
    assert all(len(kernel(data[:4] + [sample])) == 1 for sample in data[4:])
    assert len(kernel(data[:-1] + [(data[-1][0], data[-2][1])])) == 0


def controls():
    with localcontext() as ctx:
        ctx.prec = 76
        for b in (Q(1, 6000), Q(1, 8000)):
            for scale, shift in ((Q(1), 0), (Q(7, 5), Q(-571, 3))):
                example(b, scale, shift)
    print("Four direction fits and eight held readings passed")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    controls()
    links()
