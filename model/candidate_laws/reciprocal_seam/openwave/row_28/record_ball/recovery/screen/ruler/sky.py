"""Outward interval checks on three addressed corner directions."""

from fractions import Fraction as Q
from mpmath import mp
from mpmath.ctx_iv import MPIntervalContext

from .. import read as screen

V = MPIntervalContext()
V.dps = 330


def ratio(q):
    return V.mpf(q.numerator) / q.denominator


def box(x, scale=10**9):
    y = x * scale
    # A binary guess is used only for a proposed endpoint.
    a, b = int(float(y.a)) - 1, int(float(y.b)) + 2
    assert a <= y <= b
    return [a, b]


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def add(a, b):
    return tuple(x + y for x, y in zip(a, b, strict=True))


def mul(k, a):
    return tuple(k * x for x in a)


def unit(a):
    return mul(1 / V.sqrt(dot(a, a)), a)


def roots():
    h = (1 + V.sqrt(5)) / 2
    return [unit(v) for v in [(-1, h, 0), (0, 1, h), (1, h, 0)]]


def descend(path, tri, geodesic):
    a, b, c = tri
    for d in path:

        def mid(x, y):
            r = add(x, y)
            return unit(r) if geodesic else mul(Q(1, 2), r)

        u, v, w = mid(a, b), mid(b, c), mid(c, a)
        a, b, c = ((a, u, w), (b, v, u), (c, w, v), (u, v, w))[d]
    return a, b, c


def theta_box(a, s):
    # A floating-point root supplies a narrow bracket. Interval tests of
    # the monotone residual certify containment independently of the solve.
    with mp.workdps(135):
        c = 1 / mp.sqrt(5)
        alpha = mp.sqrt(2 * (1 + 2 * c) / (3 * (1 + c)))
        d = mp.mpf(s.numerator) / s.denominator
        z = mp.findroot(
            lambda x: x - mp.asin(alpha * mp.sin(x)) - (2 * d - 1) * mp.pi / 30,
            (2 * d - 1) * mp.pi / 3,
            solver="newton",
        )
        scale = 10**105
        guess = int(z * scale)
    lo, hi = V.mpf(guess - 2) / scale, V.mpf(guess + 2) / scale

    def residual(x):
        p = a * V.sin(x)
        return x - V.atan2(p, V.sqrt(1 - p * p)) - (2 * ratio(s) - 1) * V.pi / 30

    assert -V.pi / 3 < lo < hi < V.pi / 3
    assert residual(lo) < 0 < residual(hi)
    return V.mpf([lo.a, hi.b])


def balanced(bary):
    v = roots()
    w = unit(add(add(v[0], v[1]), v[2]))
    i = min(range(3), key=bary.__getitem__)
    j, k = (i + 1) % 3, (i + 2) % 3
    t = 1 - 3 * bary[i]
    s = (bary[k] - bary[i]) / t
    assert 0 < s < 1 and 0 < t < 1
    q = unit(add(v[j], v[k]))
    a = dot(q, w)
    x, y = unit(add(q, mul(-a, w))), unit(add(v[k], mul(-1, v[j])))
    theta = theta_box(a, s)
    c = V.cos(theta)
    edge = a * c / V.sqrt(1 - a * a * (1 - c * c))
    z = 1 - ratio(t * t) * (1 - edge)
    return add(mul(z, w), mul(V.sqrt(1 - z * z), add(mul(c, x), mul(V.sin(theta), y))))


def aspect(d):
    assert d >= 0
    return V.sqrt(d + 1) + V.sqrt(d)


def triangle(tri):
    chords = []
    angles = []
    for x, y in zip(tri, tri[1:] + tri[:1], strict=True):
        gap = add(x, mul(-1, y))
        chord = dot(gap, gap)
        assert chord > 0
        chords.append(chord)
        angles.append((2 * V.atan2(V.sqrt(chord), V.sqrt(4 - chord))) ** 2)
    out = {}
    for name, lengths in (("chord", chords), ("arc", angles)):
        a, b, c = lengths
        det = a * b - (c - a - b) ** 2 / 4
        d = (a + b + c) ** 2 / (12 * det) - 1
        out[name] = dict(
            squared_edges_times_10_122=[box(x * 10**122) for x in lengths],
            anisotropy=box(d),
            aspect=box(aspect(d)),
        )
    assert out["arc"] == out["chord"]
    return out["arc"]


def chart():
    path = screen.track(screen.isolation.RECEIVER)
    mid = descend(path, roots(), True)
    flat = descend(path, [(1, 0, 0), (0, 1, 0), (0, 0, 1)], False)
    equal = tuple(balanced(p) for p in flat)
    return dict(midpoint=triangle(mid), equal_area=triangle(equal))
