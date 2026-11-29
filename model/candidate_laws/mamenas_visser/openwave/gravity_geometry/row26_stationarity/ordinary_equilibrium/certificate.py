"""Rational enclosures for ordinary calibration and the curvature along a fixed-volume shape."""

from fractions import Fraction as F
from math import isqrt


class Interval:
    def __init__(self, lo, hi=None):
        self.lo = F(lo)
        self.hi = self.lo if hi is None else F(hi)
        assert self.lo <= self.hi

    def __add__(self, other):
        b = interval(other)
        return Interval(self.lo + b.lo, self.hi + b.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-interval(other))

    def __rsub__(self, other):
        return interval(other) + (-self)

    def __mul__(self, other):
        b = interval(other)
        q = [a * v for a in (self.lo, self.hi) for v in (b.lo, b.hi)]
        return Interval(min(q), max(q))

    __rmul__ = __mul__

    def __truediv__(self, other):
        b = interval(other)
        assert b.hi < 0 or b.lo > 0
        return self * Interval(1 / b.hi, 1 / b.lo)

    def __rtruediv__(self, other):
        return interval(other) / self

    def sqrt(self):
        assert self.lo > 0
        scale = 2**110

        def down(q):
            return isqrt(q.numerator * scale**2 // q.denominator)

        return Interval(F(down(self.lo), scale), F(down(self.hi) + 1, scale))

    def display(self):
        # Decimal endpoints are rounded out to 11 decimal places.
        unit = 10**11
        return [
            float((self.lo * unit).__floor__() / unit),
            float((self.hi * unit).__ceil__() / unit),
        ]


def interval(v):
    return v if isinstance(v, Interval) else Interval(v)


def atanh_interval(r):
    if r < 0:
        return -atanh_interval(-r)
    assert 0 <= r < 1
    n = 40
    s = sum(r ** (2 * i + 1) / (2 * i + 1) for i in range(n))
    return Interval(s, s + r ** (2 * n + 1) / ((2 * n + 1) * (1 - r * r)))


class Jet:
    """Value and first two derivatives with respect to the registered strain."""

    def __init__(self, v, d=0, dd=0):
        self.v, self.d, self.dd = map(interval, (v, d, dd))

    def __add__(self, other):
        y = jet(other)
        return Jet(self.v + y.v, self.d + y.d, self.dd + y.dd)

    __radd__ = __add__

    def __neg__(self):
        return Jet(-self.v, -self.d, -self.dd)

    def __sub__(self, y):
        return self + -jet(y)

    def __rsub__(self, y):
        return jet(y) + -self

    def __mul__(self, other):
        y = jet(other)
        return Jet(
            self.v * y.v,
            self.d * y.v + self.v * y.d,
            self.dd * y.v + 2 * self.d * y.d + self.v * y.dd,
        )

    __rmul__ = __mul__

    def sqrt(self):
        z = self.v.sqrt()
        dz = self.d / (2 * z)
        return Jet(z, dz, (self.dd - 2 * dz * dz) / (2 * z))


def jet(v):
    return v if isinstance(v, Jet) else Jet(v)


def shape(u, d):
    a = F(1, 2) * u
    b = F(1, 2) * (a + (2 * d * d - 3 * a * a).sqrt())
    area = 2 * d * d * Interval(3).sqrt() + 3 * u * (4 * d * d - u * u).sqrt()
    v = F(4, 3) * (a * a * a + b * b * b) + 4 * a * b * b
    return area, v


def covariance(rho, edges, matched):
    pairs = [frozenset(e) for e in edges]
    dimers = [e for e, c in zip(pairs, matched, strict=True) if c]

    def moment(indices):
        if any(len(indices & e) == 1 for e in dimers):
            return F(0)
        return rho ** sum(e <= indices for e in dimers)

    return [
        [
            sum(
                moment(a ^ b) - moment(a) * moment(b)
                for i, a in enumerate(pairs)
                if matched[i] == g
                for j, b in enumerate(pairs)
                if matched[j] == h
            )
            for h in (True, False)
        ]
        for g in (True, False)
    ]


def certificate(rho, edges, match):
    base = F(45, 32)
    gain = F(9, 32)
    u = base + gain * rho
    a, vu = shape(Jet(u, 1), Jet(base))
    ad, vd = shape(Jet(u), Jet(base, 1))
    D1 = -gain * vu.d / vd.d
    _, along = shape(Jet(u, gain), Jet(base, D1))
    D2 = -along.dd / vd.d
    actual, volume = shape(Jet(u, gain), Jet(base, D1, D2))
    assert volume.d.lo <= 0 <= volume.d.hi and volume.dd.lo <= 0 <= volume.dd.hi
    eta = 6 * atanh_interval(rho) / actual.d
    mu = eta * ad.d / vd.d
    cov = covariance(rho, edges, match)
    y1 = Interval(6)
    y2 = 24 * D1 / gain
    (m, n), (o, s) = cov
    assert n == o and m * s - n * n > 0
    info = (s * y1 * y1 - 2 * n * y1 * y2 + m * y2 * y2) / (m * s - n * n)
    second = eta * actual.dd - info
    return {
        "eta": eta.display(),
        "volume_coefficient": mu.display(),
        "constant_volume_dA": actual.d.display(),
        "constant_volume_dS": (-6 * atanh_interval(rho)).display(),
        "squared_score": info.display(),
        "constant_volume_area_second": actual.dd.display(),
        "generalized_entropy_second": second.display(),
        "covariance_sums": [[str(v) for v in line] for line in cov],
    }
