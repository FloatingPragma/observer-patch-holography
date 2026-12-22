"""Small outward-rounded real intervals for the clock/shape confidence calculation."""

import math


class Band:
    def __init__(self, low, high=None):
        self.low = float(low)
        self.high = float(low if high is None else high)
        assert self.low <= self.high

    @classmethod
    def enclosing(cls, a, b):
        return cls(math.nextafter(a, -math.inf), math.nextafter(b, math.inf))

    def __add__(self, other):
        q = band(other)
        return Band.enclosing(self.low + q.low, self.high + q.high)

    __radd__ = __add__

    def __neg__(self):
        return Band(-self.high, -self.low)

    def __sub__(self, other):
        return self + (-band(other))

    def __rsub__(self, other):
        return band(other) - self

    def __mul__(self, other):
        q = band(other)
        p = [a * b for a in (self.low, self.high) for b in (q.low, q.high)]
        return Band.enclosing(min(p), max(p))

    __rmul__ = __mul__

    def __truediv__(self, other):
        q = band(other)
        assert q.low > 0 or q.high < 0
        return self * Band.enclosing(1 / q.high, 1 / q.low)

    def __rtruediv__(self, other):
        return band(other) / self

    def __pow__(self, exponent):
        assert exponent > 0 and self.low >= 0
        return Band.enclosing(self.low**exponent, self.high**exponent)

    def mid(self):
        return (self.low + self.high) / 2

    def pair(self):
        return [self.low, self.high]

    def covers(self, value):
        return self.low <= value <= self.high


def band(x):
    return x if isinstance(x, Band) else Band(x)


def root(x):
    return x**0.5


def sqrt5_constants():
    # sin(pi/5) and sin(2pi/5) have real radical expressions.
    s = root(Band(5))
    return s, root(10 - 2 * s) / 4, root(10 + 2 * s) / 4


def shape(u, v, m):
    s, sin1, sin2 = sqrt5_constants()
    r = m / (2 * sin1)
    b = 5 * r**2 * sin2 / 2
    A = 5 * root(Band(3)) * m**2 + (5 * m / 2) * (
        root(u**2 - m**2 / 4) + root(v**2 - m**2 / 4) - root(Band(3)) * m
    )
    V = 5 * (3 + s) * m**3 / 12 + b / 3 * (
        root(u**2 - r**2) + root(v**2 - r**2) - 2 * root(m**2 - r**2)
    )
    return A, V


def volume_normalized(lengths, target):
    # Give geometric interval arithmetic the scale cancellation explicitly.
    u, v = lengths[0] / lengths[2], lengths[1] / lengths[2]
    a, volume = shape(u, v, Band(1))
    ac, vc = shape(Band(u.mid()), Band(v.mid()), Band(1))
    _, sin1, sin2 = sqrt5_constants()
    r = 1 / (2 * sin1)
    b = 5 * r**2 * sin2 / 2
    # For positive inputs x^(2/3) = cbrt(x)^2. The decimal exponent's
    # floating-point representation is padded below by an ample margin.
    ratio = (target / volume) ** (2 / 3)
    central = ac * (target / vc) ** (2 / 3)
    for x in (u, v):
        da = 5 * x / (2 * root(x**2 - 0.25))
        dv = b * x / (3 * root(x**2 - r**2))
        central += (x - x.mid()) * ratio * (da - (2 * a * dv) / (3 * volume))
    return central + Band(-1e-12, 1e-12)
