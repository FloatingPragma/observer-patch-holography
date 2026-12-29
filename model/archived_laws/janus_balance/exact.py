"""Exact ticket cuts for rational multiples of one and sqrt(5)."""

from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache, total_ordering
from math import isqrt, lcm


def pair(k):
    if isinstance(k, Q):
        return k
    if isinstance(k, (int, Fraction)):
        return Q(k)
    raise TypeError("Use exact rational coefficients")


@total_ordering
@dataclass(frozen=True, eq=False)
class Q:
    a: Fraction = Fraction(0)
    b: Fraction = Fraction(0)

    def __post_init__(self):
        if not all(isinstance(v, (int, Fraction)) for v in (self.a, self.b)):
            raise TypeError("Inexact coefficient")
        object.__setattr__(self, "a", Fraction(self.a))
        object.__setattr__(self, "b", Fraction(self.b))

    def __hash__(self):
        return hash((self.a, self.b)) if self.b else hash(self.a)

    def __eq__(self, v):
        if isinstance(v, Q):
            return self.a == v.a and self.b == v.b
        if isinstance(v, (int, Fraction)):
            return not self.b and self.a == v
        return NotImplemented

    def __neg__(self):
        return Q(-self.a, -self.b)

    def __add__(self, v):
        v = pair(v)
        return Q(self.a + v.a, self.b + v.b)

    __radd__ = __add__

    def __sub__(self, v):
        return self + (-pair(v))

    def __rsub__(self, v):
        return pair(v) + (-self)

    def __mul__(self, v):
        v = pair(v)
        return Q(self.a * v.a + 5 * self.b * v.b, self.a * v.b + self.b * v.a)

    __rmul__ = __mul__

    def __truediv__(self, v):
        v = pair(v)
        d = v.a * v.a - 5 * v.b * v.b
        return self * Q(v.a / d, -v.b / d)

    def __lt__(self, v):
        d = self - v
        a, b = d.a, d.b
        if b >= 0:
            return a < 0 and a * a > 5 * b * b
        return a <= 0 or a * a < 5 * b * b

    def __abs__(self):
        return -self if self < 0 else self

    def coefficients(self):
        scale = lcm(self.a.denominator, self.b.denominator)
        return [int(scale * self.a), int(scale * self.b), scale]


ROOT = Q(0, 1)


@lru_cache(maxsize=256)
def cuts(weights, scale):
    result = []
    z = Q()
    for w in weights:
        if w < 0:
            raise ValueError("Negative ticket weight")
        z += w
        a, b, d = z.coefficients()
        root = isqrt(5 * (b * scale) ** 2)
        floor = (a * scale + (root if b >= 0 else -root - 1)) // d
        result.append((floor, b != 0 or (a * scale) % d != 0))
    if z != 1:
        raise ValueError("Ticket weights do not sum to one")
    return result


def word64(value):
    if not isinstance(value, int) or not 0 <= value < 1 << 64:
        raise ValueError("Invalid 64-bit ticket")
    return value


def choose(weights, words):
    """Stop only when the entire dyadic interval belongs to one choice."""
    n = 1 << 64
    scale, ticket = 1, 0
    for word in words:
        ticket = ticket * n + word64(word)
        scale *= n
        for i, (bound, crosses) in enumerate(cuts(weights, scale)):
            if ticket < bound:
                return i
            if ticket == bound and crosses:
                break
    raise ValueError("Need a longer ticket")
