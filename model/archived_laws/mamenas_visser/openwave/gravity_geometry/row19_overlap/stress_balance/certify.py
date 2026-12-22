"""Directed integer interval arithmetic for the small returned impulse and work signs."""

from dataclasses import dataclass
from fractions import Fraction
from math import factorial, isqrt

import law


SCALE = 10**140


@dataclass(frozen=True, slots=True)
class Interval:
    lo: int
    hi: int

    def __add__(self, other):
        other = iv(other)
        return Interval(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-iv(other))

    def __rsub__(self, other):
        return iv(other) + (-self)

    def __mul__(self, other):
        other = iv(other)
        values = (
            self.lo * other.lo,
            self.lo * other.hi,
            self.hi * other.lo,
            self.hi * other.hi,
        )
        return Interval(min(values) // SCALE, -(-max(values) // SCALE))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = iv(other)
        if other.lo <= 0:
            raise ArithmeticError("denominator needs a strictly positive lower bound")
        return self * Interval(SCALE**2 // other.hi, -(-(SCALE**2) // other.lo))


def iv(x):
    if isinstance(x, Interval):
        return x
    x = Fraction(x) * SCALE
    return Interval(x.numerator // x.denominator, -(-x.numerator // x.denominator))


def sqrtiv(x):
    x = iv(x)
    return Interval(isqrt(x.lo * SCALE), isqrt(x.hi * SCALE) + 1)


def arctan_reciprocal(q):
    n = 96
    s = sum(Fraction((-1) ** k, (2 * k + 1) * q ** (2 * k + 1)) for k in range(n))
    term = Fraction(1, (2 * n + 1) * q ** (2 * n + 1))
    return iv(s) + Interval(0, iv(term).hi)  # n even, omitted term positive


def matrix_product(a, b):
    return [[sum(x * y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def matvec(a, v):
    return [sum(x * y for x, y in zip(row, v)) for row in a]


def construct(cfg):
    pi = 16 * arctan_reciprocal(5) - 4 * arctan_reciprocal(239)
    root = sqrtiv(2)
    golden = (sqrtiv(5) + 1) / 2

    def coordinate(x):
        if x in (-1, 0, 1):
            return iv(x)
        if abs(abs(x) - (1 + 5**0.5) / 2) > 1e-15:
            raise ValueError("unrecognized carrier coordinate")
        return golden if x > 0 else -golden

    pts = [[coordinate(x) for x in row] for row in cfg["ports"]]

    def turn(edge):
        a, b = (pts[i % 12] for i in edge)
        v = [-pi * (root * (x + y) + z) / 20 for x, y, z in zip(a, b, law.cross(a, b))]
        x, y, z = v
        g = [[iv(0), -z, y], [z, iv(0), -x], [-y, x, iv(0)]]
        assert max(sum(max(abs(u.lo), abs(u.hi)) for u in row) for row in g) < 2 * SCALE
        eye = [[iv(int(i == j)) for j in range(3)] for i in range(3)]
        total, power = eye, eye
        for n in range(1, 97):
            power = [[entry / n for entry in row] for row in matrix_product(power, g)]
            total = [[a + b for a, b in zip(x, y)] for x, y in zip(total, power)]
        # ||G||∞ < 2. Terms beyond 96 have ratio <1/2.
        tail = iv(Fraction(2 * 2**97, factorial(97))).hi
        r = [[a + Interval(-tail, tail) for a in row] for row in total]
        return v, r

    return turn


def truncated(r, x, active):
    a = iv(active)
    total = [iv(0)] * len(x)
    for k in range(1, 33):
        x = [(1 - a) * v + a * w for v, w in zip(x, matvec(r, x))]
        total = [u + v / (2**k) for u, v in zip(total, x)]
    return [v / Fraction(2**32 - 1, 2**32) for v in total]


def check(cfg):
    turn = construct(cfg)
    axis, _ = turn((0, 5))
    length = sqrtiv(sum(x * x for x in axis))
    axis = [x / length for x in axis]
    outer = [u * v for u in axis for v in axis]
    matrices = []
    for edge in zip(cfg["route"][1:], cfg["route"][2:]):
        _, r = turn(edge)
        r2 = [
            [r[i][k] * r[j][col] for k in range(3) for col in range(3)]
            for i in range(3)
            for j in range(3)
        ]
        matrices.append((r, r2))
    transfer = {}
    for active in (Fraction(1, 2), Fraction(15, 32)):
        v, q = axis, outer
        for r, r2 in matrices + matrices[::-1]:
            v = truncated(r, v, active)
            q = truncated(r2, q, active)
        mu = sum(a * b for a, b in zip(axis, v))
        nu = sum(a * b for a, b in zip(outer, q))
        plus, minus, mid = (1 + 2 * mu + nu) / 4, (1 - 2 * mu + nu) / 4, (1 - nu) / 2
        transfer[active] = [[plus, mid, minus], [mid, nu, mid], [minus, mid, plus]]
    exact = []
    for price in (abs, lambda x: 2 * x * x):
        result = iv(0)
        for coeff, (i, j) in zip((1, -1, -1, 1), law.WORDS):
            t = transfer[Fraction(1, 2) if i == j else Fraction(15, 32)]
            # Two equally weighted source orders, 1/2 recoils at interaction.
            result += (
                coeff
                * sum(
                    t[k][b] * price(k - a)
                    for a, b in ((i, j), (j, i))
                    for k in range(3)
                )
                / 48
            )
        result *= Fraction(2**32 - 1, 2**32) ** 24
        exact.append(result)
    # Outward rounded decimal bounds, much wider than the computed enclosures.
    brackets = [
        ("0.000173260812", "0.000173260815"),
        ("0.000652778907", "0.000652778913"),
    ]
    for x, (lo, hi) in zip(exact, brackets):
        if not iv(Fraction(lo)).hi < x.lo <= x.hi < iv(Fraction(hi)).lo:
            raise ValueError("rational sign enclosure failed")
    return [list(pair) for pair in brackets]
