"""Directed enclosures for the three-dimensional posted rotations."""

from dataclasses import dataclass
from decimal import Context, Decimal, ROUND_CEILING, ROUND_FLOOR
from functools import cache

DOWN = Context(prec=55, rounding=ROUND_FLOOR)
UP = Context(prec=55, rounding=ROUND_CEILING)
MID = Context(prec=55)
GRID = 10**25


@dataclass(frozen=True, slots=True)
class Enclosed:
    lower: Decimal
    upper: Decimal

    def __add__(self, other):
        return Enclosed(
            DOWN.add(self.lower, other.lower), UP.add(self.upper, other.upper)
        )

    def __neg__(self):
        return Enclosed(self.upper.copy_negate(), self.lower.copy_negate())

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        xs = (self.lower, self.upper)
        ys = (other.lower, other.upper)
        return Enclosed(
            min(DOWN.multiply(x, y) for x in xs for y in ys),
            max(UP.multiply(x, y) for x in xs for y in ys),
        )

    def __truediv__(self, other):
        assert other.lower > 0 or other.upper < 0
        inverse = Enclosed(
            DOWN.divide(Decimal(1), other.upper),
            UP.divide(Decimal(1), other.lower),
        )
        return self * inverse

    def square(self):
        return self * self

    def root(self):
        assert self.lower > 0
        # Decimal square root is correctly rounded to nearest, regardless
        # of the selected context rounding. Step outward on both sides.
        return Enclosed(
            DOWN.next_minus(DOWN.sqrt(self.lower)),
            UP.next_plus(UP.sqrt(self.upper)),
        )

    def widened(self, other):
        magnitude = max(other.lower.copy_abs(), other.upper.copy_abs())
        return self + Enclosed(magnitude.copy_negate(), magnitude)

    def to_grid(self):
        return (
            int(
                DOWN.multiply(self.lower, Decimal(GRID)).to_integral_value(
                    rounding=ROUND_FLOOR
                )
            ),
            int(
                UP.multiply(self.upper, Decimal(GRID)).to_integral_value(
                    rounding=ROUND_CEILING
                )
            ),
        )


@cache
def point(value):
    x = Decimal(value)
    return Enclosed(x, x)


ZERO, ONE, TWO = map(point, (0, 1, 2))


def arctan_inverse(r):
    x = ONE / point(r)
    step = -x.square()
    term = x
    total = term
    for k in range(1, 72):
        term = term * step
        total += term / point(2 * k + 1)
    return total.widened(term * step / point(145))


# Machin's identity and an alternating remainder enclose pi without
# trusting a platform trigonometric function.
PI = point(16) * arctan_inverse(5) - point(4) * arctan_inverse(239)
ROOT3 = point(3).root()
ROOT3_GRID = ROOT3.to_grid()


def sincos(x):
    assert 0 < x.lower <= x.upper < 4
    step = -x.square()
    sine, cosine = x, ONE
    s, c = x, ONE
    for k in range(1, 59):
        s = s * step / point((2 * k) * (2 * k + 1))
        c = c * step / point((2 * k - 1) * (2 * k))
        sine += s
        cosine += c
    # The next term bounds the remainder uniformly on the whole input
    # interval, since all subsequent Taylor terms decrease on [0,4].
    return (
        sine.widened(s * step / point(118 * 119)),
        cosine.widened(c * step / point(117 * 118)),
    )


def matmul(left, right):
    return tuple(
        tuple(
            sum((a * b for a, b in zip(row, col, strict=True)), ZERO)
            for col in zip(*right, strict=True)
        )
        for row in left
    )


IDENTITY = tuple(tuple(point(int(i == j)) for j in range(3)) for i in range(3))


def hat(axis):
    x, y, z = axis
    return ((ZERO, -z, y), (z, ZERO, -x), (-y, x, ZERO))


def cross(left, right):
    return tuple(
        left[i] * right[j] - left[j] * right[i] for i, j in ((1, 2), (2, 0), (0, 1))
    )


def generator(left, right, count):
    square = point(min(count, 4)) / TWO
    setting = square.root()
    return tuple(
        -(setting * (x + y) / point(4) + square * z / point(8))
        for x, y, z in zip(left, right, cross(left, right), strict=True)
    )


def length(axis):
    return sum((v.square() for v in axis), ZERO).root()


def rotation(left, right, count):
    if count == 0 or left == tuple(-x for x in right):
        return IDENTITY
    axis = generator(left, right, count)
    # Routing can book two identical port labels. Their cross product
    # then vanishes, but their sum still gives a nonzero rotation axis.
    norm = length(axis)
    hand = hat(axis)
    hand2 = matmul(hand, hand)
    sine, cosine = sincos(PI * norm / point(5))
    a, b = sine / norm, (ONE - cosine) / norm.square()
    return tuple(
        tuple(IDENTITY[i][j] + a * hand[i][j] + b * hand2[i][j] for j in range(3))
        for i in range(3)
    )


def diagonal(word, normal):
    skew = hat(normal)
    middle = sum(
        (normal[i] * word[i][j] * normal[j] for i in range(3) for j in range(3)), ZERO
    )
    trace = sum((word[i][i] for i in range(3)), ZERO)
    signed = -sum((skew[i][j] * word[j][i] for i in range(3) for j in range(3)), ZERO)
    return (trace - middle) / TWO, signed / TWO, middle


def advance(gate, centre, error):
    # The exact gate is orthogonal, so multiplying the previous error
    # by it does not amplify the operator norm. Only the new local
    # rounding enclosure accumulates.
    product = matmul(gate, centre)
    middle = tuple(
        tuple(MID.divide(MID.add(x.lower, x.upper), Decimal(2)) for x in row)
        for row in product
    )
    delta = max(
        max(UP.subtract(c, x.lower), UP.subtract(x.upper, c))
        for row, centres in zip(product, middle, strict=True)
        for x, c in zip(row, centres, strict=True)
    )
    return (
        tuple(tuple(Enclosed(x, x) for x in row) for row in middle),
        UP.add(error, UP.multiply(Decimal(3), delta)),
    )


def with_error(matrix, error):
    margin = Enclosed(error.copy_negate(), error)
    return tuple(tuple(x + margin for x in row) for row in matrix)


def int_product(x, y):
    all_products = [a * b for a in x for b in y]
    return min(all_products), max(all_products)


def int_sub(x, y):
    return x[0] - y[1], x[1] - y[0]


def residuals(left, right):
    """Use only exact integers after the prefix enclosures are deposited."""
    lre, lim = left
    rre, rim = right
    real = int_sub(int_product(lre, rre), int_product(lim, rim))
    apart, bpart = int_product(lre, rim), int_product(lim, rre)
    imag = ((apart[0] + bpart[0]) * GRID, (apart[1] + bpart[1]) * GRID)
    root = int_product(real, ROOT3_GRID)
    return int_sub(imag, root), (imag[0] + root[0], imag[1] + root[1])
