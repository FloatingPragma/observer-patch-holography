"""A rigorous interval for the quadratic norming constant on the 25 clock nodes."""

from fractions import Fraction as F
from functools import cache
from math import factorial, isqrt, lcm

D = 10**24
PI = 3141592653589793238462643
ERROR = F(1, 10**16)
LOW = F(199055120424, 10**11)
HIGH = F(199055120425, 10**11)
# Zero-based ring-major order. These are witnesses, chosen by numerical search.
BASES = (
    (1, 2, 11, 12, 13, 14, 20, 21, 23),
    (3, 10, 11, 12, 13, 14, 20, 21, 24),
    (7, 9, 10, 11, 12, 15, 18, 19, 24),
    (6, 8, 10, 11, 12, 14, 18, 19, 22),
    (7, 10, 11, 12, 13, 14, 15, 19, 22),
    (5, 8, 11, 12, 13, 15, 16, 19, 20),
)


def constants():
    # Machin's identity. Alternating series truncated after 20 terms.
    def atan(n):
        return sum(F((-1) ** j, (2 * j + 1) * n ** (2 * j + 1)) for j in range(20))

    approx = 16 * atan(5) - 4 * atan(239)
    assert abs(D * approx - PI) + F(20 * D, 41 * 5**41) < 1
    assert PI + 1 < F(22, 7) * D
    assert 4**42 * D < factorial(42)
    assert sum(F(4 ** (2 * i), factorial(2 * i)) for i in range(21)) < 28


@cache
def cosine(t):
    # Integer for D cos(pi*t). Taylor recurrence with at most one unit lost per step.
    a = (t + 1) % 2 - 1
    x = (PI * a.numerator) // a.denominator
    assert abs(x) < 4 * D
    value = term = D
    for j in range(2, 41, 2):
        term = (-term * x * x) // (D * D * j * (j - 1))
        value += term
    return value


def features(z, r, phi):
    x = r * cosine(phi) // D
    y = r * cosine(F(1, 2) - phi) // D
    return (
        D,
        x,
        y,
        z,
        x * y // D,
        x * z // D,
        y * z // D,
        (x * x - y * y) // D,
        z * z // D,
    )


def nodes():
    s = isqrt(70 * D * D)
    a, b = (isqrt((35 * D + j * 2 * s) * D // 63) for j in (1, -1))
    for j, z in enumerate((-a, -b, 0, b, a)):
        r = isqrt(D * D - z * z)
        for k in range(5):
            yield features(z, r, F(2 * (j + 5 * k), 25))


def inverse(rows):
    # Exact inverse, one common denominator. Verify it by multiplication.
    a = [
        [F(x) for x in row] + [F(i == j) for j in range(9)]
        for i, row in enumerate(rows)
    ]
    for i in range(9):
        k = next(k for k in range(i, 9) if a[k][i])
        a[i], a[k] = a[k], a[i]
        a[i] = [x / a[i][i] for x in a[i]]
        for j in range(9):
            if j != i:
                a[j] = [x - a[j][i] * y for x, y in zip(a[j], a[i])]
    den = lcm(*(v.denominator for row in a for v in row[9:]))
    columns = list(zip(*[[int(den * v) for v in row[9:]] for row in a]))
    assert all(
        dot(row, col) == den * (i == j)
        for i, row in enumerate(rows)
        for j, col in enumerate(columns)
    )
    return den, columns


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def reference(table):
    # A physical reference witness. Rows give I,X,Y,Z coefficients of
    # the real and imaginary Hermitian parts, each divided by 4*scale.
    scale = 10**12
    a = (-1053443326, 221672670512, -116798484423, 392484408066)
    b = (-151815190468, -694870841497, -1472596435655, -40534570237)
    r = 1180132165540
    assert sum(map(abs, a + b)) < 4 * scale and 0 < r < 16 * scale

    def value(f):
        return dot(a, f[:4]) ** 2 + dot(b, f[:4]) ** 2 - r * scale * D**2

    t, p = F(492185526174, scale), F(359729227606, scale)
    y = features(cosine(t), cosine(F(1, 2) - t), p)
    margin = 3 * ERROR * D**2 * sum(map(abs, a + b)) ** 2
    lower = F(1990507109, 10**9)
    assert value(y) - margin > lower * (max(abs(value(v)) for v in table) + margin)
    print("Physical reference ratio above", lower)


def check():
    constants()
    table = list(nodes())
    reference(table)
    inverses = [inverse([table[i] for i in ids]) for ids in BASES]

    @cache
    def cost(i, j):
        theta = i / 2
        y = features(cosine(theta), cosine(F(1, 2) - theta), 2 * j / 5)
        return min(F(sum(abs(dot(y, c)) for c in cols), d) for d, cols in inverses)

    def cover(i, j, h, depth):
        b = max(cost(u, v) for u in (i, i + h) for v in (j, j + h))
        drift = 18 * (1 + b) * ERROR + F(203, 100) * h * h
        if b + drift * HIGH < HIGH:
            return 1
        assert depth < 24
        d = h / 2
        return sum(cover(u, v, d, depth + 1) for u in (i, i + d) for v in (j, j + d))

    leaves = cover(F(0), F(0), F(1), 0)
    # One witness in the full space of real quadratics.
    w = (
        2000000000000,
        2105168591145,
        4473710978915,
        68492395702,
        19947465849490,
        2251006693299,
        371421785814,
        -8250989445264,
        -11969357864385,
    )
    t, p = F(492076221120, 10**12), F(359737664813, 10**12)
    point = features(cosine(t), cosine(F(1, 2) - t), p)
    margin = ERROR * D * sum(map(abs, w))
    assert dot(w, point) - margin > LOW * (max(abs(dot(w, a)) for a in table) + margin)
    print(leaves, "boxes,", cost.cache_info().currsize, "corner bounds")
    print(LOW, "< quadratic constant <", HIGH)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
