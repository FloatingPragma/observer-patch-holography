"""Rational cover for visibility on a two-level ball. See THIRTY.md."""

from fractions import Fraction as F
from functools import cache
from itertools import product
from math import prod
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
# Zero-based ring-major order, then south and north poles. Search witnesses only.
BASES = (
    (5, 7, 8, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 22, 23, 25),
    (1, 3, 5, 9, 10, 11, 12, 15, 16, 17, 19, 20, 21, 23, 24, 25, 26),
    (0, 1, 4, 5, 6, 7, 9, 10, 12, 14, 15, 16, 18, 19, 21, 23, 24),
    (1, 6, 7, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 22, 24, 25),
    (0, 1, 2, 5, 6, 7, 8, 10, 11, 13, 15, 16, 17, 18, 20, 22, 24),
    (1, 3, 4, 5, 7, 9, 10, 13, 14, 15, 16, 17, 19, 20, 21, 23, 24),
    (1, 4, 5, 6, 7, 9, 10, 12, 13, 14, 15, 16, 17, 19, 21, 23, 24),
    (0, 1, 3, 5, 6, 7, 9, 10, 11, 13, 15, 17, 18, 19, 20, 22, 24),
    (2, 5, 7, 8, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 23, 25),
)
GENERAL = (
    (0, 2, 3, 5, 6, 7, 8, 10, 11, 12, 13, 14, 15, 16, 17, 19, 20, 23, 24),
    (1, 4, 5, 6, 8, 9, 10, 11, 12, 13, 15, 16, 19, 20, 21, 22, 23, 25, 26),
    (0, 1, 3, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 19, 20, 22, 23, 24, 26),
    (0, 1, 3, 4, 5, 7, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 22, 24),
    (2, 3, 4, 5, 6, 8, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 21, 23, 24),
    (0, 5, 6, 7, 8, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 21, 23, 24, 25),
    (0, 2, 6, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 23, 24, 25),
    (2, 3, 4, 5, 6, 8, 10, 12, 13, 14, 15, 16, 17, 19, 20, 21, 23, 24, 25),
    (1, 4, 5, 7, 8, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 22, 23, 24, 25),
    (0, 2, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 19, 20, 23, 24),
)
D = 10**24
R = 10**16
BROAD = F(2835, 1000)
LIMIT = F(266879839, 10**8)
LOW = F(266879838, 10**8)


def feature(x, y, z, broad):
    def chain(a, n):
        for j in range(n):
            yield a
            a = a * z // D

    xx = (x * x - y * y) // D
    xy = 2 * x * y // D
    return (
        *chain(D, 5),
        *chain(x, 4),
        *chain(y, 4),
        xx,
        *((xx * z // D,) if broad else ()),
        xx * z * z // D**2,
        xy,
        *((xy * z // D,) if broad else ()),
        xy * z * z // D**2,
    )


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def inverse(table):
    """Rounded candidate inverse, certified independently by its product."""
    n = len(table)
    assert n <= 19 and all(len(row) == n for row in table)
    a = [list(v) + [D * R * int(i == j) for j in range(n)] for i, v in enumerate(table)]
    den = 1
    for i in range(n):
        k = next(j for j in range(i, n) if a[j][i])
        a[i], a[k] = a[k], a[i]
        for j in range(n):
            if j != i:
                a[j] = [
                    (a[i][i] * x - a[j][i] * y) // den
                    for x, y in zip(a[j], a[i], strict=True)
                ]
        den = a[i][i]
    rows = [[v // den for v in r[n:]] for r in a]
    assert max(sum(map(abs, row)) for row in rows) < 1000 * R
    cols = tuple(zip(*rows, strict=True))
    for i, v in enumerate(table):
        residual = sum(abs(dot(v, c) - D * R * (i == j)) for j, c in enumerate(cols))
        assert 10**13 * residual < D * R
    return cols


@cache
def diameter(z):
    points = (-8, -5, 0, 5, 8)
    return sum(
        abs(prod(F(8 * z - b * D, (a - b) * D) for b in points if a != b))
        for a in points
    ) + F(1, 10**15)


def quad(a, b, d):
    """Largest of (a+b)t/2 + ((a-b)/2 - d)t² + d on 0 ≤ t ≤ 1."""
    p = (a + b) / 2
    q = d - (a - b) / 2
    assert p >= 0
    return d + p * p / (4 * q) if p < 2 * q else a


def lower(nodes, cosine, broad):
    """Witness on the polynomial space. No factorization into clock responses."""
    w = (
        0,
        2105168591145,
        4473710978915,
        1311346426710,
        -6250989445264,
        10250989445264,
        0,
        19947465849490,
        15928763669920,
        48509920212251,
        -5346385867397,
        -13113576456846,
        -2843480390320,
        -15215838855345,
        -27471153790885,
        8467866036389,
        -51115051590741,
        -40054669845503,
        -74958409109547,
    )

    if broad:
        w = (
            0,
            21051686,
            44737110,
            248699148,
            -62509894,
            102509894,
            0,
            199474658,
            190388724,
            198330246,
            -123373333,
            -110252944,
            -271848044,
            -33494618,
            -174520220,
            49538430,
            -1054518358,
            -484096764,
            -355614539,
            -372307450,
            436055618,
        )
    lower_bound = F(283475, 100000) if broad else LOW

    def value(x, y, z):
        f = (
            D,
            x,
            y,
            z,
            x * x // D,
            y * y // D,
            z * z // D,
            x * y // D,
            x * z // D,
            y * z // D,
        )
        extra = (x * x * z // D**2, x * y * z // D**2) if broad else ()
        return dot(w, (*f, *(t * z * z // D**2 for t in f[1:]), *extra))

    a, b = (830078, 927734) if broad else (844579, 937550)
    radius = cosine(F(1000000 - a, 2000000))
    phi = F(2 * b, 5000000)
    x = radius * cosine(phi) // D
    y = radius * cosine(F(1, 2) - phi) // D
    z = cosine(F(a, 2000000))
    direction = abs(value(x, y, z))
    table = [value(*row[1:4]) for row in nodes]
    table.extend(value(0, 0, i * D // 8) for i in (-8, -5, 0, 5, 8))
    error = (D // 10**16) * sum(map(abs, w))
    assert direction - error > lower_bound * (max(map(abs, table)) + error)
    print("Polynomial lower bound", lower_bound)


def check(folder=HERE):
    r = run_path(str(folder / "reference_floor.py"))
    r["constants"]()
    assert r["D"] == D
    cosine = r["cosine"]
    raw = list(r["nodes"]())
    lower(raw, cosine, False)
    lower(raw, cosine, True)
    certify(raw, cosine, BASES, LIMIT, False)
    certify(raw, cosine, GENERAL, BROAD, True)


def certify(raw, cosine, bases, limit, broad):
    nodes = [feature(v[1], v[2], v[3], broad) for v in raw]
    nodes.extend([feature(0, 0, -D, broad), feature(0, 0, D, broad)])
    inverses = [inverse([nodes[k] for k in ids]) for ids in bases]

    @cache
    def pure(i, j):
        z = cosine(i / 2)
        h = cosine((1 - i) / 2)
        x = h * cosine(2 * j / 5) // D
        y = h * cosine(F(1, 2) - 2 * j / 5) // D
        v = feature(x, y, z, broad)
        rows = [tuple(dot(v, c) for c in cols) for cols in inverses]
        size, k = min((sum(map(abs, r)), i) for i, r in enumerate(rows))
        coeff = [0] * 27
        for index, value in zip(bases[k], rows[k], strict=True):
            coeff[index] = value
        return (F(size, D * R) + F(2, 10**12)) / (1 - F(3, 10**12)), coeff

    @cache
    def corner(i, j):
        a, u = pure(i, j)
        j2 = (j + F(1, 2)) % 1
        b, v = pure(i, j2)
        shift = j + F(5, 2) - j2
        assert shift in (2, 3)
        same = 0
        for k, x in enumerate(v):
            y = u[k if k >= 25 else k - k % 5 + (k + int(shift)) % 5]
            if x * y > 0:
                same += min(abs(x), abs(y))
        return quad(a, b - 2 * F(same, D * R), diameter(cosine(i / 2)))

    def cover(i, j, h, depth):
        largest = max(corner(x, y) for x, y in product((i, i + h), (j, j + h)))
        if largest < limit * (1 - F(29, 5) * h * h):
            return 1
        assert depth < 21
        s = h / 2
        return sum(
            cover(x, y, s, depth + 1) for x, y in product((i, i + s), (j, j + s))
        )

    leaves = cover(F(0), F(0), F(1), 0)
    assert (leaves, corner.cache_info().currsize) == (
        (286, 357) if broad else (475, 594)
    )
    print(
        "Upper bound",
        limit,
        "final boxes",
        leaves,
        "distinct corners",
        corner.cache_info().currsize,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
