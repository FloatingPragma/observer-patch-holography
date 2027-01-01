"""Exact two-sector sign test for PC-91359. Run with python3 -IBS planes_sectors.py."""

from fractions import Fraction as F
from itertools import combinations, product
from math import isqrt

C, S, H = F(399, 401), F(40, 401), F(4, 5)
X, Y = (F(1), F(0)), (F(0), F(1))
LEFT, RIGHT = (F(3, 5), H), (F(-3, 5), H)
ZERO = F(0), F(0)


def dot(u, v):
    return u[0] * v[0] + u[1] * v[1]


def add(u, v):
    return u[0] + v[0], u[1] + v[1]


def scale(c, v):
    return c * v[0], c * v[1]


def transform(u):
    return C * u[0], S * u[1]


def turn(u, t):
    """Rotate by twice the arctangent of t."""
    x, y = u
    a, b = (1 - t * t) / (1 + t * t), 2 * t / (1 + t * t)
    return a * x - b * y, b * x + a * y


def chords(points):
    assert all(dot(u, u) == 1 for u in points)
    result = []
    for u, v in zip(points, points[1:] + [scale(-1, points[0])]):
        assert u[0] * v[1] > u[1] * v[0]
        result.append(transform(scale(F(1, 2), add(v, scale(-1, u)))))
    return result[-1:] + result[:-1]


def norm_bounds(v):
    square = dot(v, v)
    n = 10**12
    k = isqrt(square.numerator * n * n // square.denominator)
    lo, hi = F(k, n), F(k + 1, n)
    assert lo**2 <= square < hi**2
    return lo, hi


def joint(d, e):
    # Rational upper bounds in the allocation. Check (1) itself afterward.
    rows = [(1 + H * H / 4) * norm_bounds(v)[1] for v in d]
    assert sum(rows) <= 1
    rows[0] += 1 - sum(rows)
    mass = [[abs(dot(u, v)) for v in e] for u in d]
    for j in range(1, len(e)):
        mass[0][j] = norm_bounds(e[j])[1] - sum(row[j] for row in mass[1:])
    for i, row in enumerate(mass):
        row[0] = rows[i] - sum(row[1:])
        assert all(r >= abs(dot(d[i], v)) for r, v in zip(row, e))
    assert sum(map(sum, mass)) == 1
    return mass


def terms(vectors):
    for signs in product((-1, 0, 1), repeat=len(vectors)):
        value = ZERO
        omitted = []
        for i, s in enumerate(signs):
            value = add(value, scale(s, vectors[i]))
            if not s:
                omitted.append(i)
        yield value, omitted


def compare(d, e):
    mass = joint(d, e)
    checks = 0
    for (x, rows), (y, cols) in product(terms(d), terms(e)):
        missing = sum(mass[i][j] for i in rows for j in cols)
        bound = 1 - missing + dot(x, y)
        z = add(x, y)
        assert bound >= 0 and bound * bound >= dot(z, z)
        checks += 1
    return checks


def perimeter_control():
    points = []
    for u, shifts in (
        (X, (-1, 0, 1)),
        (LEFT, (0, 1, 2)),
        (Y, (-1, 0, 1)),
        (RIGHT, (-2, -1, 0)),
    ):
        points.extend(turn(u, F(i, 100000)) for i in shifts)
    assert all(abs(y) >= H for _, y in points[3:])
    assert F(2, 100000) <= S * H**2 / 100
    checks = 0
    for pair in combinations(range(len(points)), 2):
        kept = [v for i, v in enumerate(points) if i not in pair]
        assert sum(norm_bounds(d)[0] for d in chords(kept)) > 1
        checks += 1
    return checks


def main():
    assert C * C + S * S == 1
    # log(2/H) < 1 follows by truncating the series for exp(1).
    assert 2 / H < 1 + 1 + F(1, 2) + F(1, 6)
    assert S < 3 * H / 20 and S / C < F(173, 1000)
    # 2 arctan(t) <= 2t for nonnegative t.
    assert F(4, 8000) <= S * H**2 / 100
    near = [turn(X, F(i, 8000)) for i in range(-2, 3)]
    far = [LEFT, Y, RIGHT]
    checks = compare(chords(far), chords(near))
    controls = perimeter_control()
    print(f"PC-91359 verified {checks} sign tests and {controls} perimeter controls.")


if __name__ == "__main__":
    main()
