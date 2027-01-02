"""Exact two-wing domination tests. Run python3 -IBS universal_pair.py.

All inputs are lists in order B,A,C,D. Rows are given in units in
which the first negative marginal equals 1. The whole table is allowed
a common scale factor H, so its probability normalization is H*(2+c+d).
"""

from itertools import product
from random import Random

EDGES = ((0, 1), (2, 3), (0, 2), (1, 3))
SIGNS = (1, -1, -1, 1)


def nonnegative(a, b, rad):
    """Is a + b sqrt(rad) nonnegative?"""
    if a >= 0:
        return b >= 0 or a * a >= b * b * rad
    return b > 0 and a * a <= b * b * rad


def candidates(c, d, rows, h):
    """x = (a + b sqrt(rad))/scale at the left end or a BD equality."""
    yield 2 + c, -1, c * c + c + 1, 3
    B, _, _, D = rows
    for first, second in EDGES:
        for t, u in ((first, second), (second, first)):
            m = h[t] + h[u]
            a = B[t] + D[u] - 3 * m * d
            rad = a * a + 12 * m * d * B[t]
            yield a, 1, rad, 6 * m


def edge_tests(c, d, rows, h, candidate):
    """Check all 64 ordered row tests by exact arithmetic in a quadratic field."""
    a, b, rad, scale = candidate
    if not nonnegative(3 * a - scale, 3 * b, rad):
        return False
    if not nonnegative(2 * scale - 3 * a, -3 * b, rad):
        return False
    # Alice probabilities times (2+c+d) * scale.
    prior = ((a, b), (scale - a, -b), ((1 + c) * scale - a, -b), (d * scale + a, b))
    for t, u in EDGES:
        m = h[t] + h[u]
        for i, j in product(range(4), repeat=2):
            A, B = prior[i]
            C, D = prior[j]
            # Cross multiply 3m >= rows[i][t]/Q_i + rows[j][u]/Q_j in row units.
            const = 3 * m * (A * C + rad * B * D)
            coeff = 3 * m * (A * D + B * C)
            const -= scale * (rows[i][t] * C + rows[j][u] * A)
            coeff -= scale * (rows[i][t] * D + rows[j][u] * B)
            if not nonnegative(const, coeff, rad):
                return False
    return True


def verify(c, d, rows):
    B, A, C, D = rows
    assert min(min(row) for row in rows) >= 0
    h = [a + b for a, b in zip(A, B)]
    assert sum(map(sum, rows)) == (2 + c + d) * sum(h)
    for t, u in EDGES:
        m = h[t] + h[u]
        assert m > 0
        assert C[t] + C[u] == c * m + A[t] + A[u]
        assert D[t] + D[u] == d * m + B[t] + B[u]
    assert any(edge_tests(c, d, rows, h, root) for root in candidates(c, d, rows, h))


def obstruction():
    """Joint target is the list pair itself. Its nonzero entries total nine."""
    rows = [[1, 0, 0, 0], [0, 0, 0, 2], [0, 0, 0, 2], [0, 2, 2, 0]]
    verify(0, 1, rows)
    # Both independent priors are written as (a+b sqrt(3))/9.
    prior = [(0, 1), (3, -1), (3, -1), (3, 1)]
    # The joint table uses units of 1/81. Each pair with nonzero mass
    # reports itself whenever it occurs. Every other pair gives failure.
    for e, f in product(EDGES, repeat=2):
        total = original = fail = irrational = 0
        for i, j in product(e, f):
            a, b = prior[i]
            c, d = prior[j]
            num, coeff = a * c + 3 * b * d, a * d + b * c
            original += rows[i][j]
            total += num
            if rows[i][j]:
                assert coeff == 0 and num == 3 * rows[i][j]
            else:
                fail += num
                irrational += coeff
        assert total == 9 * original
        assert irrational == 0 and fail == 6 * original
    print("Five reports, 16 outer cells with failures, exact success 1/3")


def stress_tests():
    rng = Random(343)
    count = 0
    for c, d in ((0, 0), (0, 1), (1, 1), (0, 20), (2, 3), (2, 20), (20, 20)):
        for _ in range(40):
            B = [rng.randrange(5) for _ in range(4)]
            A = [rng.randrange(5) for _ in range(4)]
            h = [a + b for a, b in zip(A, B)]
            if any(h[t] + h[u] == 0 for t, u in EDGES):
                continue

            def extremes(base, extra, h=h):
                # Vary the alternating correction up to the first zero entry.
                raw = [a + extra * v for a, v in zip(base, h)]
                for shift in (-min(raw[0], raw[3]), min(raw[1], raw[2])):
                    yield [a + shift * s for a, s in zip(raw, SIGNS)]

            for C, D in product(extremes(A, c), extremes(B, d)):
                verify(c, d, [B, A, C, D])
                count += 1
    print(f"{count} additional tables checked at 1/3, all 64 edge inequalities each")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions.")
    obstruction()
    stress_tests()
