"""Rational simultaneous and separate optima for the menus in COUPLING.md."""

from fractions import Fraction as F
from itertools import product


ROLES = ((1, 0), (-1, 0), (0, 1), (0, -1))
SUPPORTS = {
    (0,): [0, 2, 8, 12, 15, 16, 34, 40, 65, 130, 131, 305, 320, 384, 392],
    (1,): [0, 2, 8, 12, 15, 16, 34, 40, 65, 113, 130, 131, 305, 320, 384],
    (0, 1): [
        0,
        2,
        8,
        16,
        32,
        40,
        51,
        128,
        162,
        168,
        192,
        517,
        525,
        550,
        554,
        571,
        575,
        699,
        1029,
        1280,
        1536,
        1570,
    ],
}


def angle(t):
    return (1 - t * t) / (1 + t * t), 2 * t / (1 + t * t)


C, S = angle(F(1, 49))
ALICE = [angle(F(1, i)) for i in (145, 7, 5)]
BOB = [angle(F(1, i)) for i in (7, 10)]


def pointwise():
    for signs in product((-1, 1), repeat=9):
        A, B = signs[:5], signs[5:]
        X, Y, Q = A[0], B[0], B[3]
        J = X * Y
        a, g = (A[1] + A[2]) * Y // 2, (A[1] - A[2]) // 2
        c, k = (A[3] + A[4]) * Y // 2, (A[3] - A[4]) // 2
        b, h = (B[1] + B[2]) * X // 2, (B[1] - B[2]) // 2
        event = int(X == Y and B[1] == B[2] == -X)
        common = int(X != Y and A[1 if -Y * Q == 1 else 2] == Y)
        H = c - J * c * b + k * h
        delta = 2 - J - b - H
        score = -6 + J + 2 * a - b + 4 * J * a * b + 3 * H + 2 * g * Q
        assert 4 * event >= score + abs(4 * common - delta)
    print("512 deterministic inequalities passed")


def solve_square(columns, target):
    """Recover the unique masses on a supplied support by elimination."""
    n = len(target)
    assert len(columns) == n and all(len(c) == n for c in columns)
    rows = [list(map(F, r)) for r in zip(*columns, target)]
    for i in range(n):
        k = next(k for k in range(i, n) if rows[k][i])
        rows[i], rows[k] = rows[k], rows[i]
        rows[i] = [x / rows[i][i] for x in rows[i]]
        for k in range(n):
            if k != i and rows[k][i]:
                rows[k] = [x - rows[k][i] * y for x, y in zip(rows[k], rows[i])]
    return [r[-1] for r in rows]


def features(label):
    J, *pairs = label
    aa, bb = pairs[:3], pairs[3:]
    out = [1, J] + [b for b, _ in bb]
    for a, g in aa:
        out.extend([a, g])
        for b, h in bb:
            out.extend([J * a * b, g * h])
    return out


def verify(ids):
    bob = [BOB[i] for i in ids]
    target = [1, C] + [C * z for z, _ in bob]
    for x, y in ALICE:
        target.extend([C * x, S * y])
        for z, v in bob:
            target.extend([C * x * z, S * y * v])
    labels = list(product((1, -1), *([ROLES] * (3 + len(ids)))))
    chosen = [labels[i] for i in SUPPORTS[ids]]
    weights = solve_square([features(label) for label in chosen], target)
    assert all(w > 0 for w in weights) and sum(weights) == 1
    law = []
    for (J, *pairs), weight in zip(chosen, weights):
        for f, m in product((-1, 1), repeat=2):
            A = [m] + [m * (J * a + e * f * g) for a, g in pairs[:3] for e in (1, -1)]
            B = [m * J, m * f] + [
                m * (b + e * f * h) for b, h in pairs[3:] for e in (1, -1)
            ]
            assert set(A + B) <= {-1, 1}
            law.append((A, B, weight / 4))
    alpha = [(1, 0)] + [(x, e * y) for x, y in ALICE for e in (1, -1)]
    beta = [(1, 0), (0, 1)] + [(z, e * v) for z, v in bob for e in (1, -1)]
    for i, (x, y) in enumerate(alpha):
        for j, (z, v) in enumerate(beta):
            for a, b in product((-1, 1), repeat=2):
                prob = sum(w for A, B, w in law if A[i] == a and B[j] == b)
                assert prob == (1 + a * b * (C * x * z + S * y * v)) / 4
    rates = [
        sum(
            w
            for A, B, w in law
            if A[0] == B[0] and B[2 + 2 * i] == B[3 + 2 * i] == -A[0]
        )
        for i in range(len(ids))
    ]
    x, y = ALICE[0]
    bound, deltas = F(), []
    for i in ids:
        z, v = BOB[i]
        c, k = ALICE[i + 1]
        H = C * (1 - z) * c + S * v * k
        delta = 2 - C - C * z - H
        deltas.append(delta)
        bound += (C * (1 + 2 * z) * (x - 1) + S * y) / 2 - 3 * delta / 4
    bound += (max(deltas) - min(deltas)) / 4
    assert sum(rates) == bound
    print(f"Bob pairs {ids}: optimum {bound}, support {len(chosen)}")
    return bound


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    pointwise()
    first, second, both = (verify(ids) for ids in SUPPORTS)
    assert both - first - second == F(14413, 3942282500)
    print(f"Strict price of using the same assignments: {both - first - second}")
