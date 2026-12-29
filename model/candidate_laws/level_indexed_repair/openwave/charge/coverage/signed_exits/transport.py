"""Infer all source values from two references and four flight differences."""

from fractions import Fraction as F

WORK = range(38)
EXITS = range(32, 38)
ZERO = ((0, 3), (3, 12), (1, 4), (10, 19))
HELD = ((12, 15), (17, 26))


def difference(x, y):
    return tuple(a - b for a, b in zip(x, y, strict=True))


def multiply(row, matrix):
    return tuple(
        sum(x * y for x, y in zip(row, col, strict=True))
        for col in zip(*matrix, strict=True)
    )


def invert(rows):
    data = [list(row) + [F(i == j) for j in range(6)] for i, row in enumerate(rows)]
    det = F(1)
    for i, line in enumerate(data):
        pivot = next(j for j in range(i, 6) if data[j][i])
        if pivot != i:
            data[i], data[pivot] = data[pivot], line
            det = -det
        det *= data[i][i]
        line = data[i] = [x / data[i][i] for x in data[i]]
        for j, other in enumerate(data):
            if i != j:
                data[j] = [x - other[i] * y for x, y in zip(other, line, strict=True)]
    return det, [tuple(row[6:]) for row in data]


def chart_check(chart, counts, h, inverse):
    roster, start, _ = chart
    near = {u: r[0] for u, r in roster.items()}
    # The opening last issues give a forest rooted at collection.
    for u in WORK:
        v = u
        for _ in WORK:
            v = near[v][(start[v] - 1) % 3]
            if v == 40:
                break
        assert v == 40
        assert all(u in near[v] for v in near[u] if v != 40)
    turns = inverse(near, WORK)
    # Positive full turns to restore a stopped bank with enough added grants.
    z = [sum(turns[u].values()) * 6480 for u in WORK]
    assert all(x > 0 and x.denominator == 1 for x in z)
    assert all(3 * z[u] - sum(z[v] for v in near[u] if v != 40) == 6480 for u in WORK)
    V = [tuple(F(row[x], 6480) for x in EXITS) for row in counts]
    assert V == [tuple(turns[u][x] for x in EXITS) for u in WORK]
    M = V[:2] + [difference(V[u], V[v]) for u, v in ZERO]
    det, B = invert(M)
    assert det == F(1, 74649600)
    assert [multiply(row, B) for row in M] == [
        tuple(F(i == j) for j in range(6)) for i in range(6)
    ]
    P = [multiply(row, B) for row in V]
    assert [r[:2] for r in B] == [(14, -13), (-13, 14)] * 3
    assert all(P[u][:2] == (F(1 + h[u], 2), F(1 - h[u], 2)) for u in WORK)
    assert max(sum(abs(x) for x in row[2:]) for row in P) == 42
    assert [difference(P[u], P[v]) for u, v in HELD] == [
        (1, -1, -3, -1, -2, -1),
        (1, -1, F(7, 3), -2, F(-10, 3), 3),
    ]
    # Without the equal-magnitude test the anchored half meter survives.
    assert [r[0] + r[1] / 2 for r in B] == [F(15, 2), -6] * 3
    # Delete any one of the four flight tests. Retain both reference values
    # and every other zero, yet set some point response to exactly one half.
    for j in range(2, 6):
        u = next(i for i in WORK if P[i][j])
        delta = (F(1, 2) - h[u]) / P[u][j]
        g = [r[0] - r[1] + r[j] * delta for r in B]
        q = [sum(x * y for x, y in zip(row, g, strict=True)) for row in V]
        assert q[:2] == [1, -1] and q[u] == F(1, 2)
        assert [q[a] - q[b] for a, b in ZERO] == [delta * (j == k) for k in range(2, 6)]
    return det
