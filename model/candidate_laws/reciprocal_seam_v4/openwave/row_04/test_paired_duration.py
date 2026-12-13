"""Exact sign, filtered duration and degenerate phase checks on neutral releases."""

from itertools import combinations
import json
from math import comb
from pathlib import Path

import sympy as s


def reduce(m):
    return m.applyfunc(s.expand)


def guide(n, k):
    slots = list(combinations(range(n), k))
    eye = s.eye(len(slots))
    x = []
    for j in range(n - 1):
        order = list(range(n))
        order[j], order[j + 1] = order[j + 1], order[j]
        swap = [slots.index(tuple(sorted(order[i] for i in w))) for w in slots]
        x.append(eye - eye[swap, :])

    def layer(first):
        turn = eye
        cost = s.zeros(eye.rows)
        sign = s.zeros(eye.rows)
        for i in range(first, n - 1, 2):
            local = eye - (1 + s.I) * x[i] / 2
            turn = reduce(local * turn)
            cost += x[i]
            sign += 2 * x[i]
            for j in (i - 1, i + 1):
                if 0 <= j < len(x):
                    sign += local.H * x[j] * local - x[i] / 2
        for j in (0, n - 2):
            if j % 2 != first:
                sign += x[j]
        return turn, cost, reduce(sign)

    a, h, q = layer(0)
    b, k, q1 = layer(1)
    assert reduce(a * q * a.H) == q1
    assert reduce(b * q1 * b.H) == q
    return reduce(b * a), h / 2, reduce(a.H * k * a) / 2, q


def test_archive():
    p = Path(__file__).parents[1] / "local_energy" / "binding.json"
    chart = json.loads(p.read_bytes())
    assert chart["sites"][74:80] == [
        1557806961,
        1557806938,
        1557806941,
        1557806933,
        1557806935,
        1557806932,
    ]
    assert chart["priority"][74:79] == [47, 50, 48, 49, 42]


def test_trace():
    for n, k in [(2, 1), (3, 2), (4, 1), (4, 2), (5, 2), (6, 2), (6, 3)]:
        u, a, b, q = guide(n, k)
        f = (s.eye(u.rows) + s.I * u) / 2
        defect = reduce(4 * f.H * (a + b) * f - q)
        counts = []
        for word in combinations(range(n), k):
            counts.append(sum((j in word) != (j + 1 in word) for j in range(n - 1)))
        c = comb(n - 2, k - 1)
        assert sum(counts) == 2 * (n - 1) * c and counts.count(1) == 2
        predicted = -n * c + sum(v * s.re(((1 - s.I) / 2) ** (v - 1)) for v in counts)
        predicted = s.expand(predicted)
        assert defect.trace() == predicted <= 1 - c
        if k == 2:
            assert 2 * predicted == -(n - 3) * (3 * n - 4)
        if n <= 3:
            # Simple phases. Vandermonde inversion gives zero on every line.
            assert s.discriminant(u.charpoly().as_expr()) != 0
            assert all(s.expand((defect * u**j).trace()) == 0 for j in range(u.rows))


def test_stationary_pair():
    u, a, b, q = guide(6, 2)
    x = s.Matrix([1, -1, 0, 0, 0, -1 - s.I, s.I, 0, 0, 2, s.I, 0, -1 - s.I, -1, 1])
    y = s.Matrix([0, 0, 1, 1, 0, -1, 0, 0, -1, 0, 0, -1, 1, 0, 0])
    v = x.row_join(y)
    assert reduce(v.H * v) == s.diag(14, 6)
    assert reduce(u * v) == reduce(-s.I * v) and (u + s.I * s.eye(15)).rank() == 13
    assert reduce(q * v) == reduce(v * s.diag(3, 4))
    assert reduce(v.H * a * v) == s.diag(8, 6)
    assert reduce(v.H * b * v) == s.diag(10, 0)
    # Compare the incident odd signs on separate aligned copies.
    total = s.diag(14, 6).inv() * reduce(v.H * (a + b) * v)
    assert total == s.diag(s.Rational(9, 7), 1)


def test_turn_identity_for_all_angles():
    # Two upper/vacancy transpositions on one minority in three positions.
    c, t = s.symbols("c t", real=True)
    eye = s.eye(3)
    a, b = eye[[1, 0, 2], :], eye[[0, 2, 1], :]
    x, y = eye - a, eye - b
    v, w = c * eye + s.I * t * a, c * eye + s.I * t * b
    assert reduce(v * y * v.H - w.H * x * w) == c**2 * (y - x)
