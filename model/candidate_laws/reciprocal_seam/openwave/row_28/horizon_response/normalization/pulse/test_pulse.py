"""The common event, the projection frame and failures of individual premises."""

from itertools import combinations, permutations, product
import json
from math import pi, sin

import numpy as np
import sympy as sp

from . import read as p


def test_replay():
    assert p.read() == json.loads((p.HERE / "record.json").read_bytes())


def test_order_independent_full_comparison():
    for h in (2 / 729, 2 / 6561, pi / 3, pi / 2, 5 * pi / 6):
        rows = p.archive(h)
        p.contractions(rows, h)
        ops = [p.operators(i, h) for i in (0, 0, 1, 1)]
        for bits in product((0, 1), repeat=4):
            steps = [op[i] for op, i in zip(ops, bits, strict=True)]
            for order in permutations(steps):
                np.testing.assert_allclose(
                    np.linalg.multi_dot(order),
                    np.linalg.multi_dot(steps),
                    rtol=0,
                    atol=1e-14,
                )
        # No flag on any visit. The partner operation even preserves phase.
        z = (1 + np.exp(-1j * h)) / 2
        for ids in p.ORDERS:
            run = np.linalg.multi_dot([ops[int(j) - 1][0] for j in ids])
            np.testing.assert_allclose(
                run, z ** (len(ids) // 2) * p.ball.IDENTITY, rtol=0, atol=1e-14
            )


def test_omitted_correction_changes_retrospective_first_probe():
    for h in (pi / 2, pi / 3, 2 / 729):
        gap = p.selected(p.archive(h), "3") - p.selected(p.archive(h, False), "3")
        loss = sin(h / 2) ** 2
        assert abs(gap.trace().real - loss**2 * (2 - loss) / 2) < 1e-14
        assert gap.trace().real > 0


def test_every_subset_as_exact_polynomial():
    r = sp.symbols("r", positive=True)
    x = (1 - r) / (1 + r)
    abc = p.marks(x)
    for word in ["", *p.FLAGS, "12", "34", "13", "123", "124", "1234"]:
        m, n = len(set(word) & set("12")), len(set(word) & set("34"))
        row = []
        for flags, count in (("34", n), ("12", m)):
            v = sum(
                r ** (2 - len(f)) * (1 - r) ** len(f)
                for k in range(3)
                for f in combinations(flags, k)
                if set(word).isdisjoint(f)
            )
            row.append(sp.factor(v))
            assert sp.factor(v - r**count) == 0
        if -1 <= m - n <= 2:
            assert (
                sp.factor((row[0] - row[1]) / sum(row) - abc["MOBC"[1 + m - n]][0]) == 0
            )


def test_exact_planes_and_order_for_every_nonzero_mark():
    # Parameter t gives the full open interval 0<x<1.
    t = sp.symbols("t", positive=True)
    x = t / (1 + t)
    points = {k: sp.Matrix(v) for k, v in p.marks(x).items()}

    def positive(q):
        # Isolate roots after removing any zero at t=0.
        assert q.subs(t, 1) > 0
        for e in sp.cancel(q).as_numer_denom():
            poly = sp.Poly(e, t)
            while poly.eval(0) == 0:
                poly = poly.exquo(sp.Poly(t, t))
            assert poly.count_roots(0, sp.oo) == 0

    for k, v in points.items():
        if k in "AD":
            assert v.dot(v) == 1
        else:
            positive(1 - v.dot(v))
    for i, j in combinations(points.values(), 2):
        positive((i - j).dot(i - j))
    for line in p.LINES:
        a = points[line[0]]
        direction = points[line[-1]] - a
        for j, k in zip(line[:-1], line[1:], strict=True):
            d = points[k] - points[j]
            assert sp.factor(direction[0] * d[1] - direction[1] * d[0]) == 0
            positive(direction.dot(d))


def test_shrinking_preserves_all_lines_but_misses_echo():
    x = sp.symbols("x", positive=True)
    dots = p.marks(x)
    b = dots["B"][0] / 2
    v = dots["C"][0] / 2
    assert (
        sp.factor(2 * b / (1 + b * b) - v - 3 * x**3 / ((1 + x * x) * (4 + x * x))) == 0
    )
    # An asymmetric projective embedding can pass the longer echo alone.
    a, d = sp.Rational(1, 2), sp.Integer(1)

    def y(z):
        return 2 * a * d * z / (a + d + (a - d) * z)

    dots = p.marks(sp.Rational(1, 3))
    u, b, v = (-y(dots["M"][0]), y(dots["B"][0]), y(dots["C"][0]))
    assert u < b and 2 * b < v * (1 + b * b)
