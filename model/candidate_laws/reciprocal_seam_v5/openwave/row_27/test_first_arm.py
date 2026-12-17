"""An exact source-clock duration certificate and independent native gate replay."""

import json
from fractions import Fraction
from math import exp

import numpy as np
from sympy import I, Matrix, Rational, expand, eye, zeros

from . import first_arm as m
from . import occupied_mirrors


def test_clock_certificate():
    # Order C,H,J,A,B. On a missed source check the two other seats stay empty.
    def turn(x, y):
        u = eye(5)
        u[x, x] = u[y, y] = (1 - I) / 2
        u[x, y] = u[y, x] = (1 + I) / 2
        return u

    U = turn(3, 4) * turn(0, 3) * turn(1, 2) * turn(0, 1)
    U = U.applyfunc(expand)
    assert (U.H * U).applyfunc(expand) == eye(5)
    h, a = U[1:, 0], U[1:, 0]
    h[2:, :] = zeros(2, 1)
    a[:2, :] = zeros(2, 1)
    V = U[1:, 1:]
    W = Matrix(
        [
            [9, 3 + I, -2 - 2 * I, -1 - I],
            [3 - I, 13, -1, -3 - 2 * I],
            [-2 + 2 * I, -1, 3, 1],
            [-1 + I, -3 + 2 * I, 1, 5],
        ]
    )
    assert W == W.H
    assert [expand(W[:i, :i].det()) for i in range(1, 5)] == [9, 107, 224, 848]
    assert (W - V.H * W * V).applyfunc(expand) == eye(4)
    cols = h.row_join(a)
    assert (cols.H * W * cols).applyfunc(expand) == Matrix([[5, -1], [-1, 1]])
    assert 4 * (cols.H * cols).applyfunc(expand) == Matrix.diag(2, 1)
    for n, pair in enumerate([(4, 4), (-2 + 2 * I, -2), (1 + 2 * I, 1 + 4 * I)]):
        assert (16 * U[0, 1:] * V**n * cols).applyfunc(expand) == Matrix([pair])

    homes, steps, alpha = m.setup()
    assert abs(alpha - 0.9) < 1e-14
    for label, z, p1 in [("H", h, 0), ("no", a, 0.25), ("silent", h + a, 0.25)]:
        data = m.read(homes, steps, label)
        conditional = (z.H * z)[0].expand() if label != "silent" else 1
        exact = [p1]
        for _ in range(1, m.END):
            exact.append(float(expand(abs((U[0, 1:] * z)[0].expand()) ** 2)))
            z = (V * z).applyfunc(expand)
        tail = (z.H * z)[0].expand()
        assert 30 * tail < Rational(3, 1000) * conditional
        assert np.max(abs(np.array([*exact, float(tail)]) - data)) < 1e-13


def test_extra_marks_reverse_the_fourth_imbalance():
    # If A was entered first there can be no subsequent H before first return.
    history, _ = occupied_mirrors.stopped(m.b.sector(m.b.panel()[0]).layers, end=4)
    assert sum(history[1].values()) == Fraction(9, 80)
    through_h = sum(p for k, p in history[3].items() if k & 1)
    assert through_h == occupied_mirrors.ALPHA * 15 / 256
    assert sum(history[3].values()) - through_h == occupied_mirrors.ALPHA * 9 / 256


def test_held_samples():
    receipt = json.loads(m.OUT.read_bytes())
    assert m.report() == receipt
    n = m.N
    for setting, expected in [("omit", 5), ("fair", 6), ("ask", 7)]:
        bank = receipt[setting]
        rows = [d for d in bank.values() if isinstance(d, dict)]
        k = sum(row["departures"] for row in rows)
        assert k + sum(v for v in bank.values() if isinstance(v, int)) == n
        assert abs(k / n - 0.9) < 0.007 and k >= 230000
        p2 = sum(row["first_four"][1] for row in rows) / k
        assert abs(p2 - (9 - expected) / 16) < 0.007
        mean = sum(row["total_capped_visits"] for row in rows) / k
        assert abs(mean - expected) < 0.903
    k = n - receipt["ask"]["refusals_H"]
    for label, expect, p3, p4 in [("H", 11, 2, 5), ("no", 5, 1, 17)]:
        d = receipt["ask"][label]
        first, _, third, fourth = d["first_four"]
        assert abs(third / k - p3 / 64) < 0.007 and abs(fourth / k - p4 / 256) < 0.007
        selected = d["departures"] - first
        assert selected >= 58000
        assert abs((d["total_capped_visits"] - first) / selected - expect) < 0.903
    assert (
        20 * exp(-2 * 230000 * 0.007**2) + 10 * exp(-2 * 58000 * (0.9 / 63) ** 2) < 1e-7
    )
