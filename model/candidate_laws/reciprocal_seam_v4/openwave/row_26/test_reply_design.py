"""Exact one-marker bounds and full-colour identities for the first-reply design."""

from itertools import combinations

import numpy as np
import sympy as sm

from . import first_replies

# Perturbation of 3 times the weights, in age then path order.
NULL = [[-2, 6, -6], [3, 6, -6], [0, -4, 3]]


def marker():
    ident = sm.eye(5)
    r = ident[:, ::-1]
    p = []
    for j in range(4):
        v = ident[:, j] - ident[:, j + 1]
        p.append(v * v.T / 2)
    t = [ident - (1 + sm.I) * h for h in p]
    w = r * t[0] * t[2]
    # At start zero, the unused active neighbour turns on the receiver side.
    raw = [t[2].H * p[1] * t[2], t[0].H * p[1] * t[0], p[3]]
    bank = []
    for n in range(3):
        v = w**n
        bank.extend((v.H * h * v).expand() for h in raw[:: (-1) ** n])
    q = 3 * p[0] + 2 * p[2] + 2 * p[3] + 2 * (raw[0] + raw[1] + t[2].H * p[3] * t[2])
    return w.expand(), bank, q.expand()


def test_all_coefficients_and_minimum():
    _, bank, q = marker()

    # Real coordinates for the Hermitian trace pairing.
    def col(a):
        return sm.Matrix([*a.applyfunc(sm.re), *a.applyfunc(sm.im)])

    m = sm.Matrix.hstack(*map(col, bank))
    target = col(q)
    assert m[:, :6].rank() == 6
    assert m[:, :6].row_join(target).rank() == 7
    assert m.rank() == 8
    assert m.row_join(col(sm.eye(5))).rank() == 9
    z = sm.Matrix(NULL).reshape(9, 1)
    a = sm.Matrix(first_replies.WEIGHTS.tolist()).reshape(9, 1)
    assert m * z == sm.zeros(50, 1)
    assert m * a == 3 * target
    assert a[1] == a[2] == 0 and z[1] == -z[2] > 0
    # All signed solutions are (a + t z)/3. Count simultaneous zeros.
    breaks = {-a[i] / z[i] for i in range(9) if z[i]}
    assert min(sum(x != 0 for x in a + t * z) for t in breaks) == 6
    assert sum(x != 0 for x in a) == 6
    # Each column can vary only along z. Changing at least one column
    # activates slots 5 and 7 and can erase at most one of the six others.
    early = sm.Matrix(first_replies.EARLY.tolist())
    assert m * early * sm.ones(5, 1) == target
    used = [i for i in range(9) if not early[i, :].is_zero_matrix]
    assert used == [0, 1, 2, 3, 4, 8]
    assert z[5] and z[7]
    assert len({tuple(early[i, :] / z[i]) for i in used}) == 6
    # Check that no five-setting subset plus a constant recovers Q.
    for keep in combinations(range(9), 5):
        cols = m[:, keep].row_join(col(sm.eye(5)))
        assert cols.row_join(target).rank() > cols.rank()


def test_full_colour_equations():
    # Direct action on all three-colour words, without taking a marker limit.
    ident = np.eye(243)
    labels = np.arange(243).reshape((3,) * 5)
    p = [(ident - ident[labels.swapaxes(j, j + 1).ravel()]) / 2 for j in range(4)]
    t = [ident - (1 + 1j) * h for h in p]
    rev = ident[labels.T.ravel()]
    w = rev @ t[0] @ t[2]
    raw = [t[2].conj().T @ p[1] @ t[2], t[0].conj().T @ p[1] @ t[0], p[3]]
    q = (
        3 * p[0]
        + 2 * p[2]
        + 2 * p[3]
        + 2 * (raw[0] + raw[1] + t[2].conj().T @ p[3] @ t[2])
    )
    for weights, expected in ((NULL, 0 * q), (first_replies.WEIGHTS, 3 * q)):
        v = ident
        actual = np.zeros_like(q)
        for n, row in enumerate(weights):
            expr = sum(a * h for a, h in zip(row, raw[:: (-1) ** n], strict=True))
            actual += v.conj().T @ expr @ v
            v = w @ v
        # The matrices and all products here are small dyadics.
        assert np.array_equal(actual, expected)


def test_pooling_loses_the_source_at_all_delays():
    w, bank, q = marker()
    ident, p = sm.eye(5), sm.ones(5) / 5
    assert (w.H * w).expand() == ident
    assert w.trace() == (1 - sm.I) / 2
    assert (w * p).expand() == p
    d = ((w - w.H) / (2 * sm.I) + ident / 6 - p / 3).expand()
    assert d == d.H and d.trace() == 0 and (d * w - w * d).expand().is_zero_matrix
    for sign in (-1, 1):
        rho = ident / 5 + sign * d / 6
        assert rho.trace() == 1
        assert all(sm.expand(rho[:j, :j].det()) > 0 for j in range(1, 6))
        a = sm.Rational(1, 5) - sign * sm.Rational(1, 72)
        b = sm.Rational(1, 5) + sign * sm.Rational(1, 36)
        assert [sm.expand((rho * h).trace()) for h in bank] == [
            a,
            a,
            b,
            b,
            a,
            a,
            a,
            a,
            b,
        ]
        assert (a + a + b) / 3 == sm.Rational(1, 5)
        assert sm.expand((rho * q).trace()) == sm.Rational(13, 5) + sign * sm.Rational(
            1, 36
        )
