"""Exact checks on all triple and four-holder inputs, retaining both score blocks."""

import numpy as np

from . import bend_action, shared_scores as s


def turn(n, j):
    return (np.eye(3**n) + 1j * s.swap(n, j, j + 1)) / (1 + 1j)


def score(a):
    p = [(np.eye(27) - x) / 2 for x in (s.S, s.T)]
    u = turn(3, a)
    return p[a] + 2 * u.conj().T @ p[1 - a] @ u


def future(h):
    u = turn(4, 0) @ turn(4, 2)
    return u.conj().T @ np.kron(h, np.eye(3)) @ u


def odd_reflection(h):
    rev = np.arange(81).reshape((3,) * 4).transpose(3, 2, 1, 0).reshape(81)
    np.testing.assert_array_equal(h, -h[rev, :][:, rev])


def test_single_stop_and_mixed_cut():
    # Three times S := signed score involution is A + sqrt(3) B.
    a = s.S + s.T + s.V
    b = -1j * (s.C - s.C.T)
    np.testing.assert_array_equal(a @ a + 3 * b @ b, 9 * np.eye(27))
    np.testing.assert_array_equal(a @ b + b @ a, 0)
    assert a.trace() == 27
    assert np.array_equal(score(0) - score(1), -b)
    u = turn(3, 0)
    np.testing.assert_array_equal(u @ a @ u.conj().T, a)
    np.testing.assert_array_equal(u @ b @ u.conj().T, s.T - s.V)
    np.testing.assert_array_equal(u.conj().T @ (-b) @ u, s.T - s.V)


def test_current_and_colour():
    # Each displayed matrix is exact dyadic. Keep sqrt(3) separate.
    current = np.kron(score(0), np.eye(3)) - future(score(1))
    odd_reflection(current)
    assert current[0, 0] == 0 and current[1, 1] == -0.5
    for y in np.eye(9).reshape(9, 3, 3):
        pre = s.colour(y)
        post = tuple(z.conj() for z in s.colour(y.conj()))
        for j, (m, n) in enumerate(zip(pre, post, strict=True)):
            np.testing.assert_array_equal(m.conj().T, s.colour(y.conj().T)[j])
            h = np.kron(m, np.eye(3)) - future(n)
            odd_reflection(h)
            # Product letters 0001 (and any relabelling) read a colour difference.
            for i in range(3):
                for k in range(3):
                    row = 39 * i + k
                    assert h[row, row] == (3 - j * 2) * (y[i, i] - y[k, k])
        a, b = s.S + s.T + s.V, -1j * (s.C - s.C.T)
        for (m, n), v in ((pre, b), (post, -b)):
            np.testing.assert_array_equal(a @ m + 3 * v @ n, m @ a + 3 * n @ v)
            np.testing.assert_array_equal(a @ n + v @ m, n @ a + m @ v)
    for phase in (1, 1j):
        data = bend_action.arms(phase)
        q = np.array(data["score"])
        assert q[1, 2] - q[2, 2] == q[2, 3] - q[1, 3] == phase.real / 2


def test_complete_rank():
    table = s.rank_table()
    assert table == [198, 127, 52, 36, 8, 4]
    assert 2 * (405 + 405 - 1) - np.dot(table, [1, 6, 6, 6, 12, 6]) == 10
