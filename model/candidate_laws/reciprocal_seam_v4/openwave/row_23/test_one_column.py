"""Independent prefix, sharp alternative, and intermediate-tick controls."""

import json

import numpy as np

from . import one_column as c
from . import neutral_balance as n


def test_moments_and_exact_completions():
    assert c.receipt() == json.loads(c.OUT.read_text())
    assert n.WORDS[2:4] == [(0, 0, 4, 4, 0, 4), (0, 0, 4, 4, 4, 0)]
    assert np.array_equal(np.linalg.matrix_power(n.T[1], 3) @ c.B, c.X)
    assert np.array_equal(n.Q[2:4, 2:4], [[5, -1.5 - 0.5j], [-1.5 + 0.5j, 4]])
    assert np.array_equal((n.Q @ n.Q)[2:4, 2:4], [[32, -13 - 5j], [-13 + 5j, 22]])
    q = c.real(4 * n.Q)
    yes, no = c.exact()
    for d, w in [(yes, c.Y), (no, c.B)]:
        assert d.transpose() * d == c.real(n.ID)
        assert d * q == q * d
        assert d * c.real(2 * c.X[:, None]) == c.real(2 * w[:, None])
    assert c.at(yes, c.Y) * 8 == 7
    assert c.at(no, c.B) * 58250 == 8991
    assert c.at(yes, c.X) * 2 == 1 and c.at(no, c.X) == 0
    v = c.X
    for j in (1, 3, 0, 2, 4) * 2:
        v = n.T[j] @ v
    hit = v[np.array(n.WORDS)[:, 5] == 4]
    assert np.vdot(hit, hit) == 7 / 8


def test_one_unanalysed_bit():
    z = n.ID[:, n.WORDS.index((4, 0, 4, 0, 0, 4))]
    hit = np.array(n.WORDS)[:, 2] == 4
    for j, expected in [(1, 3 / 8), (2, 7 / 16)]:
        v = ((1 - 1j) * z + (1 + 1j) * n.swap(j) @ z) / 2
        for p in (0.5, 0, expected):
            assert np.vdot(v[hit], v[hit]) == p
            for k in (1, 3, 0, 2, 4):
                v = n.T[k] @ v


def test_single_site_commutant():
    # A complete survey on any one other site also distinguishes all Kraus maps.
    h = c.real(4 * n.Q)
    for j in range(6):
        p = c.real(np.diag(np.array(n.WORDS)[:, j] / 4))
        u = h
        rows = []
        for _ in range(19):
            rows.append((u * p - p * u).entries())
            u = u * h
        assert c.fmpz_mat(rows).rank() == 19


def test_no_intermediate_log():
    a, b = c.clock()
    hit = np.diag(np.array(n.WORDS)[:, 1] / 4)
    for sign in (1, -1):
        v = a + sign * b
        expected = [46, 46 - sign * 16, 46]
        for y, count in zip((v, n.B @ v, n.F @ v), expected):
            tested = n.T[0] @ y
            assert tested.conj() @ hit @ tested == count
    # Mix the degenerate modes before assigning different phase branches.
    u, v = a / np.sqrt(56), b / 6
    x, y = (u + 1j * v) / np.sqrt(2), (u - 1j * v) / np.sqrt(2)
    start = (a + b) / np.sqrt(92)
    for time in (0, 0.125, 0.5, 0.88, 1):
        test = n.T[0] @ (
            x * np.vdot(x, start) + y * np.vdot(y, start) * np.exp(-2j * np.pi * time)
        )
        np.testing.assert_allclose(np.vdot(test, hit @ test), 0.5, rtol=0, atol=1e-12)
