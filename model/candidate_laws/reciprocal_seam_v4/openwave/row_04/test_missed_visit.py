"""Terminal comparisons with one unreported held exchange on the range path."""

from math import sqrt

import numpy as np
from scipy.linalg import expm

from . import local

E = np.ones(3) / sqrt(3)
Q = np.eye(3) - np.outer(E, E)
LIMITS = {4: (3 - sqrt(7)) / 6, 8: (sqrt(63) - 1) / 12}


def test_sweep():
    # Exact powers after multiplying each contact by two.
    first = np.array([[2, 0, 0], [0, 1 - 1j, 1 + 1j], [0, 1 + 1j, 1 - 1j]])
    second = first[::-1, ::-1]
    for u in (first @ second, second @ first):
        for m, num, den in ((2, -1, 8), (4, -31, 32)):
            w = np.linalg.matrix_power(u, m)
            target = 2 * 4**m * (num * 3 * np.eye(3) + (den - num))
            np.testing.assert_array_equal(3 * den * (w + w.conj().T), target)
    for k, eps in ((4, 0.005), (8, 0.05)):
        assert LIMITS[k] > 4 * sqrt(6) * eps


def histories(sec, stop):
    """Columns for no miss and every possible single omission. Keep all waits."""
    u = [expm(-1j * sec._generator(active)) for active in sec.layers]
    held = expm(-1j * sec._generator(()))
    bank = sec.launch()[:, None]
    for j in range(stop):
        bank = np.column_stack((u[j % 2] @ bank, held @ bank[:, 0]))
    ix = [
        next(i for i, w in enumerate(sec.words) if w[sec.owners.index(k)] != 1)
        for k in local.ORDER
    ]
    return bank[ix]


def cross(r):
    return Q @ r @ E


def test_hidden_miss():
    chart = local.check_chart()
    for owner in local.ORDER:
        for label in (2, 3):
            sec = local.launch(chart, tag=label, owner=owner)
            for stop in (0, 1, 2, 3, 17, 44):
                for delay, limit in LIMITS.items():
                    groups = [histories(sec, t) for t in (stop, stop + delay)]
                    free = [cross(g[:, :1] @ g[:, :1].conj().T) for g in groups]
                    axis = (1 + 1j) * (free[0] - free[1])
                    axis /= np.linalg.norm(axis)
                    for sign, g in zip((1, -1), groups, strict=True):
                        z = Q @ g * (E @ g).conj()
                        assert (
                            np.min(sign * (axis.conj() @ z).real) >= limit / 2 - 1e-12
                        )
                        # Blind, with independent uniform choices at the two ages.
                        r = local.compare(local.terminal(g / sqrt(g.shape[1])))
                        assert sum(local.odd(r)[:2]) >= 1 / 3 - 1e-12
                        assert sign * np.vdot(axis, cross(r)).real >= limit / 2 - 1e-12


def test_three_counts_can_be_frozen():
    sec = local.launch(local.check_chart())
    zero = local.terminal(histories(sec, 0))
    for stop in (1, 2, 3):
        g = histories(sec, stop)
        # Disable only the first contact of 0 with 16, at count two.
        t = local.terminal(g[:, [2 if stop >= 2 else 0]])
        for k in local.SETTINGS:
            np.testing.assert_allclose(t[k], zero[k], rtol=0, atol=1e-13)
    assert np.linalg.norm(cross(np.eye(3) / 3)) < 1e-14
