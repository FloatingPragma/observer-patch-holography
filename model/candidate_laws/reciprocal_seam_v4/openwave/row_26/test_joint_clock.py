"""Compare modular phases and resolved entropy slopes on the timed six-holder guide."""

from math import log1p, sqrt

import numpy as np
import sympy as sp

from . import six_radii as six
from ..row_27 import weak_clock as w

X = (6 + 16 * sqrt(6)) / 75
A = X / (1 + X)
S = log1p(1.5 * X)
T = 1 / 256


def close(x, y, eps=5e-14):
    np.testing.assert_allclose(x, y, atol=eps, rtol=0)


def symmetric(n):
    # One normalized vector per colour count. No Haar integration.
    words = np.indices((3,) * n).reshape(n, -1)
    key = (n + 1) * (words == 1).sum(0) + (words == 2).sum(0)
    cols = (key[:, None] == np.unique(key)).astype(float)
    cols /= np.linalg.norm(cols, axis=0)
    assert cols.shape[1] == (n + 1) * (n + 2) // 2
    return cols @ cols.T


def reduce_to(rho, selected):
    grid = np.moveaxis(six.GRID, selected, range(len(selected)))
    cols = grid.reshape(3 ** len(selected), -1).T
    return sum(rho[np.ix_(i, i)] for i in cols)


def odd(n, i, j):
    grid = np.arange(3**n).reshape((3,) * n)
    ident = np.eye(3**n)
    return (ident - ident[grid.swapaxes(i, j).ravel()]) / 2


def reference():
    return (1 - A) * np.eye(729) / 729 + A * symmetric(6) / 28


def test_local_clock_on_every_pair():
    r = reference()
    assert (1 - A) / 729 - T / 6 > 0.0002049
    for perm in six.SWAP:
        close(r[perm][:, perm], r)
    for i in range(6):
        close(reduce_to(r, (i,)), np.eye(3) / 3)
        for j in range(i + 1, 6):
            p = odd(2, 0, 1)
            b = reduce_to(r, (i, j))
            close(np.trace(b @ p), (1 - A) / 3)
            vals, vec = np.linalg.eigh(b)
            clock = (
                vec * np.exp(1j * np.log(vals / vals[-1]) * np.pi / (2 * S))
            ) @ vec.T
            close(clock, np.eye(9) - (1 + 1j) * p)


def test_averaging_two_initial_orders_on_fresh_copies():
    p, q, h = (odd(3, i, j) for i, j in [(0, 1), (1, 2), (0, 2)])

    def reading(a, b):
        turn = np.eye(27) - (1 + 1j) * a
        return a + 2 * turn.conj().T @ b @ turn

    c = p + q + h
    close((reading(p, q) + reading(q, p)) / 2, c)
    alt = c / 1.5 - np.eye(27) + symmetric(3)
    close(alt @ alt, alt)
    close(np.trace(alt), 1)


def slopes(rho, change):
    # Resolve every outcome within the two reference eigenspaces. Use
    # a central reading as a check of the exact derivative.
    p, v = np.linalg.eigh(rho)
    d = np.diag(v.T @ change @ v).real
    h = 2**-16

    def entropy(z):
        f = p + z * d
        assert min(f) > 0
        return -f @ np.log(f)

    slope = -d @ np.log(p)
    close((entropy(h) - entropy(-h)) / (2 * h), slope, 2e-8)
    return slope


def test_triple_source_and_both_ends():
    r = reference()
    arms = dict(six.launches())
    for name in w.wave.binary.LABELS[1:]:
        change = w.marker(name)
        d = arms[name] - arms["dephased"]
        assert np.linalg.eigvalsh(d).min() > -1 / 6 - 1e-15
        for j in range(6):
            end = j in (0, 5)
            indices = (0, 1) if j == 0 else (4, 5) if j == 5 else (j - 1, j, j + 1)
            b = reduce_to(r, indices)
            if not end:
                close(b, (1 - A) * np.eye(27) / 27 + A * symmetric(3) / 10)
            dh = slopes(b, reduce_to(change, indices))
            for first in (0, 1):
                close((2 if end else 1) * dh, S * six.scores(d, first)[0][j])

        # Linear channels keep the absolute source difference even when
        # the blank itself changes. Check the two weak sweeps at D=2.
        def pooled(x):
            return w.round_trip(w.round_trip(x))

        if name == "inner":
            out = pooled(r)
            assert np.linalg.norm(out - r) > 1e-6
            close(w.odds(pooled(r + T * change) - out), T * w.odds(pooled(change)))


def test_alternating_control():
    b = reduce_to(reference(), (0, 1, 2))
    changed = np.zeros((27, 27))
    changed[5, 5] = 1  # 123
    changed[0, 0] = -1  # 111
    c = sum(odd(3, i, j) for i, j in ((0, 1), (1, 2), (0, 2)))
    close(np.trace(c @ changed), 1.5)
    close(slopes(b, changed), 1.25 * S)


def test_exact_scale_and_no_positive_full_solution():
    x, y = sp.symbols("x y")
    root = (6 + 16 * sp.sqrt(6)) / 75
    f = (1 + sp.Rational(27, 10) * x) ** 2 - (1 + 3 * x / 2) ** 3
    assert sp.expand(f.subs(x, root)) == 0
    assert (
        sp.expand(
            f
            - x
            * (sp.Rational(9, 10) + sp.Rational(27, 50) * x - sp.Rational(27, 8) * x**2)
        )
        == 0
    )
    g = (8 * y**3 + y**6) * (y**2 + 2) - y**2 * (10 + 16 * y**3 + y**6)
    assert sp.expand(g - 2 * y**2 * (y - 1) ** 2 * (y**2 - 2 * y - 5)) == 0
