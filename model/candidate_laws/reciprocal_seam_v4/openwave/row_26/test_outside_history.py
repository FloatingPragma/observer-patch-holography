"""Independent forward checks on both unprobed stops and the observed A visit."""

from itertools import product
import json

import numpy as np
from sympy import Matrix, zeros

from . import outside_history as h

WORDS = np.indices((3,) * 6).reshape(6, -1)
DATA = json.loads(h.OUT.read_text())
DEN = 2 * 32**7


def moments(swaps):
    """Hermitian parts of the actual sweep powers times DEN, in Gaussian integers."""
    a = np.eye(len(swaps[0]), dtype=np.int64)
    b = np.zeros_like(a)
    real, imag = [DEN * a], [b]
    for depth in range(1, 8):
        for edge in (1, 3, 0, 2, 4):
            k = swaps[edge]
            # Left multiplication by 2 T.
            a, b = a + b + a[k] - b[k], b - a + a[k] + b[k]
        scale = 32 ** (7 - depth)
        real.extend([(a + a.T) * scale, (b + b.T) * scale])
        imag.extend([(b - b.T) * scale, (a.T - a) * scale])
    return np.array([real, imag])


def visit(x, p):
    """2 T X T† on all fifteen Hermitian columns, real and imaginary parts."""
    a, b = x
    u, v = a[:, p], b[:, p]
    return np.stack([a + u[:, :, p] - v + b[:, :, p], b + v[:, :, p] + u - a[:, :, p]])


def odd(x, p):
    # Twice the expected odd projector, without a probability normalization.
    return np.trace(x[0] - x[0][:, p], axis1=1, axis2=2)


def test_both_exteriors_and_exact_slopes():
    # Work by colour counts, without a permutation-algebra factorization.
    # The largest unscaled power has entry norm <=32^7. Up to five
    # conjugations, traces and the factors below fit in signed int64.
    counts = np.stack([(WORDS == j).sum(0) for j in range(3)], axis=1)
    outside = np.zeros((4, 81**2, 15), np.int64)
    rates = np.zeros((4, 15), np.int64)
    diagonal = np.zeros((729, 15), np.int64)
    for count in np.unique(counts, axis=0):
        ids = np.flatnonzero((counts == count).all(1))
        p = [
            np.searchsorted(
                ids, np.arange(729).reshape((3,) * 6).swapaxes(j, j + 1).ravel()[ids]
            )
            for j in range(5)
        ]
        x = moments(p)
        diagonal[ids] = x[0].diagonal(axis1=1, axis2=2).T
        left, right = visit(x, p[1]), visit(x, p[3])
        y = visit(left, p[3])
        z = visit(visit(visit(y, p[0]), p[2]), p[4])
        assert np.array_equal(z, 32 * x)

        # Partial trace over 2,3 keeps every four-holder matrix element.
        inside = (ids // 9) % 9
        index = (ids // 81) * 9 + ids % 9
        i, j = np.where(inside[:, None] == inside)
        for table, part in zip(outside, (*x, *y), strict=True):
            np.add.at(table, 81 * index[i] + index[j], part[:, i, j].T)

        # All rates times 16. Read B contacts after A and the two ordered
        # triple scores separately, including their isolated first turns.
        middle = 4 * (odd(x, p[1]) + odd(x, p[3]))
        rates[0] += odd(y, p[0]) + odd(y, p[4])
        rates[1] += middle
        rates[2] += 2 * odd(y, p[2])
        rates[3] += middle + 4 * (odd(left, p[2]) + odd(right, p[2]))
    expected = Matrix(rates.tolist()) / (16 * 729 * DEN)
    expected = expected.col_join(
        10 * expected.row(0) + 4 * expected.row(1) + 2 * expected.row(2)
    )
    assert expected == h.tables()[1]
    directions = Matrix.hstack(*h.arms().values())
    rows = Matrix(np.unique(outside.reshape(-1, 15), axis=0).tolist())
    assert rows * directions == zeros(rows.rows, directions.cols)
    assert (expected * directions).rank() == 2
    # Exact word table of the two independent half turns in one common
    # basis. Every polynomial in the sweep is common-rotation invariant.
    a, b, i, j, c, d = WORDS
    history = np.zeros_like(diagonal)
    for u, v in product((b, i), (c, j)):
        word = np.ravel_multi_index((a, b, c, d, u, v), (3,) * 6)
        np.add.at(history, word, diagonal)
    raw = h.coefficients() @ history
    assert Matrix(raw.tolist()) / (4 * 729 * DEN) == expected


def direct(rho):
    # All histories of a,b,c,d before A and u,v at 1,4 after A.
    # Contract four local effects instead of building a 729-square
    # matrix for each final word. The interior colours are never read.
    eye = np.eye(3)
    swap = np.eye(9).reshape(3, 3, 9).swapaxes(0, 1).reshape(9, 9)
    turn = (np.eye(9) + 1j * swap) / (1 + 1j)
    total = np.zeros(729)
    for basis in h.one_visit.bases():
        rays = np.array([np.outer(v, v.conj()) for v in basis.T])
        effects = []
        for left in (True, False):
            proj = [np.kron(r, eye) if left else np.kron(eye, r) for r in rays]
            kernels = [end @ turn @ start for start, end in product(proj, repeat=2)]
            effects.append(np.array([k.conj().T @ k for k in kernels]))
        y = np.einsum(
            "abcdABCD,xAa,yBb,zCc,wDd->xyzw",
            rho.reshape((3, 9, 9, 3) * 2),
            rays,
            *effects,
            rays,
            optimize=True,
        )
        assert np.max(abs(y.imag)) < 1e-15
        total += y.real.reshape((3,) * 6).transpose(0, 1, 3, 5, 2, 4).ravel() / 4
    return total


def test_terminal_words_and_stored_rates():
    replay = h.report()
    assert DATA["scale"] == replay["scale"] == 10**11
    assert DATA["order"] == replay["order"] == ["o", "m", "i", "Q", "total"]
    assert DATA["arms"].keys() == replay["arms"].keys() == h.arms().keys()
    base = direct(h.s.reference())
    unit = DATA["scale"]
    np.testing.assert_allclose(unit * base, DATA["reference"], atol=0.501, rtol=0)
    np.testing.assert_allclose(replay["reference"], DATA["reference"], atol=1, rtol=0)
    for name, v in h.arms().items():
        stored = DATA["arms"][name]
        run = replay["arms"][name]
        assert sum(map(abs, v)) == 1
        assert stored["coefficients"] == run["coefficients"] == list(map(str, v))
        assert stored["slopes"] == run["slopes"]
        slope = np.array(h.tables()[1] * v, float).ravel()
        delta = direct(h.density(v))
        np.testing.assert_allclose(h.coefficients() @ delta, slope, atol=1e-14, rtol=0)
        for side, sign in (("plus", 1), ("minus", -1)):
            joint = base + sign * delta / 32
            assert min(joint) > 0 and abs(sum(joint) - 1) < 1e-13
            np.testing.assert_allclose(unit * joint, stored[side], atol=0.501, rtol=0)
            np.testing.assert_allclose(run[side], stored[side], atol=1, rtol=0)
        # Include rounding of both totals when normalizing the two arms.
        est = 16 * (h.decode(stored["plus"]) - h.decode(stored["minus"]))
        a = abs(h.coefficients())
        bound = 32 * 0.501 * (a.sum(1) + 729 * a.max(1)) / (unit - 729 * 0.501)
        assert np.all(abs(est - slope) < bound)
