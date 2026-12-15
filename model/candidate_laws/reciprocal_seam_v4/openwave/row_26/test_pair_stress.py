"""An undetermined local stress even after normalizing the one-marker total."""

import numpy as np
import sympy as sp

from . import six_radii as s
from . import stress_balance


def spread(weights, value):
    return np.multiply.outer(np.asarray(weights), value)


def change(previous, now, following):
    r = np.array([0, 0, -1, 0, 1, 0, 0])
    h = np.array([0, 0, 1, 2, 1, 0, 0]) / 2
    q = spread(-np.diff(r), (previous + now) / 2)
    m = spread(r[:-1] + r[1:], (now - previous) / 2)
    j = spread(r, (following - previous) / 2)
    k = spread(h, following - 2 * now + previous)
    return q, m, j, k


def test_for_arbitrary_records():
    # Coefficients of every four consecutive readings, including both walls.
    a, b, c, d = np.eye(4)
    q, m, j, k = change(a, b, c)
    q1, m1, _, _ = change(b, c, d)
    assert not (q1 - q + np.diff(j, axis=0)).any()
    assert not (m1 - m + np.diff(k, axis=0)).any()
    assert not (m + m1 - j[:-1] - j[1:]).any()
    assert not j[[0, -1]].any() and not k[[0, -1]].any()
    assert not q.sum(0).any() and not m.sum(0).any()
    assert (q + q1 - k[:-1] - k[1:]).any()


def site_scores(first):
    row = [2 * s.P[0]]
    for i in range(1, 5):
        a = i - (i - first) % 2
        b = 2 * i - 1 - a
        row.append(s.P[a] + 2 * s.T[a].conj().T @ s.P[b] @ s.T[a])
    q = np.array(row + [2 * s.P[-1]])
    m, j, k, _ = stress_balance.step(q, s.P, first)
    return q, m, j, k


def modified(first, alternate):
    u, v = (s.A, s.B) if first else (s.B, s.A)
    p = s.P[2]
    x = v @ p @ v.conj().T, p, u.conj().T @ p @ u
    if alternate:
        x = [2 * y if (first + i) % 2 else 0 * y for i, y in enumerate(x)]
    return [a + b for a, b in zip(site_scores(first), change(*x), strict=True)]


def test_positive_local_scores_and_counterexample():
    # All inputs in the one-marker space. All matrix entries are exact dyadics.
    for first, u in [(1, s.A), (0, s.B)]:
        q, m, j, k = modified(first, True)
        q1, m1 = (u.conj().T @ x @ u for x in modified(1 - first, True)[:2])
        assert not (q1 - q + np.diff(j, axis=0)).any()
        assert not (m1 - m + np.diff(k, axis=0)).any()
        assert not (m + m1 - j[:-1] - j[1:]).any()
        assert not (q.sum(0) - site_scores(first)[0].sum(0)).any()
        assert not (
            q - site_scores(first)[0] - spread([0, 1, -1, -1, 1, 0], s.P[2])
        ).any()
        # Exact Gaussian rationals, scaling by four.
        for cell in q:
            result = 4 * cell
            a, b = result.real.astype(int), result.imag.astype(int)
            assert np.array_equal(a + 1j * b, result)
            # det(xI+M) has no positive root if every coefficient is nonnegative.
            matrix = sp.Matrix(a) + sp.I * sp.Matrix(b)
            assert matrix == matrix.H
            assert min((-matrix).charpoly().all_coeffs()) >= 0
    assert modified(0, False)[0][2, 4, 4] == -1 / 8
    # The weight interval [0,1] is sharp for the alternative.
    assert site_scores(0)[0][1, 3, 3] == 0 and s.P[2, 3, 3] == 1 / 2
    x = s.T[2].conj().T[:, 3]
    assert np.vdot(x, s.P[2] @ x) == 1 / 2
    assert np.vdot(x, modified(0, True)[0][2] @ x) == 0


def test_stationary_contrast_and_shells():
    # Multiply the inner-minus-dephased operator by six for exact arithmetic.
    contrast = np.zeros((6, 6))
    for i, j in zip(s.RING[:3], s.RING[3:], strict=True):
        contrast[i, j] = contrast[j, i] = -1
    assert not (s.A @ contrast @ s.A.conj().T - contrast).any()
    assert not (s.B @ contrast @ s.B.conj().T - contrast).any()
    assert np.trace(contrast @ s.P[2]) == 1
    # Twelve times the middle-minus-dephased contrast.
    middle = np.zeros_like(contrast)
    for i, j in zip(s.RING, np.roll(s.RING, -2), strict=True):
        middle[i, j] = middle[j, i] = -1
    assert np.trace(middle @ s.P[2]) == 0
    weights = 6 * np.maximum(0, s.RADII[:, None] ** 2 - (s.X / 2) ** 2)
    for alt in (False, True):
        forces = []
        for first in (0, 1):
            q, m, j, k = modified(first, alt)

            def read(x):
                return np.trace(contrast @ x, axis1=-2, axis2=-1)

            assert np.array_equal(weights @ read(site_scores(first)[0]), [9, 45, 105])
            assert np.array_equal(read(q), [0, 1, 0, 0, 1, 0])
            assert np.array_equal(weights @ read(q), [0, 21, 81])
            for local in (q, site_scores(first)[0]):
                assert np.trace(middle @ (local[2] + local[3])) == 2
            assert not read(j).any()
            forces.append(read(k) - read(site_scores(first)[3]))
        assert not (forces[0] + forces[1]).any()
        assert np.any(forces[0]) == alt
