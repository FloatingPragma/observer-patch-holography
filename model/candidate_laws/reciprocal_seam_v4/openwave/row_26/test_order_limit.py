"""An end triple evolves autonomously on A, before B couples it to the rest."""

from math import cosh, log, sinh, sqrt

import numpy as np
from scipy.linalg import expm

EYE = np.eye(27)
words = np.arange(27).reshape(3, 3, 3)
L, R, F = [
    (EYE - EYE[words.swapaxes(i, j).ravel()]) / 2 for i, j in ((0, 1), (1, 2), (0, 2))
]
C = L + R + F
T = EYE - (1 + 1j) * R
U = EYE - (1 + 1j) * L
A = R + 2 * T.conj().T @ L @ T
B = L + 2 * U.conj().T @ R @ U
D = A - C
E = B - C
X = T @ D @ T.conj().T
THREE_MIXED = (4 * C @ (3 * EYE - C)) / 3


def test_exact_three_colour_algebra():
    assert np.trace(THREE_MIXED) == 48
    assert not np.any(THREE_MIXED @ THREE_MIXED - 3 * THREE_MIXED)
    assert not np.any(X - (L - F))
    assert not np.any(X @ E + E @ X)
    for op in (D, E, X):
        assert not np.any(4 * op @ op - THREE_MIXED)
        assert not np.any(2 * C @ op - 3 * op)
        assert not np.any(2 * op @ C - 3 * op)
        assert np.trace(op) == 0


def gibbs(q, beta):
    z = expm(-beta * q)
    return z / np.trace(z)


def test_one_visit_pressure_and_optimal_error():
    def distance(r, s):
        return sum(abs(np.linalg.eigvalsh(r - s))) / 2

    for beta in (0, 0.1, 2 * log(2) / 3, 1.8):
        k = sqrt(3) / 2
        w = np.exp(-1.5 * beta)
        z = 10 + 16 * w * cosh(k * beta) + w * w
        p = (8 * w * cosh(k * beta) + w * w) / z
        d = -16 * k * w * sinh(k * beta) / z
        a, b = gibbs(A, beta), gibbs(B, beta)
        for q, rho in ((A, a), (B, b)):
            for op in (L, R, F):
                assert abs(np.trace(op @ rho) - p) < 1e-14
            assert abs(np.trace((q - C) @ rho) - d) < 1e-14
        out = T @ a @ T.conj().T
        assert abs(np.trace(L @ out) - p - d / 2) < 1e-14
        assert abs(distance(out, b) + d * sqrt(2 / 3)) < 1e-14
        # Sharp simultaneous error over one pair of targets, prior to the next B.
        start = (a + T.conj().T @ b @ T) / 2
        for rho, target in ((start, a), (T @ start @ T.conj().T, b)):
            assert abs(distance(rho, target) + d / sqrt(6)) < 1e-14
        if 0.46 < beta < 0.47:
            assert 0.06150 < distance(start, a) < 0.06151
            assert 0.09140 < p + d < 0.09141
            assert 0.16672 < np.trace(L @ out).real < 0.16673
