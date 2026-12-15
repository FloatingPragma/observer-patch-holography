"""End-triple thermometry from the measured rate list in order_wall.md."""

from functools import lru_cache

import numpy as np
from flint import arb
from scipy.linalg import expm

from . import exterior_balance as e

ONE = np.eye(27)
WORDS = np.arange(27).reshape((3,) * 3)
L, R, F = [
    (ONE - ONE[WORDS.swapaxes(i, j).ravel()]) / 2 for i, j in ((0, 1), (1, 2), (0, 2))
]
C = L + R + F
D = 2j * (L @ R - R @ L)
ALT = C @ (2 * C - 3 * ONE) / 9
T = ONE - (1 + 1j) * R
READINGS = [0.091401256, 0.242052563, 0.183358873, -0.091957617, 0.003336575]
WEIGHTS = lru_cache(maxsize=1)(e.ref.certificate)


def test_native_end_transport():
    a, b = C - D, C + D
    assert not np.any(T @ a @ T.conj().T - (R + 2 * L))
    assert not np.any(2 * T @ L @ T.conj().T - (L + F + D))
    assert not np.any(T @ (a + 2 * L) @ T.conj().T - (b + 2 * L))
    # The only correction by the end rate at either stop is the fixed score 2L.
    assert np.linalg.matrix_rank(np.stack([T @ L @ T.conj().T, L]).reshape(2, -1)) == 2
    trial = expm(-e.BETA * (b + 2 * L))
    trial /= np.trace(trial)
    assert abs(np.trace((R - F) @ trial)) < 1e-14
    assert abs(np.trace(L @ trial) - 0.115852705) < 1e-9


def products(readings):
    left, r, f, d, a = readings
    m = (left + r + f) / 3
    s = (1 + a - 2 * m) / 10
    u = (m - a) / 8
    split = sum((x - m) ** 2 for x in (left, r, f)) / 96 + d * d / 192
    return s * a, u * u - split


def test_gibbs_witness():
    p, q = products([arb(x, 0.0001) for x in READINGS])
    assert q - p > arb(".00005")
    # Nonzero chirality and unequal pair rates alone do not exclude the class.
    z = expm(-e.BETA * (2 * L + 0.8 * R + 1.4 * F + 0.7 * D))
    z /= z.trace()
    x, y = products([np.trace(z @ a).real for a in (L, R, F, D, ALT)])
    assert abs(x - y) < 1e-16


def test_actual_wall_and_full_inversion():
    # Compare both ends in their respective inward orders. The left is 012.
    w = WEIGHTS()
    terms = list(e.eigenvectors())
    frames = list(e.frames())
    turns = np.stack([np.kron(u, np.kron(u, u)) for u, _ in frames])
    weights = np.array([a for _, a in frames])
    for flip in (False, True):
        rho = w[-1] * ONE.astype(complex) / 27
        for v, b in zip(terms, w[:-1], strict=True):
            t = v.reshape((3,) * 6)
            y = (t.T if flip else t).reshape(27, 27)
            rho += b * y @ y.conj().T
        r = np.einsum(
            "i,ijk->jk", weights, turns @ rho @ turns.conj().transpose(0, 2, 1)
        )
        for sign, u in ((1, r), (-1, T.conj().T @ r @ T)):
            ops = np.stack((L, R, F, sign * D, ALT))
            readings = [np.trace(u @ x).real for x in ops]
            np.testing.assert_allclose(readings, READINGS, atol=6e-10, rtol=0)
            # The pressure balance fixes the outer rate from the central target.
            centre = e.ordered("B")
            z = expm(-e.BETA * centre)
            assert abs(readings[0] - np.trace((centre - 2 * R) @ z) / z.trace()) < 1e-14
            left, right = products(readings)
            correction = -np.log(left / right) / e.BETA
            assert abs(correction - 0.537202899) < 1e-9
            coeff = np.array([3.57473525, 0.59018278, 1.75296325, 0.910886, correction])
            h = np.einsum("i,ijk->jk", coeff, ops)
            trial = expm(-e.BETA * h)
            assert np.max(abs(trial / trial.trace() - u)) < 1e-9


def test_pressure_obstruction_all_wall_temperatures():
    # Mixed eigenvalues 5/2±sqrt(7)/2. The signed difference has trace
    # zero and mixed trace against the traceless part equal to −12.
    h = C + D + 2 * L
    mixed = 4 * C @ (3 * ONE - C) / 3  # three times the mixed projector
    centered = h - 2.5 * ONE
    assert not np.any(mixed @ (4 * centered @ centered - 7 * ONE))
    assert np.trace((R - L) @ centered) == -12
    assert not np.any((R - L) @ (mixed - 3 * ONE))
    # 5/sqrt(7)>7/4. 32 < 6/(.14 sqrt(7)/2) < 33.
    assert 25 * 16 > 7 * 49
    assert 32**2 * 7**3 < 600**2 < 33**2 * 7**3
    assert 200**8 * 15**3 < 110**8 * 88**3
    z = expm(-e.BETA * e.ordered("B"))
    assert 0.15065 < np.trace(z @ (C - e.ordered("B"))).real / z.trace().real < 0.15066


def test_far_sign_is_not_fixed():
    # Re-evaluate the central constraints and one end reading for each column.
    def outputs(v):
        def reduction(start):
            t = np.moveaxis(
                v.reshape((3,) * 6), (start, start + 1, start + 2), (0, 1, 2)
            ).reshape(27, 27)
            return t @ t.conj().T

        middle, wall = reduction(1), reduction(0)
        return [np.trace(middle @ op).real for op in (L, R, F, -D, ALT, ONE)] + [
            np.trace(wall @ F).real
        ]

    mixed = [1 / 3] * 3 + [0, 1 / 27, 1, 1 / 3]
    cols = np.array([*(outputs(v) for v in e.eigenvectors()), mixed]).T
    extra = np.zeros(729)
    extra[3 ** np.arange(5, -1, -1)] = np.array([1, -1, -1, 1, 1, -1]) / np.sqrt(6)
    more = np.array(outputs(extra))
    np.testing.assert_allclose(more, [0, 1 / 3, 1 / 3, 0, 0, 1, 1 / 3], atol=1e-14)
    old = np.array(WEIGHTS())
    trial = old - 0.01 * np.linalg.solve(cols[:6], more[:6])
    assert trial.min() > 0.0174
    new = cols @ trial + 0.01 * more
    assert np.max(abs((cols @ old - new)[:6])) < 1e-14
    assert 0.18518 < new[-1] < 0.18519
