"""Carrier tests before and after one count, including correlated alternatives."""

from itertools import combinations
from math import cos, pi, sqrt

import numpy as np

from . import neutral_clock as n


def test_local_ports_and_two_projections():
    g = 284 / 6400  # Full integer check in test_neutral_clock.py.
    k = 0.1
    carrier = np.exp(1j * (pi + k) * np.arange(5)) / sqrt(5)
    ports = (np.eye(5)[:, :-1] + np.exp(1j * k) * np.eye(5)[:, 1:]) / sqrt(2)
    np.testing.assert_allclose(ports.conj().T @ carrier, 0, rtol=0, atol=1e-14)
    np.testing.assert_allclose(
        np.linalg.eigvalsh(ports @ ports.conj().T),
        1 - np.cos(pi * np.arange(5) / 5),
        rtol=0,
        atol=1e-14,
    )
    for count in range(1, 5):
        ops = n.rotations(count)
        dim = len(ops[0])
        # Ranges of the two projections, omitting the spectator internal ray.
        a = np.kron(carrier[:, None], np.eye(dim))
        b = np.vstack([z * v.conj().T for z, v in zip(carrier, ops, strict=True)])
        s = np.linalg.svd(a.conj().T @ b, compute_uv=False)
        assert abs(s[0] - 1) < 1e-13 and s[1] ** 2 < 1 - g
        if count == 1:
            # Direct full operator inequality for arbitrary correlated inputs.
            u = np.kron(np.eye(5), np.ones((9, 9)) / 9)
            cost = 2 * np.eye(45) - a @ a.conj().T - b @ b.conj().T
            assert (
                np.linalg.eigvalsh(cost - (1 - sqrt(1 - g)) * (np.eye(45) - u))[0]
                > -1e-13
            )
    eps = 1e-9
    for d, limit in ((eps, 0.000045), (4 * eps / (1 - cos(pi / 5)), 0.000151)):
        w = 2 * d / (1 - sqrt(1 - g))
        assert w + sqrt(d + eps) < limit


def test_controlled_rank_input():
    links = n.waves.wiring(False)
    vector = (-1.0) ** np.arange(9) / 3
    uniform = np.ones(9) / 3
    for field in (-1, 0):
        sector, index, _, _ = n.sectors(links, field)
        first, second = n.layers(sector, index)
        for pitch in (0, 0.1):
            carrier = np.exp(1j * (pi + pitch) * np.arange(-2, 3)) / sqrt(5)
            # Z ray sharp on the left site of each cell in both launches.
            x = np.zeros((5, 2, 9), complex)
            for j, v in enumerate(n.rotations(1)):
                x[j, 0] = carrier[j] * (v.conj().T @ vector)
            y = np.kron(np.kron(carrier, [1, 0]), uniform)

            def match(z):
                return np.linalg.norm(carrier.conj() @ z.reshape(5, -1)) ** 2

            assert abs(match(x) - 37 / 45) < 1e-13
            # Marking the cell and then ignoring that mark.
            for op in (np.eye(90), first):
                marked = sum(
                    match(op[:, 18 * j : 18 * j + 18] @ row.ravel())
                    for j, row in enumerate(x)
                )
                assert abs(marked - 1 / 5) < 1e-13
            x = first @ x.ravel()
            assert abs(match(x) - 1) < 1e-13
            x, y = second @ x, second @ (first @ y)

            def middle(z):
                return np.linalg.norm(z.reshape(10, 9)[4]) ** 2

            assert abs(middle(x) - middle(y)) < 1e-13
            a, b = middle(second @ (first @ x)), middle(second @ (first @ y))
            assert b - a > 0.028
            if field == -1 and pitch == 0:
                np.testing.assert_allclose(
                    [a, b], [0.166865128, 0.199750014], atol=5e-10, rtol=0
                )


def test_one_random_neutral_sign():
    # Integer check of the spectrum of twice the sum of 36 odd projectors.
    for r in range(1, 5):
        words = list(combinations(range(9), r))
        nwords = len(words)
        eye = np.eye(nwords, dtype=np.int64)
        delta = np.zeros_like(eye)
        inv = {word: j for j, word in enumerate(words)}
        for a, b in combinations(range(9), 2):
            swap = {a: b, b: a}
            indices = [inv[tuple(sorted(swap.get(j, j) for j in w))] for w in words]
            delta += eye - eye[indices]
        assert np.array_equal(delta, delta.T)
        assert np.linalg.matrix_rank(delta) == nwords - 1
        factor = eye
        denom = 1
        for m in range(1, r + 1):
            k = m * (10 - m)
            factor = factor @ (k * eye - delta)
            denom *= k
        np.testing.assert_array_equal(factor * nwords, np.full_like(eye, denom))
