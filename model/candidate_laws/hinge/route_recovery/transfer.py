"""Exact algebra on the measured columns. No probability enters the replay."""

from itertools import product

import numpy as np

from .. import memory

IDENTITY = np.eye(4, dtype=np.int64)
EXCHANGE = IDENTITY[::-1]
SIGNS = (1, -1)


def check_update(matrix, sign):
    """Apply the measured real map to a complex basis as a mathematical test."""
    axes = {
        "I": np.eye(2, dtype=int),
        "X": np.array([[0, 1], [1, 0]]),
        "Y": np.array([[0, -1j], [1j, 0]]),
        "Z": np.diag([1, -1]),
    }
    questions = {a + b: np.kron(x, y) for a, x in axes.items() for b, y in axes.items()}
    for name, q in questions.items():
        counts = memory.check({name: 1}, "XX", sign)
        expected = sum(n * questions[key] for key, n in counts.items())
        actual = matrix @ q @ matrix.T
        assert np.array_equal(actual, expected)
        aq = EXCHANGE @ q
        if np.array_equal(aq, q @ EXCHANGE):
            assert np.array_equal(actual, 5 * q + 4 * sign * aq)
        else:
            assert np.array_equal(actual, 3 * q)


def check_code(matrices):
    """Two logical labels in the conditional channel with the sign forgotten."""
    for i, a in enumerate(matrices):
        for j, b in enumerate(matrices):
            gram = a.T @ b
            expected = (
                5 * IDENTITY + 4 * SIGNS[i] * EXCHANGE if i == j else 3 * IDENTITY
            )
            assert np.array_equal(gram, expected)
            for pair in ((0, 1), (2, 3)):
                assert np.array_equal(
                    gram[np.ix_(pair, pair)], (5 if i == j else 3) * np.eye(2)
                )
            if i == j:
                assert gram[0, 3] != 0  # 00,11 fails the scalar compression test.
    for i, j in product(range(2), repeat=2):
        unit = np.outer(IDENTITY[i], IDENTITY[j])
        output = sum(k @ unit @ k.T for k in matrices)
        assert np.array_equal(output, 8 * unit + 2 * EXCHANGE @ unit @ EXCHANGE)
        decoded = output[:2, :2] + output[2:, 2:][::-1, ::-1]
        assert np.array_equal(decoded, 10 * unit[:2, :2])


def check_transfer(matrices):
    for sign, k in zip(SIGNS, matrices, strict=True):
        assert np.array_equal(k, 2 * IDENTITY + sign * EXCHANGE)
        check_update(k, sign)
    check_code(matrices)


def repeated(matrix, matrices):
    """Would any pair of these maps give this response up to one nonzero gain?"""
    for a, b in product(matrices, repeat=2):
        candidate = a @ b
        if matrix[0, 0] and np.array_equal(
            matrix * candidate[0, 0], candidate * matrix[0, 0]
        ):
            return True
    return False
