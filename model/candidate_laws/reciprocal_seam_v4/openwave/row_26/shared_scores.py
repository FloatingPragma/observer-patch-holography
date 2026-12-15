"""Passive comparisons of two overlapping score registers at an A visit."""

from itertools import product
import numpy as np
from flint import nmod_mat


def swap(n, i, j):
    size = 3**n
    return (
        np.eye(size, dtype=int)
        .reshape((3,) * (2 * n))
        .swapaxes(i, j)
        .reshape(size, size)
    )


S, T, V = (swap(3, i, j) for i, j in ((0, 1), (1, 2), (0, 2)))
C = S @ T


def colour(y):
    """Left, before A. Coefficients of 1 and sqrt(3), without final normalization."""
    a, b, c = [
        np.kron(np.eye(3**j), np.kron(y, np.eye(3 ** (2 - j)))) for j in range(3)
    ]
    free = 8 * a + 4 * b + 6 * c + (a - c) @ C + (c - b) @ C.T
    free = free + 1j * ((b - a) @ S + (c - b) @ T + (a - c) @ V)
    root = 2 * (a + b + c) + 1j * ((b - a) @ S + 2 * (c - b) @ T)
    return free, root


def sectors(n):
    """Colour content of the row word minus that of the column word."""
    counts = np.array(
        [[w.count(i) for i in range(3)] for w in product(range(3), repeat=n)]
    )
    return counts[:, None] - counts[None, :]


def rank_table():
    """Lower bound on combined span by reduction, i -> 22 and sqrt(3) -> 10."""
    prime, imag, root = 97, 22, 10
    assert (imag**2 + 1) % prime == (root**2 - 3) % prime == 0
    half = pow(2, -1, prime)
    third = pow(3, -1, prime)

    def layer(z):
        def turn(j):
            return (
                ((1 - z) * np.eye(81, dtype=int) + (1 + z) * swap(4, j, j + 1))
                * half
                % prime
            )

        return turn(0) @ turn(2) % prime

    u, adj = layer(imag), layer(-imag)
    pre, post = (
        ((S + T + V) + sign * imag * root * (C - C.T)) * third % prime
        for sign in (-1, 1)
    )
    for r in (pre, post):
        assert np.array_equal(r @ r % prime, np.eye(27))
    flip = np.arange(81).reshape((3,) * 4).transpose(3, 2, 1, 0).reshape(81)
    small, large = sectors(3), sectors(4)
    rows = []
    for x, y in ((0, 0), (1, 0), (1, 1), (2, 0), (2, 1), (3, 0)):
        difference = (x, y, -x - y)
        j, k = np.where((small == difference).all(2))
        m, n = np.where((large == difference).all(2))

        # Pinch each triple matrix unit by (X + R X R)/2.
        def pinch(r):
            return (
                (
                    np.eye(len(j), dtype=int)
                    + r[j[None, :], j[:, None]] * r[k[:, None], k[None, :]]
                )
                * half
                % prime
            )

        raw = np.zeros((len(j), 81, 81), dtype=int)
        for s in range(3):
            raw[np.arange(len(j)), 3 * j + s, 3 * k + s] = 1
        left = (
            np.vstack(
                (pinch(pre) @ raw[:, m, n], pinch(post) @ (adj @ raw @ u)[:, m, n])
            )
            % prime
        )
        # The reflected register uses the same ordered roles.
        loc = np.zeros((81, 81), dtype=int)
        loc[m, n] = np.arange(len(m))
        right = left[:, loc[flip[m], flip[n]]]
        rows.append(nmod_mat(np.vstack([left, right]).tolist(), prime).rank())
    return rows


if __name__ == "__main__":
    print(rank_table())
