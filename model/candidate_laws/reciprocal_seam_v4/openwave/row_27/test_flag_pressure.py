"""Check every layer block on 729 words and both pooled controls."""

from fractions import Fraction as F
from itertools import product
import json
import numpy as np
from . import flag_pressure as f


WORDS = np.indices((3,) * 6).reshape(6, -1).T


def indices(pattern):
    k = 6 - sum(pattern)
    words = np.full((2**k, 6), 2)
    words[:, np.array(pattern) == 0] = np.array(list(product(range(2), repeat=k)))
    return words @ 3 ** np.arange(5, -1, -1)


def layer(n, d, edges):
    u = np.eye(d**n, dtype=complex)
    for j in edges:
        perm = np.arange(len(u)).reshape((d,) * n).swapaxes(j, j + 1).ravel()
        u = (u + 1j * u[perm]) / (1 + 1j)
    return u


def test_every_layer_block():
    assert f.read() == json.loads(f.OUT.read_bytes())
    for parity in [0, 1]:
        edges = range(parity, 5, 2)
        u = layer(6, 3, edges)
        for pattern in product(range(2), repeat=6):
            indices_in = indices(pattern)
            compressed = layer(6 - sum(pattern), 2, f.turns(pattern, parity))
            unlike = [j for j in edges if pattern[j] != pattern[j + 1]]
            expected = np.zeros_like(u[:, indices_in])
            for choices in product([0, 1], repeat=len(unlike)):
                out = list(pattern)
                for j, bit in zip(unlike, choices, strict=True):
                    if bit:
                        out[j], out[j + 1] = out[j + 1], out[j]
                expected[indices(out)] = (
                    compressed * 1j ** sum(choices) / (1 + 1j) ** len(unlike)
                )
            np.testing.assert_array_equal(expected, u[:, indices_in])
    for n in range(2, 10):
        for count in range(1, n + 1):
            assert f.sector(n, count)["forced_compressed_swaps"] == list(
                range(n - count - 1)
            )


def test_uniform_marginal_cancellation():
    # Store each ensemble on just its nonzero rows. We verify there is no
    # leakage by checking closure under the five individual transpositions.
    marker = 3 ** np.arange(5, -1, -1)
    live = np.flatnonzero(((WORDS == 2).sum(1) == 4) & ((WORDS == 1).sum(1) == 1))
    rows = np.r_[marker, 364 - marker, 0, 364, live]
    word = WORDS[rows]
    flags = word == 2
    swap = []
    for j in range(5):
        new = word.copy()
        new[:, [j, j + 1]] = word[:, [j + 1, j]]
        swap.append((new[:, None, :] == word).all(-1).astype(float))
        assert np.all(swap[-1].sum(0) == 1)
    a, b = [
        np.linalg.multi_dot(
            [(np.eye(len(rows)) + 1j * t) / (1 + 1j) for t in swap[h::2]]
        )
        for h in [1, 0]
    ]
    for name, sign in [("plus", 1), ("minus", -1)]:
        rho = np.zeros_like(a)
        eye = np.eye(6)
        source = eye / 6 if sign == 1 else (eye - eye[::-1]) / 10
        rho[:6, :6] = rho[6:12, 6:12] = source / 4
        if sign == -1:
            rho[12, 12] = rho[13, 13] = 1 / 10
        same = (flags[14:, None, :] == flags[14:]).all(-1)
        rho[14:, 14:] = (sign * same + (1 - sign) * np.eye(30)) / 60
        r = np.rint(120 * rho.real)
        assert np.array_equal(r / 120, rho)
        for op in [a, b, *[np.diag(column) for column in flags.T]]:
            np.testing.assert_array_equal(r @ op, op @ r)
        for j in range(6):
            others = np.delete(word, j, axis=1)
            common = (others[:, None, :] == others).all(-1)
            colour = np.eye(3)[word[:, j]]
            np.testing.assert_array_equal(
                colour.T @ (common * r) @ colour, 40 * np.eye(3)
            )
        p = [F(120 - int(np.sum(r * t)), 240) for t in swap]
        record = f.controls()[name]
        o, m, i = p[:3]
        assert p == [o, o, i, o, o] and o == F(record["pressure"]) == F(13, 60)
        assert o + m + i == F(record["central_score"])
        assert 10 * o + 4 * m + 2 * i == F(record["Q"])
        assert (3 - i) / 4 == F(record["central_repeat"])
        assert (r[14:, 14:] * swap[0][14:, 14:]).sum() == 60 - 120 * F(
            record["pressure_4"]
        )
