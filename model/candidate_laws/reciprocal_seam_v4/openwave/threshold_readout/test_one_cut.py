"""Exact moment witnesses, stability, and realizations of every shorter record."""

import json
from pathlib import Path

import numpy as np

from . import one_cut as a
from .positive_action import positive

D = json.loads(Path(a.__file__).with_suffix(".json").read_bytes())
ERR = 25000  # billionths of the observed slope


def test_replay():
    a.verify(a.read(), D)
    other = json.loads(Path(a.t.__file__).with_suffix(".json").read_bytes())
    assert D["holders"][3:5] == [1557804864, 1557804352]
    assert D["cut"] == 3 and D["unit"] == 10**9
    for label in "NP":
        x = a.slopes(D[label])
        expected = np.asarray(other[label]["response"])[0, 3::4, 3, 3]
        assert max(abs(x[:5] - expected)) < 15


def test_thresholds():
    for label, (short, long) in a.VECTORS.items():
        r = a.slopes(D[label])
        n, h = len(short), len(long)
        assert len(r) == 2 * h - 1 and h == n + 3
        g, b, m = a.blocks(r[: 2 * n + 1], n)
        assert short @ m @ short + 4 * sum(map(abs, short)) ** 2 * ERR < 0
        # Stable realization through 2n. The triangular change makes entries
        # sums of at most four rates even for the last row.
        for sign in (-1, 1):
            c = np.eye(n, dtype=int) - sign * np.eye(n, k=-1, dtype=int)
            q = c @ (2 * g + sign * b) @ c.T

            def twice(k):
                if k == 0:
                    return 2 * r[0]
                return r[k] - (r[k - 2] if k > 1 else 0)

            for i, j in np.ndindex(n, n):
                assert q[i, j] == twice(abs(i - j)) + sign * twice(i + j + 1)
            assert positive(q - 4 * n * ERR * np.eye(n, dtype=int))
        # The omitted extension of G has no dependence on the two dummy terms.
        big = a.blocks(np.r_[r, 0, 0], h)[0]
        assert np.array_equal(big, a.blocks(np.r_[r, 77, 99], h)[0])
        assert long @ big @ long + h * sum(map(abs, long)) ** 2 * ERR < 0
        prev = big[:-1, :-1]
        assert positive(prev - (h - 1) ** 2 * ERR * np.eye(h - 1, dtype=int))
        # G through 2h−3 is invertible. The last free H entry uses 2h−2.
        g0, b0, _ = a.blocks(r, h - 1)
        assert np.array_equal(g0, prev)
        assert np.array_equal(b0[:, 0], g0[:, 1])
        assert np.array_equal(b0[:, 1:-1], g0[:, :-2] + g0[:, 2:])
