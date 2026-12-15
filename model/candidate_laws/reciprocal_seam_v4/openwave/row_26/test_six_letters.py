"""The full label detector, its minimum horizon, and its finite sensitivity."""

from itertools import combinations

import numpy as np
from sympy import Matrix, eye

from . import six_letters as r, six_readings as read, six_way as src, steady_source as s


def test_every_word_against_the_actual_turns():
    initial, first, d = r.numerators()
    np.testing.assert_array_equal(initial, read.PRODUCTS)
    np.testing.assert_array_equal(s.WORDS, read.WORDS)
    # Move each terminal word back over the actual visits in its count
    # sector. Dyadic arithmetic is exact here. No symmetry reduction.
    for ids in s.groups():
        words = s.WORDS[ids]
        swaps = {edge: np.searchsorted(ids, s.perm(words, *edge)) for edge in src.EDGES}
        for delay, table, scale in ((1, first, 4), (2, d, 32)):
            u = np.eye(len(ids), dtype=complex)
            for layer in (s.A,) if delay == 1 else (s.B, s.A):
                for i in layer:
                    u = (u - 1j * u[swaps[i, i + 1]]) / (1 - 1j)
            for k, matching in enumerate(src.PAIRS):
                v = u
                for edge in matching:
                    v = 3 * v[swaps[edge]] - v
                np.testing.assert_array_equal(
                    scale * (u.conj() * v).sum(0), table[ids, k]
                )


def test_no_earlier_histograms_and_no_proper_subsets_alone():
    targets = src.steady()[[0, 3], :]
    initial, first, d = r.numerators()

    def check(rows, rank, extra):
        # The Gram matrix has exactly the row space of the table.
        g = Matrix(rows.T @ rows)
        assert g.to_DM().rank() == rank
        assert g.col_join(targets).to_DM().rank() == rank + extra

    check(initial, 10, 2)
    check(first, 6, 2)
    check(np.vstack([initial, first]), 11, 2)
    check(d, 15, 0)
    for n, rank, both in ((3, 4, 13), (4, 12, 15), (5, 12, 15)):
        table = np.vstack(
            [
                d.reshape((3,) * 6 + (15,)).sum(axis=omit).reshape(-1, 15)
                for omit in combinations(range(6), 6 - n)
            ]
        )
        check(table, rank, 2)
        check(np.vstack([initial, table]), both, 15 - both)


def test_inverse_sensitivity_and_count_handling():
    d = r.numerators()[2]
    assert r.inverse() * Matrix(d.T @ d) == r.SCALE * eye(15)
    gains = src.steady()[[0, 3], :] * r.inverse() * Matrix(d.T)
    for i, limit in enumerate((39901, 166265)):
        words = list(gains.row(i))
        assert limit - 1 < 100000 * (max(words) - min(words)) < limit
    # Control with uniform component 1/32 and all equal letters otherwise.
    # This compares integer counts even when the two sample totals differ.
    ref = np.full(729, 2048)
    ref[0] += 31 * 729 * 2048
    assert not np.any(d.sum(axis=0))
    for j, col in enumerate(d.T):
        assert np.min(ref + col) > 0
        np.testing.assert_allclose(
            r.estimate(3 * (ref + col), ref), np.eye(15)[j] / 2048, rtol=0, atol=2e-15
        )
