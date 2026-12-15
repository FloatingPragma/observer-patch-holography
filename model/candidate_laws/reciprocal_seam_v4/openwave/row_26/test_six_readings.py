"""Every qutrit word and every two-basis assignment, including invisible controls."""

from itertools import product

import numpy as np
import pytest
from sympy import Matrix, Rational, eye, ones, zeros

from . import six_readings as read, six_way as src


def diagonal(blue):
    """729 times the joint label probability derivatives of the swap products."""
    # Red is the label basis, blue its qutrit Fourier basis.
    # The factor is 3 times the squared ray overlap minus 1.
    basis = np.array([i in blue for i in range(6)])
    words = read.WORDS
    return np.stack(
        [
            np.prod(
                [
                    (3 * (words[:, a] == words[:, b]) - 1) * int(basis[a] == basis[b])
                    for a, b in edges
                ],
                axis=0,
            )
            for edges in src.PAIRS
        ],
        axis=1,
    )


def test_all_histograms_and_lower_bound():
    g = src.gram(2)
    assert g.rank() == 10 and g * ones(15, 1) == 48 * ones(15, 1)
    assert Matrix(read.PRODUCTS.T @ read.PRODUCTS) == 729 * g
    for flags in product((0, 1), repeat=6):
        blue = tuple(i for i, on in enumerate(flags) if on)
        ids = read.active(blue)
        raw = diagonal(blue)
        assert tuple(np.flatnonzero(raw.any(axis=0))) == ids
        if len(blue) % 2:
            assert not ids
        elif len(blue) in (0, 6):
            assert np.array_equal(raw, read.PRODUCTS)
        else:
            assert len(ids) == 3
            mask = Matrix([int(i in ids) for i in range(15)])
            assert g * mask == 8 * ones(15, 1) + 8 * mask
            assert Matrix(raw[:, ids].T @ raw[:, ids]) == 729 * (
                4 * eye(3) + 4 * ones(3)
            )
    # A genuine contrast invisible even to the full first three histograms.
    c = src.contrast((0, 1, 2))
    assert sum(map(abs, c)) == 6
    for blue in read.settings(4)[:3]:
        assert Matrix(diagonal(blue)) * c == zeros(729, 1)
    assert (
        max(
            map(
                abs,
                Matrix(read.PRODUCTS[:, read.active((0, 3))].T @ diagonal((0, 3)))
                * c
                / 729,
            )
        )
        == 4
    )


@pytest.mark.parametrize("n,bound", [(4, Rational(19, 16)), (5, Rational(5, 16))])
def test_exact_inverse_and_word_counts(n, bound):
    response = Matrix.vstack(
        *[
            Matrix(read.PRODUCTS[:, read.active(blue)].T @ diagonal(blue)) / 729
            for blue in read.settings(n)
        ]
    )
    inv = read.decoder(n)
    assert inv * response == eye(15)
    assert max(sum(map(abs, inv.row(i))) for i in range(15)) == bound
    # Exact ranges of the single-word contributions to each coefficient.
    scaled = np.array(48 * inv, dtype=np.int64)
    assert Matrix(scaled) == 48 * inv
    total = np.zeros(15, dtype=np.int64)
    start = 0
    for sites in read.settings(n):
        group = read.active(sites)
        stop = start + len(group)
        values = read.PRODUCTS[:, group] @ scaled[:, start:stop].T
        total += np.ptp(values, axis=0) ** 2
        start = stop
    assert Rational(int(total.max()), 48**2) == Rational(387 if n == 4 else 81, 16)
    # Unequal sample totals. A physical arithmetic control with 1/32 uniform
    # and 31/32 all-red label zero, read in the actual assigned bases.
    ref = np.full((n, 729), 2048)
    for i, sites in enumerate(read.settings(n)):
        red = [k for k in range(6) if k not in sites]
        ref[i, (read.WORDS[:, red] == 0).all(axis=1)] += 3 ** len(red) * 31 * 2048
    for k in range(15):
        delta = np.stack([diagonal(sites)[:, k] for sites in read.settings(n)])
        actual = read.estimate(3 * (ref + delta), ref)
        np.testing.assert_allclose(
            actual, np.eye(15)[k] / (32 * 2048), rtol=0, atol=3e-15
        )
