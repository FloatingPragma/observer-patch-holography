"""Numerical spectrum of the folded tracial colour comparison.

With X_i = 3(Z_i + I/3)/sqrt(8·729), the full trace of X_i(n) X_j
is the centred G_ij(n). In an eigenbasis of F the (a,b) term carries
phase n(theta_b-theta_a). Symmetrizing the two reports retains the
cosine times the real Gram matrix of their folded matrix elements.
All inventories contribute before declaring any mode visible. Grouping
and ranks below are numerical diagnostics, with no exact simplicity claim.
"""

from collections import defaultdict
from itertools import product

import numpy as np
from scipy.linalg import schur

V = (np.eye(6)[:3] + np.eye(6)[:2:-1]) / np.sqrt(2)


def sectors():
    groups = defaultdict(list)
    for word in product(range(3), repeat=6):
        groups[tuple(word.count(j) for j in range(3))].append(word)
    assert len(groups) == 28
    for words in groups.values():
        index = {word: i for i, word in enumerate(words)}
        f = np.eye(len(words), dtype=complex)
        for j in (1, 3, 0, 2, 4):  # A, then B
            p = [index[w[:j] + w[j : j + 2][::-1] + w[j + 2 :]] for w in words]
            f = (f + 1j * f[p]) / (1 + 1j)
        yield f, 2 * (np.asarray(words).T == 1) - 1


def spectrum():
    cosine, elements = [], []
    for f, z in sectors():
        t, u = schur(f, output="complex")
        d = np.diag(t)
        assert np.max(abs(t - np.diag(d))) < 1e-12
        cosine.extend(np.cos(np.angle(d[:, None] * d.conj())).ravel())
        x = V @ (3 * z + 1) / np.sqrt(8 * 729)
        elements.extend(
            np.stack([(u.conj().T @ (row[:, None] * u)).ravel() for row in x], axis=1)
        )

    order = np.argsort(cosine)
    c, rows = np.asarray(cosine)[order], np.asarray(elements)[order]
    groups = np.split(np.arange(len(c)), np.flatnonzero(np.diff(c) > 1e-9) + 1)
    for group in groups:
        assert np.ptp(c[group]) < 1e-11
        y = np.vstack((rows[group].real, rows[group].imag))
        # Rank before squaring, to preserve weak independent signals.
        yield c[group].mean(), y.T @ y, np.linalg.svd(y, compute_uv=False)


def test_visible_spectrum_and_held_sweeps():
    c, weights, singular = map(np.asarray, zip(*spectrum()))
    assert len(c) == 815 and min(np.diff(c)) > 3.9e-7
    rank = (singular > 1e-9).sum(axis=1)
    visible = rank > 0
    assert min(singular[singular > 1e-9]) > 2.2e-7
    assert max(singular[singular <= 1e-9]) < 1e-11
    assert min(np.diff(c[visible])) > 6.63e-6
    assert min(singular[visible, 0]) > 6.5e-5
    assert c[-1] == 1 and rank[-1] == 3
    assert (rank[visible][:-1] == 2).all()
    assert (visible.sum(), rank.sum()) == (296, 593)
    print(f"Resolved cosines {visible.sum()}, sum of real ranks {rank.sum()}")

    # Compute the raw six-by-six traces independently before centring.
    traces = {n: np.zeros((6, 6)) for n in (0, 1, 20, 100)}
    for f, z in sectors():
        for n, trace in traces.items():
            trace += z @ (abs(np.linalg.matrix_power(f, n)) ** 2) @ z.T
    for n, trace in traces.items():
        g = (9 * trace / 729 - 1) / 8
        direct = V @ (g + g.T) @ V.T / 2
        factors = np.cos(n * np.arccos(c[visible]))
        forecast = np.einsum("k,kij->ij", factors, weights[visible])
        np.testing.assert_allclose(forecast, direct, atol=1e-12, rtol=0)
