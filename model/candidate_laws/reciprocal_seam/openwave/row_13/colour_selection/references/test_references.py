"""Uncompressed Bell measurements and direct full-colour projections."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product

import numpy as np
from model.candidate_laws.reciprocal_seam.openwave.row_13.colour_selection.references import (
    study,
)


def operators():
    w = np.exp(2j * np.pi / 3)
    X = np.roll(np.eye(3), 1, axis=0)
    Z = np.diag(w ** np.arange(3))
    U = [
        np.linalg.matrix_power(X, a) @ np.linalg.matrix_power(Z, b)
        for a, b in product(range(3), repeat=2)
    ]
    # Reference kets in ordinary computational coordinates.
    b = np.array([op.T.ravel() for op in U]) / np.sqrt(3)
    np.testing.assert_allclose(b @ b.conj().T, np.eye(9), atol=1e-14)
    bell = np.kron(np.kron(b, b), b)
    # Material odd basis, sorted within each pair.
    S = np.eye(9).reshape(9, 3, 3)
    o = np.array(
        [(S[3 * j + k] - S[3 * k + j]).ravel() for j, k in combinations(range(3), 2)]
    ) / np.sqrt(2)
    odd = np.kron(np.kron(o, o), o)
    return bell.conj(), odd


def test_measure_each_matching():
    # The initial 6+6 pairs are vec(I_729)/27. The amplitude for a
    # normalized odd word on the material and a Bell bra is an ordinary
    # matrix product divided by 27. Keep every input with no feed-forward.
    bras, odd = operators()
    det = np.zeros((3,) * 6)
    for word, sign in study.source.colour_arms()[0].items():
        det[tuple(x - 1 for x in word)] = sign / np.sqrt(48)
    det = det.ravel()
    q = odd @ det
    np.testing.assert_allclose(q @ odd, det, atol=1e-14)
    r = study.run()
    for row in r["cases"]:
        pairs = row["pairs"]
        order = [i for p in pairs for i in p]
        material = (
            odd.reshape((27,) + (3,) * 6)
            .transpose([0] + [i + 1 for i in order])
            .reshape(27, 729)
        )
        amps = bras @ material.T
        probabilities = np.sum(abs(amps) ** 2, axis=1)
        assert abs(probabilities.sum() / 729 - 1 / 27) < 1e-13
        assert np.count_nonzero(probabilities > 1e-12) == row["odd_possible"]
        hits = (probabilities > 1e-12) & (
            abs(probabilities - abs(amps @ q) ** 2) < 1e-12
        )
        assert np.array_equal(np.flatnonzero(hits), [int(s, 3) for s in row["target"]])
        # Verify phases, not only norms. Omitting the conjugate fails.
        v = study.outcomes(pairs)
        own = (v[:, :, 0] + np.exp(2j * np.pi / 3) * v[:, :, 1]) / np.sqrt(216)
        np.testing.assert_allclose(own, amps[:, ::-1], atol=1e-14)
    assert Fraction(r["wrong_odd"]) + Fraction(r["failed_signs"]) == Fraction(
        r["reject"]
    )
    assert Fraction(r["success"]) == Fraction(3, 729) * Fraction(2, 135)


def test_hidden_phases():
    # In a disjoint matching compare the 27 diagonal Bell triples using
    # the full six local Fourier rotations, including all 192 alias types
    # up to the eight ways of choosing the matching.
    bras, odd = operators()
    support = np.zeros((3,) * 6, bool)
    for word in study.source.colour_arms()[0]:
        support[tuple(x - 1 for x in word)] = True
    support = support.ravel()
    mat = odd.reshape((27,) + (3,) * 6).transpose(0, 1, 3, 2, 5, 4, 6).reshape(27, 729)
    idx = [81 * i + 9 * j + k for i, j, k in product(range(3), repeat=3)]
    vectors = (bras[idx] @ mat.T) @ odd
    np.testing.assert_allclose(
        abs(vectors) ** 2, np.tile(support / (36 * 48), (27, 1)), atol=1e-14
    )
    f = np.exp(2j * np.pi * np.outer(np.arange(3), np.arange(3)) / 3) / np.sqrt(3)
    u = np.kron(f, f)
    fourier = np.kron(np.kron(u, u), u)
    checks = 36 * np.sum(abs(vectors @ fourier[:, support]) ** 2, axis=1)
    assert Counter(checks.round(10)) == {0: 18, 0.5: 6, 1: 3}
    for triple, result in zip(product(range(3), repeat=3), checks, strict=True):
        assert abs(result - {1: 1.0, 2: 0.0, 3: 0.5}[len(set(triple))]) < 1e-14
    P = odd[:, support] @ odd[:, support].T
    compressed = P @ odd @ fourier @ odd.T @ P
    np.testing.assert_allclose(
        np.linalg.svd(compressed, compute_uv=False),
        [1, 1 / np.sqrt(3)] + [0] * 25,
        atol=1e-14,
    )


def test_general_projective_bound_attained():
    # A separate, non-Bell alternative. Six symmetric maximally entangled
    # rays and three antisymmetric rejections complete one measurement.
    phi = (1 + np.sqrt(5)) / 2
    axes = np.array([np.roll([0, 1, s * phi], k) for k in range(3) for s in (-1, 1)])
    axes /= np.sqrt(1 + phi**2)
    np.testing.assert_allclose((axes @ axes.T) ** 2, 0.8 * np.eye(6) + 0.2, atol=1e-14)
    eta = (-7 + 1j * np.sqrt(15)) / 8
    good = np.array(
        [(np.eye(3) + (eta - 1) * np.outer(a, a)).ravel() / np.sqrt(3) for a in axes]
    )
    bad = np.array(
        [
            (np.eye(9)[3 * i + j] - np.eye(9)[3 * j + i]) / np.sqrt(2)
            for i, j in combinations(range(3), 2)
        ]
    )
    basis = np.vstack((good, bad))
    np.testing.assert_allclose(basis @ basis.conj().T, np.eye(9), atol=1e-14)
    all_bras = np.kron(np.kron(basis, basis), basis).conj()
    _, odd = operators()
    target = np.zeros((3,) * 6)
    for word, sign in study.source.colour_arms()[0].items():
        target[tuple(x - 1 for x in word)] = sign / np.sqrt(48)
    det = odd @ target.ravel()
    total = 0.0
    for pairs in study.PAIRS:
        mat = (
            odd.reshape((27,) + (3,) * 6)
            .transpose([0] + [1 + j for p in pairs for j in p])
            .reshape(27, 729)
        )
        amp = all_bras @ mat.T
        p = np.sum(abs(amp) ** 2, axis=1)
        hit = (p > 1e-12) & (abs(p - abs(amp @ det) ** 2) < 1e-12)
        expected = [] if set(pairs) & set(study.M) else [91 * k for k in range(6)]
        assert list(np.flatnonzero(hit)) == expected
        total += p[hit].sum() / (15 * 729)
    assert abs(total - 4 / 32805) < 1e-15
