"""Cross-check the colour reduction, displaced source and finite-time estimates."""

from itertools import permutations

import numpy as np
import pytest
from scipy import sparse
from scipy.sparse.linalg import expm_multiply
from scipy.stats import binom

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import arrival, screening


def test_common_field_and_colour_reader():
    parity, writes = arrival.colour_loader()
    assert len(writes) == 5 and not any(any(row) for row in writes[1:4])
    assert sorted(x for x in writes[0] if x) == [-1, 4]
    np.testing.assert_array_equal(np.array(writes[0]), -np.array(writes[-1]))
    words = sorted(parity)
    for sign in (-1, 1):
        coeff = np.array([parity[w] if sign == -1 else 1 for w in words])/6
        np.testing.assert_allclose(coeff @ coeff, 1/6)
        for i in (0, 1, 2):
            swap = []
            for word in words:
                perm = list(word)
                perm[i], perm[i-1] = perm[i-1], perm[i]
                swap.append(words.index(tuple(perm)))
            np.testing.assert_array_equal(coeff[swap], sign*coeff)
            assert all(i != j for i, j in enumerate(swap))


@pytest.mark.parametrize("sign", (-1, 1))
def test_compression_from_every_labelled_word(sign):
    words = sorted(set(permutations(screening.START)))
    vectors = np.zeros((len(words), 60), dtype=int)
    indices = []
    for i, word in enumerate(words):
        colours = [x for x in word if x in (1, 2, 3)]
        inversions = sum(a > b for k, a in enumerate(colours) for b in colours[k+1:])
        simple = tuple(1 if x in (2, 3) else x for x in word)
        vectors[i, arrival.WORDS.index(simple)] = sign**inversions
        indices.append([words.index(screening.swap(word, k)[0]) for k in range(5)])
    np.testing.assert_array_equal(vectors.T @ vectors, 6*np.eye(60))
    expected = 5*vectors - vectors[indices].sum(axis=1)
    np.testing.assert_array_equal(expected, vectors @ (2*arrival.swaps(sign)).toarray())


def test_longitudinal_energy_after_removing_the_displacement():
    bench = arrival.device(-1)
    _, gradient, _ = screening.loop_phase.level1_chart().matrices()
    sites = screening.enrolled(1)[2]
    charges = np.array(screening.CHARGE_THIRDS)[arrival.WORDS]
    field = charges @ np.linalg.pinv(gradient.T)[:, sites].T
    stiffness = np.linalg.inv(bench.frequencies)[:3, :3]
    correction = ((bench.coupling @ stiffness)*bench.coupling).sum(axis=1)
    np.testing.assert_allclose(bench.diagonal - correction, (field**2).sum(axis=1)/36, atol=1e-13)
    for k in (arrival.START, arrival.FINISH):
        np.testing.assert_allclose(bench.coupling[k], 0, atol=1e-13)
        np.testing.assert_allclose(bench.diagonal[k], 1/12)


def test_one_more_grade_and_independent_sparse_evolution():
    bench = arrival.device(-1)
    grade = 4
    projected, residual = arrival.fock(grade, bench.frequencies)
    bigger, _ = arrival.fock(grade+1, bench.frequencies)
    size = projected[0].shape[0]
    for small, outside, large in zip(projected, residual, bigger, strict=True):
        np.testing.assert_array_equal(small.toarray(), large[:size, :size].toarray())
        block = large[size:, :size].toarray()
        np.testing.assert_array_equal(block[:, :-outside.shape[1]], 0)
        np.testing.assert_array_equal(block[:, -outside.shape[1]:], outside.toarray())
    h = sparse.kron(projected[0], sparse.eye(60))
    h += sparse.kron(sparse.eye(size), bench.exchange + sparse.diags(bench.diagonal))
    for k, term in enumerate(projected[1:]):
        h += sparse.kron(term, sparse.diags(bench.coupling[:, k]))
    x = np.zeros(h.shape[0])
    x[arrival.START] = 1
    endpoint = expm_multiply(-6j*h.tocsr(), x)
    amplitude, tail, panels = arrival.evolve(
        bench, (projected, residual), grade, 1, arrival.START, arrival.FINISH
    )
    np.testing.assert_allclose(amplitude, abs(endpoint[arrival.FINISH]), atol=1e-12, rtol=0)
    assert tail < 1e-30
    assert min(panels) > 0


@pytest.mark.parametrize("sign, gain, low, high", (
    (-1, 1, 1.43e-5, 2.32e-5), (-1, 0.5, 7.06e-8, 1.78e-7),
    (1, 1, 0.0357, 0.0367), (1, 0.5, 0.00117, 0.00120),
))
def test_arrival_and_count_power(sign, gain, low, high):
    lo, hi = arrival.arrival(sign, gain)
    assert low < lo < hi < high
    n, threshold, noise = (1_500_000, 5, 1e-7) if sign == -1 else (1_000, 10, 1e-4)
    if gain == 1:
        assert binom.cdf(threshold - 1, n, low - noise) < 1e-4
    else:
        assert binom.sf(threshold - 1, n, high + noise) < 1e-4


def test_unresolved_instrument():
    with pytest.raises(ValueError, match="parity"):
        arrival.swaps(0)
    with pytest.raises(ValueError, match="grade"):
        arrival.arrival(-1, grade=2)
