"""Audit the entire passage graph and a nonzero amplitude with integer arithmetic."""

from itertools import product

import numpy as np
from scipy.linalg import expm
from scipy.sparse import csr_matrix

from model.candidate_laws.reciprocal_seam import electric
from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import weak_corridor as c


def test_cuts_and_prices():
    # Build the relay chain directly from the ordered enrolled ports.
    ends = [(c.t.R, i) for i in range(12)]+[(c.p.T, i) for i in range(12)]
    ends += [(owner, i) for owner, slots in c.BEARINGS for i in slots]
    ends += [(1553752998, 10), (1553752968, 1)]
    for i, j in c.EDGES:
        if ends[i][0] == ends[j][0]:
            assert tuple(sorted((ends[i][1], ends[j][1]))) in c.CELL
        else:
            assert (i, j) in c.LINKS
    assert len(set(c.EDGES)) == 72
    for m, (i, j) in enumerate(c.LINKS):
        assert (ends[i][0], ends[j][0]) == c.CUTS[m]
        for x, y in product((0, 4, 5, 6), repeat=2):
            # The signed cut is linear in the negatives at the three
            # occupied negative slots. Check both signs and zero current.
            before = np.array([[4, i, 10, 11]])
            after = np.array([[4, j, 10, 11]])
            change = (c.shift(after)-c.shift(before))*(int(x in (5, 6))-int(y in (5, 6)))
            assert np.array_equal(change[0], np.eye(6)[m]*electric.swap_term(x, y).flux)
    np.testing.assert_allclose(28*c.preset(), [-69, -78, -12, -9, -99, -93], atol=1e-13, rtol=0)


def test_nonzero_amplitude_in_the_complete_graph():
    # Reduction modulo 1009 of 168 H, sending sqrt(10) to 162.
    # No spectral propagation, time grid or precision threshold.
    prime = 1009
    assert (162**2-10) % prime == 0
    b = c.book(False)
    assert len(b.words) == 628320
    a, r = c.ports.numerator()
    x = c.shift(b.words)//3
    bias = (x*(42*x+np.array([-69, -78, -12, -9, -99, -93]))).sum(axis=1)
    np.testing.assert_allclose(b.energy*168, bias, atol=1e-12, rtol=0)
    h = b.kinetic
    assert not (h@np.ones(len(b.words))).any()
    h.data = (h.data*168).astype(np.int64)
    h.setdiag(h.diagonal()+bias)
    assert np.abs(h.data).max() < 2500 and np.diff(h.indptr).max() <= 25
    for word, residue in [((4, 2, 10), 481), ((1, 3, 8), 682)]:
        j = c.w.WORDS.index(word)
        column = (162*a[:, j]+r[:, j]) % prime
        v, goal = np.zeros((2, len(b.words)), np.int64)
        v[b.positions(0)] = column[:, None]
        goal[b.positions(1)] = column[:, None]
        for _ in range(45):
            v = (h@v) % prime
        assert (v@goal) % prime == residue


def test_recursion_and_statistical_control():
    h = np.array([[1., -.5, -.5], [-.5, 1., -.5], [-.5, -.5, 1.]])
    e = np.array([-.75, .125, 1.])
    b = c.Release(None, None, None, None, e, csr_matrix(h))
    x = np.array([1., 0., 0.])
    for priced in (False, True):
        for row, t in zip(c.propagate(b, x, priced), c.WAITS, strict=True):
            target = expm(-1j*t*(h+priced*np.diag(e)-12*np.eye(3)))@x
            np.testing.assert_allclose(row, target, atol=1e-12, rtol=0)
    rng = np.random.default_rng(42)
    for value in (0., 1e-10, 2.358e-8, .001):
        obs = c.statistics(rng, value)
        assert sum(obs["counts"]) == 2**73
        assert obs["interval"][0] <= value <= obs["interval"][1]
