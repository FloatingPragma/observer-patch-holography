"""Cross-response checks independent of the Green inverse and the pole count."""

import numpy as np
from scipy.sparse import csr_matrix
from sympy import Matrix, discriminant

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import weak_resolvent as r


def test_span_and_spin_independent_obstruction():
    gram, seq = r.coefficients()
    assert gram == 405
    assert not seq[:44].any() and seq[44, 0, 0] == 701
    tail = seq[44:60].reshape(16, 16)
    assert Matrix(tail).det() % 1009 == 690
    # Another obstruction to two identical spin blocks between fixed
    # mixers. Their invertible coefficient ratios have repeated roots.
    a, b = map(Matrix, seq[46:48])
    pencil = a.inv_mod(1009)*b
    assert a.det() % 1009 == 631
    coeff = pencil.charpoly().all_coeffs()
    assert [int(c % 1009) for c in coeff] == [1, 644, 112, 690, 77]
    assert discriminant(pencil.charpoly().as_expr()) % 1009 == 971


def test_fourier_kernel_and_interior_response():
    rng = np.random.default_rng(42)
    a = rng.normal(size=(16, 16))
    h = (a+a.T)/5+4*np.eye(16)
    h[:4, 4:8] = h[4:8, :4] = 0.
    eye = np.eye(16)
    terms = r.projected(csr_matrix((h-12*eye)/15), eye[:, :8], r.ORDER)
    b, tail = r.kernel(r.ENERGIES, r.WIDTH, terms)
    assert tail < 1e-12
    shifted = h.copy()
    shifted[:8, :8] += r.WIDTH*np.diag([1]*4+[-1]*4)
    for k, energy in enumerate(r.ENERGIES):
        z = energy+1j*r.WIDTH
        d = np.linalg.inv(z*eye-h)
        for actual, expected in ((b[k], d), (r.detune(b)[k], np.linalg.inv(z*eye-shifted))):
            assert np.linalg.norm(actual-1j*r.WIDTH*expected[:8, :8], ord=2) < tail+2e-14
            response = -1j*r.WIDTH*np.linalg.inv(actual)[4:, :4]
            interior = h[4:8, 8:]@np.linalg.solve(z*np.eye(8)-h[8:, 8:], h[8:, :4])
            np.testing.assert_allclose(response, interior, rtol=0, atol=1e-10)
    assert np.linalg.norm(b-r.detune(b)) > .1


def test_static_charge_twist():
    # Test the cut coordinate by counting the three negatives at owners,
    # independently of the electric prices or spectral calculation.
    c = r.c
    words, index = c.space(c.N+2)
    position = np.array([0]*12+[4]*12+[1]*3+[2]*3+[3]*3+[0, 4, 0, 4])
    q = position[words[:, 1:]].sum(axis=1)-4
    assert np.array_equal(3*q, c.shift(words, third=True)[:, :4].sum(axis=1))
    for left, right in c.LINKS+r.u.EXTRA:
        perm = np.arange(37)
        perm[left], perm[right] = right, left
        rows = index[tuple(perm[words].T)]
        change = (words[:, 1:] == left).sum(axis=1)-(words[:, 1:] == right).sum(axis=1)
        assert np.array_equal(q[rows]-q, change*(position[right]-position[left]))


def test_parked_end_swap_and_reflection():
    c = r.c
    p = np.array([8, 3, 0, 11, 5, 9, 10, 6, 2, 4, 7, 1])
    assert any(np.array_equal(p, q) for q in c.ports.group()[:60])
    swap = np.r_[12+p, np.argsort(p), np.arange(32, 23, -1), 34, 33, 36, 35]
    mirror, = [q for q in c.ports.group() if (q[0], q[8], q[2]) == (0, 2, 8)]
    local = np.arange(37)
    local[:12] = mirror
    local[33], local[35] = 35, 33
    edges = c.EDGES+r.u.EXTRA
    for perm in (swap, local):
        assert np.array_equal(perm[perm], np.arange(37))
        assert {frozenset((perm[i], perm[j])) for i, j in edges} == set(map(frozenset, edges))
    a, d = c.ports.numerator()
    idx = [c.w.WORDS.index(c.ports.move(w, mirror)) for w in c.w.WORDS]
    assert np.trace(a[idx]) == np.trace(d[idx]) == 0


def test_single_spin_independent_channel_and_unresolved_reader():
    # A degenerate spin channel through one intermediate holding. An
    # endpoint perturbation changes the raw clock and leaves one map.
    h = np.kron([[4, 0, -.5], [0, 4, -.5], [-.5, -.5, 5]], np.eye(4))
    z = r.ENERGIES+1j*r.WIDTH
    b = 1j*r.WIDTH*np.linalg.inv(z[:, None, None]*np.eye(12)-h)[:, :8, :8]
    launch = r.u.launch(r.u.frame()[1])
    out = r.observe(b, launch, 0)
    for name in ("original", "shifted", "marked"):
        row = out[name]
        assert row["resolved"]
        assert row["dimension_lower"] == int(name != "marked")
        assert all(0 <= n <= r.TRIALS for counts in row["counts"] for pair in counts for n in pair)
        if name != "marked":
            expected = np.linalg.norm(.25/(z-5))
            assert abs(row["corrected_norm"]-expected) < row["radius"]
    blind = np.full((len(z), 36, 2), r.TRIALS//2, dtype=object)
    assert not r.read(blind, launch, 0)["resolved"]
