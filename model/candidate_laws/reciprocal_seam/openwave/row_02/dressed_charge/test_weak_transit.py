"""Check the charge moves, applied force, velocity calibration and reference tomography."""

from math import factorial
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
from scipy.linalg import eigvalsh, expm
from scipy.sparse import csr_matrix

from model.candidate_laws.reciprocal_seam.electric import swap_term
from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import weak_transit as w


def test_face_work_and_response_on_the_complete_opening():
    g = w.c.p.g
    _, pairs, d, _, lift = g.graph()
    q = g.opening(False)+d*g.write(w.c.t.ROUTE)
    kick = g.write(w.c.PATH)
    initial = (lift*q[:-1, :]+lift*(q+d*kick)[:-1, :]-kick)/2
    # Carry exactly one D around the six peers, restoring every label.
    loop = 0*kick
    for i, j in zip(w.CIRCUIT, w.CIRCUIT[1:]):
        term = swap_term(6, 0)
        assert (term.left, term.right) == (0, 6)
        loop[pairs.index(tuple(sorted((i, j))))] += (1 if i < j else -1)*term.flux
    assert not any(d*loop) and loop.dot(loop) == 54
    assert 4*initial.dot(loop) == 54

    b = w.u.book()
    rows = w.selection(b)
    assert b.words[rows].tolist() == [[7, 6, i, 34] for i in [26, 27, 29, 30]]
    q, potential, swaps, _ = w.apparatus(b)
    np.testing.assert_array_equal(q[rows], [0, 1, 1, 2])
    np.testing.assert_array_equal(potential[rows], -.5*(1+q[rows]))
    # Compare every changed cut with the total linkage. The diagonal price
    # drops out of i[H,Q]. The four selected rows form a reducing subspace
    # for the current even though H itself takes them outside.
    h = b.kinetic[rows].toarray()
    for gain in [1., .5]:
        m = h.copy()
        for perm in swaps:
            m[np.arange(4), perm[rows]] += (1-gain)/2
        j = 1j*m*(q[None, :]-q[rows, None])
        assert np.count_nonzero(j) == 4
        np.testing.assert_array_equal(j[:, rows], gain*w.CURRENT/2)
        acc = 1j*j*(potential[rows, None]-potential[None, :])
        np.testing.assert_array_equal(acc[:, rows]/w.FORCE, gain*w.PARITY/2)
    assert .36**(w.ORDER+1)/factorial(w.ORDER+1) < 1e-16


def test_short_delay_with_leakage_and_signed_pointer():
    # A two-link graph with a shared extra slot into which the L can move.
    q = np.array([0, 1, 1, 2, 1])
    swaps = [np.array([1, 0, 2, 3, 4]), np.array([0, 1, 3, 2, 4])]
    edges = swaps+[np.array([0, 4, 2, 3, 1]), np.array([0, 1, 4, 3, 2])]
    eye = np.eye(5)
    k = sum((eye-eye[p])/2 for p in edges)
    v = np.array([.5, .2, .4, .9, .8])
    b = SimpleNamespace(kinetic=csr_matrix(k), energy=v)
    app = q, -q/2, swaps, [(np.array([i]), np.array([i+1])) for i in (0, 2)]
    x = np.arange(8).reshape(4, 2)+1j
    x /= np.linalg.norm(x)
    rng = np.random.default_rng(42)
    with patch.object(w, "selection", return_value=np.arange(4)):
        for gain in (1., .5):
            readings = []
            for s in (-1, 1):
                h = k+np.diag(v-s*q/2-12)+(gain-1)*sum((eye-eye[p])/2 for p in swaps)
                j = 1j*(h@np.diag(q)-np.diag(q)@h)
                bank = []
                for i, (state, current, position) in enumerate(w.delay(b, app, x, gain, s)):
                    z = expm(-1j*i*w.STEP*h)@np.vstack([x, np.zeros(2)])
                    np.testing.assert_allclose(state, z[:4], atol=1e-14)
                    assert abs(np.vdot(z, j@z)-gain*current) < 1e-13
                    assert abs(np.vdot(z, np.diag(q)@z)-position) < 1e-13
                    bank.append(dict(counts=w.tally(rng, 1., 2*w.ETA*current)))
                readings.append(bank)
            result, radius = w.slope(readings)
            assert abs(result-np.vdot(x, w.PARITY@x).real/2) <= radius
    a, b = [w.meter(i) for i in (-1, 1)]
    np.testing.assert_allclose(a@a+b@b, np.eye(4), atol=1e-14)
    np.testing.assert_allclose(b@b-a@a, w.ETA*w.CURRENT, atol=1e-14)


def test_tomography_with_an_independent_nonorthogonal_input():
    x = np.array([[3, 1j], [3j+2, 1], [1, 3], [0, 2-1j]], complex)
    x /= np.linalg.norm(x)
    g = x.conj().T@x
    k = x.conj().T@w.PARITY@x/2
    rng = np.random.default_rng(40)
    row = w.tomography(rng, x, 1/100)
    assert row["resolved"]
    for value, (a, b) in zip(eigvalsh(k, g), row["eigenvalues"], strict=True):
        assert a < value < b
    for r, lo, hi in w.unequal(rng, x, 1/100)["bounds"]:
        h = np.kron(np.diag([r, 1]), w.u.PAULI[0])/(2*(1+r))
        assert lo < np.linalg.eigvalsh(x.conj().T@h@x)[0] < hi
    # Marking either side destroys the corresponding coherent response.
    x[1::2] = 0
    x /= np.linalg.norm(x)
    assert not w.tomography(rng, x, 1/100)["resolved"]
