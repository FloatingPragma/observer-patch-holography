"""Check the charged-spin basis, exact rank and single-contact detector."""

from math import comb, factorial, sqrt

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import expm_multiply

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import (
    orbital_current, weak_species as s,
)

f, w = s.f, s.f.w


def test_charged_probe_bins_and_the_stationary_singlet():
    slow, fast = orbital_current.frames()
    for pole in f.POLES:
        # Contract the original 660 charged words through the signed current.
        a = np.array(w.WORDS)
        idx = np.empty((12,)*3, int)
        idx[tuple(a.T)] = idx[tuple(a[:, [0, 2, 1]].T)] = np.arange(len(a))
        charged, blanks = [], []
        for k in s.BINS:
            blank, x = s.charts(pole, k)
            charged.append(x[tuple(a.T)])
            np.testing.assert_allclose(blank, -blank.T)
            np.testing.assert_allclose(blank[f.turn(pole)][:, f.turn(pole)], f.ROOTS[k]*blank,
                                       atol=1e-14)
            blanks.append(blank)
        q = np.column_stack(charged)
        z = np.stack(blanks, axis=-1)
        np.testing.assert_allclose(q.conj().T@q, np.eye(2), atol=1e-14)
        flat = z.reshape(-1, 2)
        np.testing.assert_allclose(flat.conj().T@flat, np.eye(2), atol=1e-14)
        angular = np.zeros((3, 2, 2), complex)
        hold = np.zeros_like(z)
        for t, (i, j) in enumerate(orbital_current.EDGES):
            p = np.arange(12)
            p[i], p[j] = j, i
            hold += (z-z[p][:, p])/2
            n = (a[:, 1:] == i).any(axis=1).astype(int)
            move = idx[tuple(p[a].T)]
            response = .5j*q.conj().T@((n-n[move])[:, None]*q[move])
            weights = np.array([slow[pole, t], fast[pole, t], slow[0, t]])
            angular += weights[:, None, None]*response
        np.testing.assert_allclose(hold, 3*z, atol=1e-14)
        g, h = [9/11*(10+7*r*sqrt(2)-2*r*sqrt(5)+7*sqrt(10))/60 for r in (1, -1)]
        np.testing.assert_allclose(angular[0], g*s.PAULI[2], atol=1e-14)
        np.testing.assert_allclose(angular[1], h*np.eye(2), atol=1e-14)
        assert abs(abs(angular[2, 1, 0])-g*2/sqrt(5)) < 1e-14


def integral_columns(pole, k):
    """Unnormalized exact projections, root of unity 10 and sqrt(10) = 16 modulo 41."""
    h, c, _ = w.chamber()
    v = (26*c-h@c)[:, 1]
    turn = f.lift(f.turn(pole))
    y = np.zeros(66, np.int64)
    for t in range(5):
        y += pow(10, -k*t, 41)*v
        v = v[turn]
    table = np.zeros((12, 12), np.int64)
    i, j = np.array(w.PAIRS).T
    table[i, j] = table[j, i] = y % 41
    u = table[pole]+table[pole, w.ob.chamber()[2]]
    return ((u[None, :]-u[:, None]) % 41,
            (2*table[None, :, :]-table[:, :, None]-table[:, None, :]) % 41)


def test_nonzero_determinant_coefficient_at_degree_five():
    assert 16**2 % 41 == 10 and pow(10, 5, 41) == 1
    x, ids, (a, b), groups = f.model()
    d = np.empty((2, 2, 5), np.int64)
    for i, k in enumerate(s.BINS):
        for j, l in enumerate(s.BINS):
            u = s.endpoints(x, integral_columns(8, k), integral_columns(10, l), np.int64)[0]
            v = s.endpoints(x, integral_columns(8, -k), integral_columns(10, -l), np.int64)[1]
            root = np.array([pow(10, r, 41) for r in range(5)])
            diag = (2*(x[:, 2:] >= 12).sum(axis=1)-3)**2
            links = 0
            for row, dst in groups:
                diag += 8*np.bincount(row, minlength=len(x))
                keep = ids[dst] >= 0
                t = dst[keep]
                entries = -8*root[(k*a[t]+l*b[t]) % 5]
                links += coo_matrix((entries, (row[keep], ids[t])), shape=(len(x), len(x))).tocsr()
            for n in range(5):
                d[i, j, n] = v@u % 41
                u = (diag*u+links@u) % 41
    assert not d[:, :, 0].any()
    det = sum(comb(5, n)*(d[0, 0, n]*d[1, 1, 5-n]-d[0, 1, n]*d[1, 0, 5-n])
              for n in range(1, 5))
    assert det % 41 == 15


def test_bridge_write_first_term_and_independent_evolution():
    assert 2*462**1501*1502/(factorial(1501)*(1502-462)) < 2e-118
    book = f.model()
    fields = 3*(book[0][:, 2:] >= 12).sum(axis=1)-4.5
    np.testing.assert_array_equal(fields-4.5, -3*(book[0][:, 2:] < 12).sum(axis=1))
    first = np.zeros((2, 2), complex)
    for i, k in enumerate(s.BINS):
        for j, l in enumerate(s.BINS):
            src, dst = s.endpoints(book[0], s.charts(8, k), s.charts(10, l))
            hold = s.generator(book, k, l, 0)
            for x, value in ((src, -1.5), (dst, 1.5)):
                np.testing.assert_allclose(fields*x, value*x)
                np.testing.assert_allclose(hold@x, (f.ENERGIES[0]+3+1/16)*x, atol=1e-14)
            h = s.generator(book, k, l, 1.)
            first[i, j] = -2*np.vdot(dst, h@src)
    np.testing.assert_allclose(first, s.parked(np.pi), atol=1e-14)
    direct = np.vdot(dst, expm_multiply(-.25j*h, src))
    assert abs(direct-np.exp(-.25j*14)*s.release(book, k, l, 1., wait=.25)) < 1e-13


def test_two_eraser_signs_and_the_full_rate_conditional_map():
    amp = s.transfer(f.model(), 1.)
    a = s.bank(np.random.default_rng(s.SEED), amp)
    assert np.sum(a["signs"])+a["refusals"]+a["preparation_misses"] == s.ATTEMPTS
    assert a["score"][0] > 2.76
    assert .0329 < a["recoverable"] <= np.linalg.svd(amp, compute_uv=False)[1]**2/2
    # Invert the transmitted matrix only on a successful branch at B.
    good = sqrt(a["recoverable"]/2)
    for sign in (-1, 1):
        m = amp.T@np.diag([1, sign])/2
        inverse = good*np.linalg.inv(m)
        assert np.linalg.norm(inverse, 2) <= 1
        np.testing.assert_allclose(inverse@m, good*np.eye(2), atol=1e-14)
    for signal, marked in ((amp, True), (s.parked(), False)):
        bank = s.bank(np.random.default_rng(42), signal, marked)
        assert bank["score"][1] < 2
        assert bank["score"][0] > -2
