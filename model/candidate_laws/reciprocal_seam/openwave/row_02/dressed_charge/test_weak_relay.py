"""Cross-check the charge flag, correlation witness and both recoil calibrations."""

from math import pi, sqrt

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import weak_relay as t


def test_single_is_selected_by_the_cuts():
    words, _ = t.c.space(37)
    keys, table = t.chart(words)
    assert table.shape == (5096, 9)
    # Independent inventory test. One of the ends holds D, the other U,L.
    side = np.array([0]*12+[1]*12+[2]*9+[0, 1, 0, 1])[words]
    expected = ((side[:, 0]+side[:, 3] == 1) &
                (side[:, 1]+side[:, 2] == 2+side[:, 0]) &
                ((side[:, 1:3] == 2).sum(axis=1) == 1))
    np.testing.assert_array_equal(np.flatnonzero(expected), np.sort(table.ravel()))
    for i, block in enumerate(table.T):
        x = words[block].copy()
        assert (x == i+24).any(axis=1).all()
        x[x == i+24] = -1
        np.testing.assert_array_equal(x, keys)


def test_partial_witness_direct_and_separable():
    rng = np.random.default_rng(42)
    a = rng.normal(size=(6, 6))+1j*rng.normal(size=(6, 6))
    v = rng.normal(size=6)+1j*rng.normal(size=6)
    v /= np.linalg.norm(v)
    # Product mixtures never produce a negative ideal reading.
    rows = np.array([np.kron(z[:3], z[3:5]) for z in a])
    rho = rows.T@rows.conj()/np.linalg.norm(rows)**2
    exact = np.vdot(v, t.partial(rho)@v)
    sums = sum(abs(np.vdot(v, np.kron(z[:3], z[3:5].conj())))**2 for z in a)
    assert abs(exact-sums/np.linalg.norm(rows)**2) < 1e-13
    bell = np.array([1., 0, 0, 0, 0, 1])/sqrt(2)
    anti = np.array([0., 1, 0, 0, -1, 0])/sqrt(2)
    result = t.witness(rng, .1, np.outer(bell, bell), anti)
    assert result["reading"][0] < -.5 < result["reading"][1]
    assert all(sum(x) == t.TRIALS for x in result["counts"])
    for _, _, w in t.PROBES:
        reading = t.witness(rng, .08, rho, w)["reading"]
        expected = np.vdot(w, t.partial(rho)@w).real/np.vdot(w, w).real
        assert reading[0] < expected < reading[1] and expected >= 0


def test_three_site_geometry_and_clock():
    for _, (a, b, d) in t.c.BEARINGS:
        assert tuple(sorted((a, b))) in t.c.CELL and tuple(sorted((b, d))) in t.c.CELL
    eye = np.eye(3)
    h = sum(eye-eye[list(p)] for p in ((1, 0, 2), (0, 2, 1)))/2
    np.testing.assert_allclose(h, t.H)
    np.testing.assert_allclose(np.linalg.eigvalsh(h), [0., .5, 1.5], atol=1e-14)
    rng = np.random.default_rng(14)
    for gain in (1., .5):
        for _ in range(6):
            a = rng.normal(size=(3, 3))+1j*rng.normal(size=(3, 3))
            rho = a@a.conj().T/np.linalg.norm(a)**2
            _, (s, err) = t.derivative(rng, .1, rho, gain)
            x = np.diag(t.X)
            assert abs(np.trace(1j*gain*(h@x-x@h)@rho)-s) < err


def test_principal_momentum_and_alternative_meter():
    # Integrate the translated spectrum and its exact derivative on [-pi,pi].
    rng = np.random.default_rng(2)
    a = np.array([1., 2., 1.])/sqrt(6)
    rho = np.kron(np.outer(a, a), np.eye(2)/2)
    p, w = np.polynomial.legendre.leggauss(60)
    p = pi*p
    b = a*np.exp(-1j*p[:, None]*t.X)
    dp = 2*((b@(1j*t.X))*b.sum(axis=1).conj()).real
    assert abs((w*p)@dp/2-1) < 1e-13
    assert abs((w*np.sin(p))@dp/2-2/3) < 1e-13
    for gain in (1., .5):
        r = t.read(rng, .1, rho, gain)
        for key, value in (("mass", 1.5/gain), ("sine_ratio", 1/gain), ("initial", 0.),
                           ("work", 2*gain/3), ("speed", 2*gain/3)):
            assert r[key][0] <= value <= r[key][1]
        assert max(r["forecast"][0], r["held"][0]) < min(r["forecast"][1], r["held"][1])
    z = t.read(rng, .1, np.diag(np.diag(rho)), 1.)
    assert z["mass"] is None and z["sine_ratio"] is None
