"""Cross-check all oriented crossings, the phase inversion and the held-out currents."""

import numpy as np
from scipy.linalg import expm
from scipy.sparse import csr_matrix

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import weak_response as r


def test_independent_derivatives_and_blind_charge():
    rng = np.random.default_rng(42)
    # Four coherent pairs with the four different signatures.
    pairs = [(np.array([2*i]), np.array([2*i+1])) for i in range(4)]
    v = rng.normal(size=(8, 2))+1j*rng.normal(size=(8, 2))
    v /= np.linalg.norm(v)
    odd, current = r.bills(v, pairs)
    z, k, forecast = r.response(odd)
    np.testing.assert_allclose(z, (v[::2].conj()*v[1::2]).sum(axis=1), atol=1e-14)
    np.testing.assert_allclose(forecast, current, atol=1e-14)
    # Differentiate the full matrix on a simultaneous two-axis twist.
    a = np.zeros((8, 2))
    a[1::2] = r.STEPS
    h = np.kron(np.eye(4), np.array([[.5, -.5], [-.5, .5]]))
    d = a[:, None]-a[None, :]
    u = v*np.exp(1j*a@r.HOLD)[:, None]
    for i in range(2):
        j = -1j*h*d[:, :, i]
        assert abs(np.vdot(u, j@u)-current[i]) < 1e-14
        for l in range(2):
            assert abs(np.vdot(v, (-1j*j*d[:, :, l])@v)-k[i, l]) < 1e-14
    row = r.observe(rng, odd, current)
    for x, y, expected in zip(row["forecast"], row["observed"], current, strict=True):
        assert x[0] < expected < x[1] and y[0] < expected < y[1]
    # One rigid excess gives no difference. Adding a coherent neutral
    # crossing can change the difference without changing the charge slope.
    v = np.zeros((8, 2))
    v[4:6, 0] = .5
    v[0, 1] = 1/np.sqrt(2)
    _, k, _ = r.response(r.bills(v, pairs)[0])
    np.testing.assert_allclose(k, .25, atol=1e-14)
    v[0, 1] = 0.
    v[2:4, 1] = .5
    _, k, _ = r.response(r.bills(v, pairs)[0])
    np.testing.assert_allclose(k, [[.25, .25], [.25, .5]], atol=1e-14)


def test_all_moving_entries():
    b = r.u.book()
    x = r.coordinates(b.words)
    np.testing.assert_array_equal(x[:, 0], r.c.shift(b.words, third=True)[:, :4].sum(axis=1)//3)
    assert (x[b.positions(0)] == 0).all() and (x[b.positions(1)] == 4).all()
    tags, pairs = r.boundary(b)
    assert (len(tags), sum(len(i) for i, _ in pairs)) == (504280, 326060)
    # Count all entries of the actual generator for each double commutator.
    # The Frobenius sum captures off-diagonal entries in both directions.
    for i in range(2):
        op = b.kinetic.copy()
        op.data *= np.repeat(x[:, i], np.diff(op.indptr))-x[op.indices, i]
        expected = sum(len(lo)*d[i]**2/2 for (lo, _), d in zip(pairs, r.STEPS, strict=True))
        assert op.data@op.data == expected
    for (lo, hi), d in zip(pairs, r.STEPS, strict=True):
        i, j = tags[lo], tags[hi]
        assert np.all(x[j]-x[i] == d)
        assert np.all(np.asarray(b.kinetic[i, j]) == -.5)


def test_cropped_propagation(monkeypatch):
    # Analytic-size matrix for which the retained rows are not invariant.
    rng = np.random.default_rng(33)
    h = rng.normal(size=(12, 12))
    h = (h+h.T)/4+12*np.eye(12)
    e = np.linspace(-1., 1., 12)
    basis = np.eye(1, 4)
    b = r.c.Release(np.arange(12), None, None, None, e, csr_matrix(h))
    monkeypatch.setattr(b, "positions", lambda _: np.arange(12)[None, :])
    tags = np.array([0, 2, 9])
    for priced in (False, True):
        for t, out in zip(r.WAITS, r.propagate(b, basis, tags, priced), strict=True):
            z = expm(-1j*t*(h+priced*np.diag(e)-12*np.eye(12)))
            np.testing.assert_allclose(out[:, 0], z[tags].sum(axis=1)/np.sqrt(12), atol=1e-12)
