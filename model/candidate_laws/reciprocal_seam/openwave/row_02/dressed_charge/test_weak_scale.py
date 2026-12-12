"""Audit the work-speed inversion and spin transport without endpoint memory."""

from math import cos, sin, sqrt

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import weak_scale as f


def test_endpoint_inventory_and_common_field():
    words, _ = f.u.c.space(37)
    ids = f.select(f.u.c.Release(words, None, None, None, None, None))
    np.testing.assert_array_equal(words[ids], [[5, j, 33, 34] for j in (30, 31, 32)])
    flux = f.u.c.shift(words[ids], third=True)
    np.testing.assert_array_equal(flux, [[3, 3, 3, 0, 3, 3, 0, 0]]*3)


def test_pair_and_slot_instruments_include_every_outcome():
    for work in (False, True):
        for contrast in (0., f.CONTRAST, 1.):
            a, b = [sum(w.T@w for w in f.meter(work, s, contrast)) for s in (-1, 1)]
            expected = f.t.H-np.eye(3) if work else np.diag(f.t.X)
            np.testing.assert_allclose(a+b, np.eye(3), atol=1e-14)
            np.testing.assert_allclose(b-a, contrast*expected, atol=1e-14)


def model():
    rng = np.random.default_rng(26)
    _, spin = f.u.frame()
    x = (rng.normal(size=(3, 2))+1j*rng.normal(size=(3, 2)))/7
    b = (rng.normal(size=(4, 3))+1j*rng.normal(size=(4, 3)))/10
    return x, b, spin


def test_an_actually_read_slot_cannot_carry_the_violation():
    x, b, spin = model()
    for work in (False, True):
        for q in (0., .2, -.7):
            banks = list(f.joint(x, b, spin, q, .04, 1., work, marked=True))
            assert abs(sum(v[0] for v in banks)-np.linalg.norm(x)**2) < 1e-15
            for n, p, matrix in banks:
                assert 0 < p <= n
                assert abs(np.array([1, 1, 1, -1])@matrix@[1, -1, -1, 1]) <= 2+1e-14
                np.testing.assert_allclose(matrix.sum(axis=1), 1.)


def test_every_sign_and_failed_attempt_is_present():
    x, b, spin = model()
    for work in (True, False):
        r = f.sample(np.random.default_rng(9), x, b, spin, .2, .07, 1., work)
        assert r["missed"]+sum(k["failed"]+k["arrivals"] for k in r["signs"]) == f.STARTS
        for sign in r["signs"]:
            assert np.sum(sign["counts"]) == sign["arrivals"]
        # Independent propagation by diagonalizing the two measured exchanges.
        e, q = np.linalg.eigh(f.t.H)
        y = q@np.diag(np.exp(-1j*e*.07))@q.T@np.diag(np.exp(.2j*f.t.X))@x
        op = f.t.H-np.eye(3) if work else np.diag(f.t.X)
        value = np.vdot(y, op@y).real/np.linalg.norm(y)**2
        assert r["reading"][0] < value < r["reading"][1]


def test_inertia_without_a_phase_or_momentum_in_the_inverse():
    _, b, spin = model()
    x = np.outer([1., 2., 1.], [1., 1j])/sqrt(24)
    row = f.report(x, b, spin)
    for name, gain in (("unit", 1.), ("half", .5)):
        for phase, key in ((f.KICK, "pilot"), (f.CHECK, "held")):
            data = row[name][key]
            for label, exact in (("speed", 2*gain*sin(phase)/3),
                                 ("work", 2*gain*(1-cos(phase))/3),
                                 ("inertia", 1.5/gain)):
                lo, hi = data[label]
                assert lo < exact < hi
                if key == "held" and label != "inertia":
                    low, high = row[name]["forecast"][label]
                    assert low < exact < high
    # A localized preparation has no nearest coherence and gives no slope.
    x[1:] = 0.
    dark = f.report(x, b, spin)
    assert dark["unit"]["pilot"]["inertia"] is None


def test_response_has_nonpositive_determinant_and_reference_bins_close():
    rng = np.random.default_rng(433)
    x, _, _ = model()
    adj = (np.eye(3, k=1)+np.eye(3, k=-1))/2
    for _ in range(25):
        a = rng.normal(size=(3, 2))+1j*rng.normal(size=(3, 2))
        response = a.conj().T@adj@a
        minor = np.linalg.det([a[1], a[0]+a[2]])
        assert abs(4*np.linalg.det(response)+abs(minor)**2) < 1e-12
    tilt = .4
    rows = f.steer(rng, x, tilt)
    assert abs(sum(z["chance"] for z in rows)-np.linalg.norm(x)**2) < 1e-15
    axis, = f.m.axes(((7, 2, 3),), f.u.PAULI)
    _, vectors = np.linalg.eigh(axis)
    for row, vector in zip(rows, vectors.T, strict=True):
        v = (x@vector.conj())*np.exp(1j*tilt*f.t.X)
        exact = np.vdot(v, adj@v).real/np.linalg.norm(v)**2
        for key in ("speed", "work"):
            assert row[key][0] < exact < row[key][1]
