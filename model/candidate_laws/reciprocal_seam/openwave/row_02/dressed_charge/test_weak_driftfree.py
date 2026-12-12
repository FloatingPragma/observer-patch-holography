"""Cross-check exact passive witnesses, two charge readings and the energy reader."""

from itertools import product
from math import comb, pi, sqrt
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
from scipy.linalg import expm
from scipy.sparse import coo_matrix, csr_matrix

from . import weak_driftfree as f


def test_all_certificates_and_mixed_lower_order_controls():
    assert [f.certificate(g)["order"] for g in (1, .5)] == [12, 16]


def test_independent_integer_walks_from_the_complete_graph():
    # Build the ordinary global release. A walk returning in 16 steps cannot
    # reach distance 9. Use the same ball for *both* gains, with its diagonal.
    b = f.u.book()
    rows = f.t.selection(b)
    np.testing.assert_array_equal(b.words[rows], f.WORDS)
    keep = rows
    for _ in range(8):
        keep = np.unique(b.kinetic[keep].indices)
    assert len(keep) == 39898
    local = np.searchsorted(keep, rows)
    # Downstream counts from the owner layout, without the flux-shift routine.
    side = np.zeros(37, int)
    side[12:24] = side[30:33] = side[34] = side[36] = 2
    side[27:30] = 1
    q = side[b.words[keep, 1:]].sum(axis=1)-2
    np.testing.assert_array_equal(q[local], [0, 1, 1, 2])
    h = (168*b.kinetic[keep][:, keep]).astype(np.int64)
    e = 168*(b.energy[keep]-5)
    np.testing.assert_allclose(e, e.round(), rtol=0, atol=1e-12)
    h.setdiag(h.diagonal()+e.round().astype(np.int64))
    prime = 1009
    for gain in (1, .5):
        if gain == .5:
            for a, d in ((26, 27), (29, 30)):
                perm = np.arange(37)
                perm[a], perm[d] = d, a
                other = b.index[tuple(perm[b.words[keep]].T)]
                diag = h.diagonal()
                diag[keep != other] -= 42
                h.setdiag(diag)
                i = np.flatnonzero((keep != other) & np.isin(other, keep))
                j = np.searchsorted(keep, other[i])
                h += coo_matrix((np.full(len(i), 42), (i, j)), shape=h.shape)
        energy, charge = f.moments(gain)
        first = h[local, :].toarray()/168
        inside = first[:, local]
        leak = first@first.T-inside@inside
        target = 2.75*np.eye(4)
        target[1, 2] = target[2, 1] = .25
        np.testing.assert_allclose(leak, target, atol=1e-13, rtol=0)
        velocity = 1j*first*(q-q[local, None])
        assert np.count_nonzero(velocity) == 4
        np.testing.assert_array_equal(velocity[:, local], gain*f.t.CURRENT/2)
        nxt = 1j*(first@velocity.T.conj()-velocity@first.T)
        np.testing.assert_allclose(nxt, f.acceleration(gain), atol=1e-14, rtol=0)

        x = np.zeros((len(keep), 4), np.int64)
        x[local] = np.eye(4)
        powers = [x]
        for m in energy[1:]:
            x = h@x % prime
            np.testing.assert_array_equal(x[local], np.asarray(m % prime, int))
            powers.append(x)
        for k, m in enumerate(charge, 1):
            value = sum((-1)**(k+r)*comb(2*k, r) *
                        (powers[r].T@(q[:, None]*powers[2*k-r])) for r in range(2*k+1))
            np.testing.assert_array_equal(value % prime, np.asarray(m % prime, int))


def test_optimal_two_spin_stop_and_equal_energy_control():
    for g, scalar in product((1, .5), (False, True)):
        k = 1/sqrt(4+(11/(28*g))**2)
        p = 5/11 if scalar else .5-11*k/(56*g)
        q = p if scalar else 1-p
        y = np.array([[sqrt(p), 0], [sqrt(1-p), 0], [0, sqrt(q)], [0, sqrt(1-q)]])
        np.testing.assert_allclose(y.T@f.t.CURRENT@y, 0, atol=1e-15)
        np.testing.assert_allclose(y.T@f.t.PARITY@y/2, sqrt(p*(1-p))*np.eye(2), atol=1e-15)
        a = y.T@f.acceleration(g)@y
        if scalar:
            h, second = f.moments(g)[0][1:3]
            mean = y.T@np.asarray(h, float)@y/168
            np.testing.assert_allclose(mean, np.eye(2)*mean[0, 0], atol=1e-14)
            assert abs((y.T@np.asarray(second, float)@y)[0, 1]/168**2-sqrt(30)/44) < 1e-14
            assert np.linalg.eigvalsh(a)[0] < 0 < np.linalg.eigvalsh(a)[1]
        else:
            np.testing.assert_allclose(a, g*k*np.eye(2)/56, atol=1e-15, rtol=0)


def test_archived_energy_and_drift_intervals():
    records = f.archive()["calibration"]
    p, _ = f.w.support(records)
    for phi, g, expected in [(pi/6, 1, .05198644), (pi/4, 1, .01374986),
                             (pi/6, .5, .01654776), (pi/4, .5, .00961227)]:
        v = f.w.align(p, phi)[0]
        a, radius = f.pooled(records, v, f.acceleration(g))
        assert abs(a-expected) < radius < 4e-7
        # The two-spin trace can be small while the signs on reference
        # selections are opposite.
        y = v@np.linalg.eigh(p)[1][:, 2:]
        low, high = np.linalg.eigvalsh(y.conj().T@f.acceleration(g)@y)
        assert low < 0 < high


def test_clock_sign_calibration_on_a_dense_control_and_missing_phase():
    rng = np.random.default_rng(42)
    a = rng.standard_normal((13, 13))
    h = (a+a.T)/2
    b = SimpleNamespace(kinetic=csr_matrix(h), words=np.vstack((f.WORDS, np.zeros((9, 4)))),
                        energy=np.full(len(h), 12.))
    with patch.object(f.t, "selection", return_value=np.arange(4)):
        rows = f.overlaps(b, None, 1)
    reference = np.array([expm(-1j*t*h)[:4, :4] for t in f.WAITS])
    np.testing.assert_allclose(rows[::2]+1j*rows[1::2], reference, rtol=0, atol=2e-13)
    cal = [[f.t.tally(rng, .001, z@a@z) for z in f.TESTS] for a in rows]
    coeff, error = f.energy_reader(cal)
    measured = np.einsum("i,ijk->jk", coeff, rows)
    assert np.linalg.norm(measured-f.t.PARITY/2, 2) < error < 1e-4
    records = f.archive()
    x = f.TESTS[4]
    bank = dict(standards=cal, clock=records["sixth"]["unit"]["clock"],
                energy=[f.t.tally(rng, .001, x@a@x) for a in rows],
                current=[f.t.tally(rng, .001, 2*f.t.ETA*.05*i*f.t.STEP) for i in range(6)],
                charge=[f.t.tally(rng, .001, a/3) for a in (0., .00001)])
    observed = f.read(records["calibration"], pi/6, 1, bank)
    # Fit the whole real density table as a signed combination of standards.
    # Only the positive sums for 01 and 23 have nonzero parity.
    def signs(counts):
        z = np.asarray(counts)
        assert (z.sum(axis=-1) == f.t.TRIALS).all()
        return (z[..., 2]-z[..., 1])/(z[..., 1]+z[..., 2])

    weights, _, rank, _ = np.linalg.lstsq(signs(cal), signs(bank["energy"]), rcond=None)
    assert rank == 10
    lo, hi = observed["energy_response"]
    assert lo < (weights[4]+weights[9])/2 < hi
    for key, target in (("current_slope", .05), ("displacement", .00001),
                        ("energy_response", .5), ("inertia", 2)):
        assert observed[key][0] < target < observed[key][1]
    # A missing interference arm gives no information.
    neutral = [0, f.t.TRIALS//2, f.t.TRIALS//2]
    assert f.energy_reader([[neutral]*10 for _ in rows])[1] >= .5
