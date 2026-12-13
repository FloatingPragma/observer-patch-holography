"""Exact angular transfer and an independent projection walk on the booked contacts."""

import numpy as np
from scipy.linalg import expm
from sympy import Matrix, Rational as F, eye, ones, sqrt, zeros

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import (
    weak_angular, weak_kick, weak_mobility as m,
)


def test_exact_address_contraction():
    h, c, z = m.w.chamber()
    adj = m.w.ob.marker.geometry()[0]
    opposite = m.w.ob.chamber()[2]
    near = np.flatnonzero(adj[0])
    anti = opposite[near]
    # u = (v0 + v1/sqrt(5))/2. Form the two unnormalized integer contractions.
    v0 = np.eye(12, dtype=int)[0]-np.eye(12, dtype=int)[opposite[0]]
    v1 = adj@v0
    assert np.array_equal(adj@v1, 5*v0)

    def column(v):
        b = np.zeros((660, 12), dtype=int)
        for t, (i, j, k) in enumerate(m.w.WORDS):
            b[t, j], b[t, k] = v[k]-v[i], v[j]-v[i]
        return z.T@b

    l, r = column(v0), column(v1)

    def form(matrix):
        even = Matrix(l.T@matrix@l)+Matrix(r.T@matrix@r)/5
        odd = Matrix(l.T@matrix@r+r.T@matrix@l)
        return even+odd/sqrt(5)

    gram = (form(c)+form(10*c-h@c)/sqrt(10))/(4*48*66*60)
    # Check all twelve rows against the two exact Fourier projectors.
    b = 2*Matrix(adj[np.ix_(near, near)])+eye(5)-ones(5)
    nonconstant = eye(5)-ones(5)/5
    slow, fast = [(nonconstant+s*b/sqrt(5))/2 for s in (1, -1)]
    for v in (slow, fast):
        assert (v*v-v).applyfunc(lambda x: x.expand()) == zeros(5) and v.trace() == 2
    p = F(11, 384)*(1+7*sqrt(2)/10)
    lift = np.zeros((12, 5), dtype=int)
    lift[near] = lift[anti] = np.eye(5, dtype=int)
    target = Matrix(lift)@((8*slow+2*fast)*p/5)@Matrix(lift).T
    assert (target-gram).applyfunc(lambda x: x.expand()) == zeros(12)
    correction = (slow/2+2*fast).applyfunc(lambda x: x.expand())
    g = (ones(12)+Matrix(lift)@correction@Matrix(lift).T)/144
    assert all(v >= 0 for v in g)
    np.testing.assert_allclose(np.array(g, float), m.weights(1.), rtol=0, atol=1e-16)
    # The matched contraction on four orthonormal columns is p/45 times identity.
    assert (gram*g*gram-(p/45)*gram).applyfunc(lambda x: x.expand()) == zeros(12)


def test_full_inventory_and_both_physical_mouths():
    assert m.opening() == 1
    assert (m.o.A, 0, m.o.H, 3) in m.pair.passage.GATES
    assert (m.o.A, 8, m.o.B, 10) in m.pair.passage.GATES
    assert (m.o.H, 10, m.SOURCE, 8) in m.pair.H_SUPPORT
    ref = weak_kick.uniform_fill(m.w.ob.WORDS, 5)
    out = weak_angular.inventory()
    maps, r, c = m.columns()
    u = m.reference()
    blank = np.repeat(m.pair.blank(u), 252)/np.sqrt(252)
    h, proj, z = m.w.chamber()
    basis = np.linalg.eigh((proj+(10*proj-h@proj)/np.sqrt(10))/60)[1][:, -4:]
    full = np.repeat(z@basis, 126, axis=0)/np.sqrt(66*126)
    key = 4**np.arange(12, dtype=np.int64)
    keys = out@key
    order = keys.argsort()
    for x in range(12):
        mask = ref[:, x] == 0
        target = ref[mask]@key+2*key[x]
        dest = order[np.searchsorted(keys[order], target)]
        assert np.array_equal(keys[dest], target)
        for directions in maps.values():
            np.testing.assert_allclose(full[dest].T@blank[mask], directions[:, x], atol=1e-13)
        for label in range(4):
            q = full[out[:, x] == label]
            np.testing.assert_allclose(q.T@q, c[x, label], atol=1e-13)
            assert abs(np.sum(blank[ref[:, x] == label]**2)-r[x, label]) < 1e-13
    assert abs(m.launch()[1]-2*m.P/5) < 1e-14


def test_repeated_measurement_and_every_angular_input():
    path = np.eye(3, k=1)+np.eye(3, k=-1)
    for gain in (0., .5, 1.):
        actual = m.compression(gain)
        target = 49*np.eye(3)/145+gain*m.J*path
        np.testing.assert_allclose(actual, np.kron(target, np.eye(4)), atol=1e-14, rtol=0)
        # A full involution with the same accepted block. Propagate first,
        # project after every interval, and compare with the long-power decoder.
        vals, vecs = np.linalg.eigh(target)
        s = (vecs*np.sqrt(1-vals**2))@vecs.T
        op = np.block([[target, s], [s, -target]])
        np.testing.assert_allclose(op@op, np.eye(6), atol=1e-14)
        step = expm(-.5j*.125*(np.eye(6)-op))
        expected = np.linalg.matrix_power(step[:3, :3], 8)
        np.testing.assert_allclose(m.advance(actual, 1., 8), np.kron(expected, np.eye(4)), atol=1e-14)
    direct = m.advance(m.compression(), m.DURATION, 1)
    assert np.linalg.norm(direct[8:, :4]) < 1e-12
    final = m.advance(m.compression(), m.DURATION, m.N)
    block = final[8:, :4]
    np.testing.assert_allclose(block, block[0, 0]*np.eye(4), atol=1e-10)
    assert abs(block[0, 0])**2 > .99935
    ideal = expm(-.5j*m.DURATION*(np.eye(12)-m.compression()))
    assert np.linalg.norm(final-ideal, 2) <= m.DURATION**2/(8*m.N)


def test_clocks_positions_and_refusals():
    report = m.run()
    cal = report["calibration"]
    assert cal["duration"][0] < m.DURATION < cal["duration"][1]
    assert cal["mobility"][0] < m.J/np.sqrt(2) < cal["mobility"][1]
    assert cal["endpoint_floor"] > .997
    banks = report["banks"]

    def bound(label, pos, sign):
        b = banks[label]
        return b["counts"][pos]/b["prepared"]+sign*b["radius"]

    for b in banks.values():
        assert sum(b["counts"]) == b["prepared"] < m.TRIALS
        assert b["counts"][-1] > 0
    assert bound("transfer", 2, -1) > cal["endpoint_floor"]
    assert bound("uniform", 0, -1) > .999
    assert bound("one_flag", 2, 1) < .00001
    assert bound("unbalanced", 2, 1) < .02
    assert bound("half", 1, -1) > .49
    assert bound("-1", 0, -1) > .9996 and bound("1", 2, -1) > .9996
    assert abs(bound("0", 0, 1)-bound("0", 2, 1)) < .00002
