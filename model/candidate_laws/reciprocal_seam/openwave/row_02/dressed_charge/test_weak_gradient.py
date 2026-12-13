"""Audit three static deposits, radiation, strict writes and unresolved price sums."""

from itertools import combinations, product
from math import pi, sqrt

import numpy as np
from scipy.linalg import expm
import sympy as sp

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import weak_gradient as t


def test_three_strict_orders_and_angular_support():
    # Receiving end first. A uniformly placed D must be at 4 and
    # the donor's two doubles exactly at 2,10.
    assert sum(set(x) == {2, 10} for x in combinations(range(12), 2)) == 1
    assert t.launch() == 1/6336
    cols = [t.m.repair_terms(i, j) for i, j in [(6, 0), (0, 6), (0, 6)]]
    histories = [terms for terms in product(*cols)
                 if [a.left for a in terms] == [4, 5, 5] and
                 [a.right for a in terms] == [5, 4, 4]]
    assert len(histories) == 8
    for terms in histories:
        assert sum(a.flux for a in terms) == -3
        assert np.prod([float(a.amplitude)**2 for a in terms]) == 1/64
    h, odd, quartet = t.s.chamber()
    word = np.zeros(660, dtype=int)
    word[t.m.w.WORDS.index(t.TRIPLE)] = 1
    v = (30*odd).astype(int)@word
    z = 3*v-(3*quartet).astype(int)@v
    col = z.astype(object)
    for c in t.t.polynomial(t.t.THREE)[1:]:
        col = (2*h).astype(np.int64)@col+int(c)*z.astype(object)
    assert not col.any()
    d, sign, lift = t.m.w.chamber()
    w = lift.T@word
    assert w@sign@w == 36
    assert w@(d-10*np.eye(66, dtype=int))@sign@w == -82
    x, p, _, _ = t.spectrum()
    for i, sigma in [(0, -1), (4, 1)]:
        assert abs(p[i]-(36-sigma*82/sqrt(10))/3960) < 1e-14
    assert abs(p.sum()-z@z/8100) < 1e-14
    assert len(x) == 14


def test_gradients_by_removing_the_three_circulations():
    sites, _, d, c, _ = t.graph()
    # Independent integer starting gradient on the ordered 15 links.
    start = sp.Matrix([-27, -57, -72, 24, 48, 75, 93, -87, 3, -3, 3, 111, -9, 57, 93])/28
    assert d*start == t.opening(False) and c.T*start == sp.zeros(3, 1)
    assert list(d*start) == [-3, 0, 6, -3, 3, 0, 0, 0, 6, 0, 0, -3, -6]
    assert len(sites) == 13
    for route, radiation, shift in zip(t.ROUTES, [13, 5, 3], [3, -1, 5], strict=True):
        change = t.write(route)
        v = (c.T*c).inv()*c.T*change
        static = start+change-c*v
        assert c.T*static == sp.zeros(3, 1) and d*(static-change) == d*start
        assert static.dot(static)/36 == start.dot(start)/36 == sp.Rational(33, 16)
        f = t.field(route)
        assert f["initial"] == f["final"] == sp.Rational(33, 16)
        assert f["radiation"] == sp.Rational(radiation, 28)
        changed = t.field(route, True)
        assert changed["final"]-changed["initial"] == sp.Rational(shift, 84)
        # Diagonalize face space directly. Use truncated displacement operators.
        lam, u = np.linalg.eigh(np.array(c.T*c, float))
        kick = u.T@np.array(c.T*change, float).ravel()/np.sqrt(lam)
        spacing = np.sqrt(lam*(1-lam/36))
        alpha = kick/np.sqrt(36*spacing)
        raise_op = np.diag(np.sqrt(np.arange(1, 20)), -1)
        p0, energy = 1., 0.
        for value, omega in zip(alpha, spacing, strict=True):
            prob = abs(expm(value*(raise_op-raise_op.T))[:, 0])**2
            p0 *= prob[0]
            energy += omega*(np.arange(len(prob))@prob)
        assert abs(p0-f["vacuum"]) < 1e-14
        assert abs(energy-float(f["radiation"])) < 1e-14
    assert t.parity() == [(105, 2), (69, 2), (141, 2), (117, 2)]


def test_exact_common_pairs_and_changed_support():
    # Independently identify each total by summing conjugate roots.
    exact, gap = t.isolate(0)
    assert .000971 < gap < .000972
    ten = {(i, j) for i, j in [(4, 14), (5, 13), (7, 12), (8, 11), (9, 9)]
           for i, j in [(i, j), (j, i)]}
    matches = {(0, 0, 5, 5), (4, 4, 13, 13)}
    matches.update((i, j, a, b) for i, j in [(0, 4), (4, 0)] for a, b in ten)
    matches.update((i, j, a, b) for i, j in [(1, 6), (6, 1)] for a, b in [(9, 12), (12, 9)])
    assert {(*divmod(i, 14), *divmod(j, 16)) for i, j in zip(*exact.nonzero())} == matches
    for route in t.ROUTES:
        for shift in [False, True]:
            p, x, y, gap = t.table(route, shift)
            ideal = t.table(route, shift, times=None)[0]
            assert gap > .000073
            assert np.count_nonzero(ideal) == (0 if shift else 24)
            # Direct sum of positive histories includes the small near-wrap region.
            g = t.field(route, shift)
            detuning = x[:, None]-y+float(g["final"]-g["initial"])
            assert np.max(abs(detuning)) < 18.8
            bound = (3*pi/(min(gap, 6*pi-18.8)*t.TIMES))**2
            raw = t.table(route, shift, times=1)[0].sum()
            assert 0 < (p-ideal).sum() < raw*bound


def test_seven_records_by_characteristic_functions():
    # Propagate each local angular column and each neutral input separately.
    h, odd, quartet = t.s.chamber()
    v = odd[:, t.m.w.WORDS.index(t.TRIPLE)]
    v = v-quartet@v
    from scipy.sparse.linalg import expm_multiply
    u = expm_multiply(-1j*h/3, v, start=0, stop=6, num=7)
    d = t.m.w.chamber()[0]/2
    for route in t.ROUTES:
        g = t.field(route, True)
        rate = 0.
        for n in range(7):
            neutral = np.trace(expm(1j*n*d/3))/66**2
            z = (np.vdot(v, u[n])*neutral)**2
            z *= np.exp(-1j*n*float(g["final"]-g["initial"])/3)
            rate += (7-n)*(1 if n == 0 else 2)*z.real/49
        expected = t.launch()*g["vacuum"]*rate
        assert abs(t.table(route, True, 7)[0].sum()-expected) < 2e-24


def test_blind_joint_clock_and_supply():
    data = t.run()
    for label in ["products", "supply"]:
        line = data[label]
        assert line["n"]+line["failure"] == t.TRIALS
        a, b = line["price"]
        assert a < 10-sqrt(10) < b and b < 6.85
        assert line["floor"] > .11
    for record in data["routes"]:
        hits = np.array(record["joint"])
        assert int(hits.sum())+record["failure"] == t.TRIALS
        assert sum(record["field"]) == t.TRIALS
        assert hits[0, 0] > 7_000_000 and hits[0, 1]+hits[1, 0] < 100
        assert record["shifted"] < 100 and record["marked"] < 6000
    for energy in [[0., 10., 10-sqrt(10)], [11., 10+sqrt(10)]]:
        centre = data["products"]["centre"]
        direct = [t.s.kernel(e*t.s.N/(8*pi))[centre-6:centre+7].sum() for e in energy]
        np.testing.assert_allclose(t.response(np.array(energy), centre), direct, atol=1e-14)
