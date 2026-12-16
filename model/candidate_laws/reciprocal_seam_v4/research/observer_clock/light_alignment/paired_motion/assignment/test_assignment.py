"""Check occupation means without using the observed charged price as a parameter."""

from itertools import permutations

import networkx as nx
import numpy as np
import pytest
from scipy.sparse import csr_matrix

from . import circuits, experiment, pulse, records, turns


def test_independent_hub_matrices():
    # A three-terminal star, one physical contact per spoke.
    star = nx.star_graph(3)
    for tips in permutations((1, 2, 3)):
        for on in (True, False):
            p = records.replay(star, tips, pulse.THREE, memory=on)
            np.testing.assert_allclose(p, [0., int(on), int(not on)], atol=1e-14)
            marked = records.replay(star, tips, pulse.THREE, memory=on, marked=True)
            np.testing.assert_allclose(marked, [0., .5, .5], atol=1e-14)


def test_four_physical_routes():
    # Compare independent two-state memory matrices and discrete electric records
    # with the reduced occupation prediction. Reverse both address conventions.
    net = nx.cycle_graph(8)
    for tips in ((0, 2, 4, 6), (6, 4, 2, 0)):
        for radius in (0, 1, 3):
            c = 1-1/(2*radius+1)
            for on in (True, False):
                single = records.replay(net, tips, pulse.ONE, radius, on)
                pair = records.replay(net, tips, pulse.FOUR, radius, on)
                assert pulse.contrast(pulse.ONE, single) == pytest.approx(c)
                assert pulse.contrast(pulse.FOUR, pair) == pytest.approx((1 if on else -1)*c/2)
                marked = records.replay(net, tips, pulse.FOUR, radius, on, marked=True)
                assert abs(pulse.contrast(pulse.FOUR, marked)) < 1e-14
            unresolved = records.replay(net, tips, pulse.FOUR, radius, prepared=False)
            assert abs(pulse.contrast(pulse.FOUR, unresolved)) < 1e-14
    with pytest.raises(ValueError):
        records.replay(net, tips, pulse.FOUR, -1)


def test_occupancy_and_mixed_arms():
    pulse.compare()
    rng = np.random.default_rng(108)
    for protocol, gain in ((pulse.FOUR, .5), (pulse.THREE, 1.)):
        for sign in (-1, 1):
            for _ in range(4):
                states = rng.normal(size=(2, 2))+1j*rng.normal(size=(2, 2))
                a, b = states/np.linalg.norm(states, axis=1)[:, None]
                expected = -sign*gain*abs(np.vdot(a, b))**2
                assert turns.tagged(a, b, protocol, sign) == pytest.approx(expected)


def test_two_charge_hold():
    # Compare the centered Green form with explicit sums of electric flows.
    fields = np.array([[0, 1], [1, 2], [1, 0], [3, 0]], float)
    rows = np.array([[0, 1, 2, 3], [3, 1, 2, 0]])
    for protocol in (pulse.THREE, pulse.FOUR):
        moves = pulse.outcomes(protocol)
        expected = [[np.sum((fields[r[i]]+fields[r[j]]-2*fields.mean(axis=0))**2)
                     for i, j in moves] for r in rows]
        for offset in (0, np.array([3, -7])):
            f = fields+offset
            prices = pulse.price(f @ f.T, rows, protocol)
            np.testing.assert_allclose(prices, expected)
            # A common electric bill leaves every final probability unchanged.
            p = pulse.evolve(protocol, -1, hold=prices)
            q = pulse.evolve(protocol, -1, hold=prices+5)
            np.testing.assert_allclose(p, q, atol=1e-13)


def test_refusals_and_echo():
    rows = np.array([[0, 1, 2, 3], [0, 1, 2, 4]])
    chosen = circuits.orders(rows)
    assert len(chosen) == 12
    assert tuple(chosen[0]) == (0, 1, 2, 3)
    v = np.ones(2)/np.sqrt(2)
    lap = csr_matrix([[1, -1], [-1, 1]])
    same = turns.echo(lap, np.array([[1., 1.], [2., 2.]]), v)
    assert same["bias"] == pytest.approx(1.)
    assert same["difference"] < 1e-13


def test_tracking_bound():
    # Vary both relative and global phases and the two independent gate axes.
    rng = np.random.default_rng(108)
    for _ in range(80):
        u, v = [np.linalg.qr(rng.normal(size=(2, 2))+1j*rng.normal(size=(2, 2)))[0]
                for _ in range(2)]
        miss = abs(u[0, 0])**2
        w = u @ u
        p = np.linalg.norm(w @ v-v @ w, ord=2)**2/4
        if miss <= .5:
            assert p <= 4*miss*(1-miss)+1e-13
    for t in (0., .3, np.pi/4, 1.3, np.pi/2):
        u = np.cos(t)*np.eye(2)+1j*np.sin(t)*np.array([[0, 1], [1, 0]])
        v = np.diag([1, -1])
        m = abs(u[0, 0])**2
        p = np.linalg.norm(u @ u @ v-v @ u @ u, ord=2)**2/4
        assert p == pytest.approx(4*m*(1-m))


def test_signed_triples():
    # Independent trace calculation, separate from the position-only readout.
    a = np.array([1, 1j])/np.sqrt(2)
    b = np.array([0., 1.])
    for sign in (1, -1):
        c = a*np.array([1., np.exp(1j*sign*np.pi/3)])
        triple = np.vdot(a, b)*np.vdot(b, c)*np.vdot(c, a)
        signals = turns.orientation(a, sign)
        assert signals["oriented"] == pytest.approx(4*triple.imag)
        assert signals["oriented"] == pytest.approx(sign*np.sqrt(3)/2)
        np.testing.assert_allclose(signals["ordinary"], [.25, .25, .375], atol=1e-13)
        assert abs(turns.orientation(b, sign)["oriented"]) < 1e-13


def test_complete_registration():
    result = experiment.experiment()
    assert result["stars"]["count"] == 933
    np.testing.assert_allclose(result["stars"]["volume"], np.sqrt(3)/2, rtol=0, atol=1e-8)
    c = result["circuits"]
    assert c["circuits"] == 16292 and c["winding"] == {6: 32584}
    assert (c["cycles"], c["free"], c["sites"]) == (5085, 11496, 8184)
    assert c["triangles"] == 9781
    for i, row in enumerate(result["field"]):
        sign = (-1)**i
        np.testing.assert_allclose(row, [sign, 0., 8/9, sign*4/9], atol=1e-14)
    arms = result["arms"]
    assert .0028 < arms["native"]["across"] < .0029
    assert max(arms["sharp"]["dark"]) < 1e-13
    assert arms["balanced"]["miss"] == pytest.approx(.5)
    assert min(arms["balanced"]["dark"]) > 1-1e-13
    for row in result["homes"].values():
        assert .16417 < row["column"]["price"] < .16418
        assert row["echo"]["mismatch"] < 1e-13
        assert .0200 < row["four"]["admitted"] < .0201
        assert .0214 < row["three"]["admitted"] < .0215
        for count in ("three", "four"):
            for coupled, bypass in row[count]["hold"].values():
                assert coupled["mean"] > .32 and bypass["mean"] < -.32
                for item in (coupled, bypass):
                    assert item["low"] < 0 < item["high"]
                    assert sum(item["counts"]) == pytest.approx(1.)
