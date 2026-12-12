"""Audit the order interferometer as an operator, including the neutral reference."""
import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import weak_turn as t


def test_chart_actions_and_fixed_inventory():
    g, pairs = t.group()
    assert len(g) == 60 and len(pairs) == 15
    turns, fast, _ = t.instruments()
    v = t.f.states("doublet")
    assert {idx for pair in pairs for idx in pair} == set(np.flatnonzero(
        [t.f.cur.ob.character(p) == 0 for p in g]))
    for p, r in zip(g, turns, strict=True):
        np.testing.assert_allclose(t.charged_turn(v, p), v@r, rtol=0, atol=1e-13)
        for x in range(12):
            np.testing.assert_allclose(r@fast[x]@r.conj().T, fast[p[x]], rtol=0, atol=1e-13)


def test_reference_interchanges_only_the_fast_sign():
    _, fast, exchange = t.instruments()
    v, u = t.f.states("doublet"), t.f.states(-1)
    reverse = [t.f.cur.ob.WORDS.index((b, a)) for a, b in t.f.cur.ob.WORDS]
    assert np.linalg.norm(u-u[reverse]) < 1e-13
    assert np.linalg.norm(exchange-exchange.conj().T) < 1e-13
    assert np.linalg.norm(exchange@exchange-t.PAIR) < 1e-13
    assert np.linalg.matrix_rank(t.PAIR-exchange, tol=1e-10) == 4
    for x in range(12):
        s = t.f.weak.signs(x, v)
        slow = v.conj().T@(2*(s[1]+s[3])-v)
        neutral = u.conj().T@(2*t.f.cur.ob.readout(x, [1, 3], u)-u)
        for a in (np.kron(slow, t.I), np.kron(t.I, neutral)):
            assert np.linalg.norm(exchange@a@exchange-a) < 1e-13
        swap = exchange@np.kron(fast[x], t.I)@exchange
        assert np.linalg.norm(swap-np.kron(t.I, t.fast(u, x))) < 1e-13


def test_order_on_every_input_including_entangled_references():
    g, pairs = t.group()
    rot, fast, bridge = t.instruments()
    for i, j in pairs:
        a, b = rot[i], rot[j]
        assert np.linalg.norm(a@b-b@a) < 1e-13
        x, y = np.kron(a, t.I), np.kron(b, t.I)
        routed = bridge@y@bridge
        assert np.linalg.norm(x@routed+routed@x) < 1e-13
        assert np.linalg.norm(bridge@x@bridge@routed-routed@bridge@x@bridge) < 1e-13
        for axis in range(12):
            tag = fast[axis]
            z = g[i][g[j][axis]]
            adj = t.f.cur.ob.marker.geometry()[0]
            if z == t.f.cur.ob.chamber()[2][axis]:
                p = 0
            else:
                assert z != axis
                p = (1+(1-2*int(adj[axis, z]))/np.sqrt(5))/2
            plus = (a@tag@b+b@tag@a)/2
            assert np.linalg.norm(plus.conj().T@plus-p*t.I) < 1e-13
            assert abs(t.probabilities(i, j, axis)[2]-(1+p)/2) < 1e-13


def test_counters_keep_the_control_outcomes():
    records = t.run()["counts"]
    assert len(records) == 180
    counts = np.array([b["accepted"] for b in records])
    rates = np.array([b["bright"] for b in records])/counts
    assert np.min(counts) > 8_900_000
    assert np.all(rates[:, 0] == 1) and np.all(rates[:, 4] == 1)
    assert np.all(rates[:, 3] == 0)
    assert sum(rates[:, 1] == 0) == 60
    assert np.max(abs(rates[:, 2]-(1+rates[:, 1])/2)) < .0013
