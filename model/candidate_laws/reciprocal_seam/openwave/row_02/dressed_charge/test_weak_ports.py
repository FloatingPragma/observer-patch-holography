"""Local stabilizers, the entire angular line and charged exits on the declared ports."""

import numpy as np
from model.candidate_laws.reciprocal_seam import electric
from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import weak_ports as t


def lift(rot):
    return [t.w.PAIRS.index(tuple(sorted((rot[i], rot[j])))) for i, j in t.w.PAIRS]


def test_exact_projector_and_every_port_stabilizer():
    h, a, _ = t.w.chamber()
    b = 10*a-h@a
    # Lower projector (a+b/sqrt(10))/60. The total ranks do not
    # depend on an eigensolver or a tolerance on small eigenvalues.
    assert np.array_equal(a@a, 30*a)
    assert np.array_equal(b@b, 300*a)
    assert np.array_equal(a@b, 30*b)
    assert np.trace(a) == 240 and np.trace(b) == 0
    adj = t.w.ob.marker.geometry()[0]
    assert len(set(map(tuple, t.group()))) == 120
    for m in t.group():
        assert np.array_equal(adj, adj[m][:, m])
    mirrors = []
    for _, _, both, third in t.ENDS:
        for ports, order, rank in ((both[:1], 10, 0), (both[1:], 10, 0),
                                   (both, 2, 2), ((*both, third), 1, 4)):
            maps = t.fix(ports)
            assert len(maps) == order
            for sign, target in [(a, rank), (b, 0)]:
                acc = np.zeros_like(sign)
                for m in maps:
                    j = lift(m)
                    assert np.array_equal(sign[j][:, j], sign)
                    acc += sign[j]
                assert np.trace(acc) == target*60*order
                if not rank:
                    assert not acc.any()
            if order == 2:
                r, = [m for m in maps if any(m != np.arange(12))]
                assert np.array_equal(r[r], np.arange(12))
                mirrors.append(r)
    u = mirrors[0][mirrors[1]]
    total = np.zeros_like(a)
    for k in range(5):
        total += a
        a = a[lift(u)]
        if k < 4:
            assert not np.array_equal(a, t.w.chamber()[1])
    assert np.array_equal(a, t.w.chamber()[1])
    assert not total.any()


def test_all_angular_inputs_and_reorientation():
    # Project in all 660 material words. This also diagnoses treating the
    # 120 lifts of the proper group as 120 distinct slot permutations.
    basis = t.t.delivery.f.star.basis()
    projections = []
    for _, _, ports, _ in t.ENDS:
        mirror, = [m for m in t.fix(ports) if any(m != np.arange(12))]
        perm = [t.w.WORDS.index(t.move(w, mirror)) for w in t.w.WORDS]
        projections.append(basis.T@(basis+basis[perm])/2)
    a, b = projections
    np.testing.assert_allclose(np.linalg.eigvalsh(a+b), 1+np.cos(np.arange(4, 0, -1)*np.pi/5),
                               atol=1e-13, rtol=0)
    column = basis[t.w.WORDS.index(t.p.g.TRIPLE)]
    first = column@column
    for m in t.group()[:60]:
        word = t.move(t.p.g.TRIPLE, m)
        v = basis[t.w.WORDS.index(word)]
        assert abs(v@v-first) < 1e-14
        assert abs(v@a@v*(v@b@v)/first**2-float(t.ceiling(word))) < 1e-13
    best, total = t.search()
    assert total == 60 and best == [(0, 2, 11), (1, 3, 8)]
    assert t.move(t.p.g.TRIPLE, t.TURN) in best
    assert .78927 < float(t.ceiling(best[0])) < .78928


def test_observer_flags_and_outgoing_charge():
    data = t.run()
    starts = t.p.STARTS*t.p.source(True)[1]
    a, b = data["tests"]
    assert a["upper"] < .00735 and .78927 < b["upper"] < .78930
    for test in (a, b):
        word = test["word"]
        v = t.t.delivery.f.star.basis()
        state = v@v[t.w.WORDS.index(word)]
        state /= np.linalg.norm(state)
        for (_, owner, ports, _), row in zip(t.ENDS, test["readings"], strict=True):
            assert row["owner"] == owner
            lo, hi = row["aligned"]["interval"]
            assert lo < float(t.fraction(word, ports)) < hi
            assert row["one"]["counts"][2] == row["three"]["counts"][1] == 0
            for bank in [row["aligned"], row["one"], row["three"], *row["currents"].values()]:
                assert sum(bank["counts"]) == starts
            for port, read in row["currents"].items():
                prob = 0.
                for (i, j, k), amp in zip(t.w.WORDS, state, strict=True):
                    x = {i: 4, j: 5, k: 5}.get(port, 0)
                    term = electric.swap_term(x, 0)
                    assert term.flux == -electric.CHARGE_THIRDS[term.right]
                    if term.flux == 3:
                        prob += amp**2
                lo, hi = read["interval"]
                assert 0 < lo < prob < hi
