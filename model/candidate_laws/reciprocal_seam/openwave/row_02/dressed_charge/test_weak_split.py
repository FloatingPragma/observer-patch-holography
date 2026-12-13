"""Audit fixed-load excitation including residual field records and the charged currents."""

from itertools import combinations
from math import exp, sqrt

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import weak_split as t
from model.candidate_laws.reciprocal_seam import electric


def test_loading_and_same_local_totals():
    # Project each initial uniform word onto its actual first-service slots.
    u = np.zeros(132)
    v = np.zeros(132)
    positions = t.m.w.ob.WORDS
    for i in range(12):
        if i != 2:
            u[positions.index((i, 2))] = 1/sqrt(12)
    for pair in combinations(range(12), 2):
        if 2 in pair:
            v[positions.index((sum(pair)-2, 2))] = 1/sqrt(66)
    probability = (u.sum()*v.sum()/132)**2/2
    assert abs(t.loading()-probability*t.g.field(t.ROUTE)["vacuum"]) < 1e-18
    h = t.m.w.ob.chamber()[0]
    assert not h.sum(axis=1).any()
    assert t.ROUTE == (t.J, t.Z, t.R)
    for owner in [t.R, t.J]:
        single = 5 if owner == t.R else 4
        charge = sum(electric.CHARGE_THIRDS[i] for i in (6, single))
        assert charge == (-6 if owner == t.R else -3)
        for charged in (False, True):
            rows = t.local(owner, charged)
            assert len(rows) == 2 and sum(x*x for _, _, x in rows) == .5
            for labels, kick, _ in rows:
                assert sum(electric.CHARGE_THIRDS[i] for i in labels) == charge
                assert labels[0] != single and labels[1:] == (single, single)
                assert kick == 3*charged


def test_exact_current_on_all_angular_components():
    pairs = t.m.w.PAIRS
    incidence = np.array([[int(i in ij) for ij in pairs] for i in range(12)])
    q = 110*np.eye(66, dtype=np.int64)-11*incidence.T@incidence+2
    _, _, z = t.m.w.chamber()
    assert np.array_equal(q@q, 110*q)
    assert np.array_equal(q@z.T@z@q, 66*(q@q))
    words = np.array(t.m.w.WORDS)
    for i in range(12):
        pair = (q*incidence[i])@q
        r = z[(words[:, 1:] == i).any(axis=1)]
        j = z[words[:, 0] == i]
        np.testing.assert_array_equal(q@r.T@r@q, 2*(q@q)+54*pair)
        np.testing.assert_array_equal(q@j.T@j@q, 4*(q@q)+9*pair)
    np.testing.assert_allclose(t.currents(t.R), 6*t.currents(t.J), atol=1e-15)
    for owner in (t.R, t.J):
        x, y = t.currents(owner)[:2]
        np.testing.assert_allclose(x@y+y@x, 0., atol=1e-16)
        np.testing.assert_allclose(x.T@x, np.eye(4)*np.linalg.norm(x)**2/4, atol=1e-16)


def test_closed_loop_with_free_field_advance():
    # E kick, n complete updates and the opposite kick. Recover oscillator
    # energy from the conserved form without using a displacement phase.
    c = np.array(t.g.graph()[3], float)
    values, u = np.linalg.eigh(c.T@c)
    omega = np.sqrt(values*(1-values/36))
    for owner in (t.R, t.J):
        k = np.array(t.g.write((owner, t.Z)), float).ravel()
        e, b = k.copy(), np.zeros(3)
        for n in range(12):
            p = u.T@b
            x = u.T@c.T@(e-k)/np.sqrt(values)
            energy = (x*x+p*p-np.sqrt(values)*x*p/3)/36
            assert np.min(energy) >= -1e-15
            assert abs(exp(-(energy/omega).sum())-t.vacuum(owner, True, n)) < 1e-14
            assert t.vacuum(owner, False, n) == 1.
            b -= c.T@e/3
            e += c@b/3


def test_fixed_end_intervals_and_independent_pair_forecast():
    data = t.run()
    k = 5-sqrt(10)/2
    assert sum(data["loading"]) == t.TRIALS
    assert data["predicted_pair"][0] < 2*k < data["predicted_pair"][1]
    direct = t.g.table(t.ROUTE, times=None)
    assert abs(direct[1][0]-2*k) < 1e-12
    for owner, row in data["measured"].items():
        for probe in ("local", "supplier"):
            scan = row[probe]
            assert scan["failures"]+scan["successes"] == t.TRIALS
            a, b = scan["first"]["price"]
            assert a < k < b and scan["first"]["floor"] > .85
        assert sum(map(sum, row["counts"]))+row["failure"] == t.TRIALS
        assert row["counts"][0][0] > 15_000_000 and row["counts"][0][1] < 50
        assert row["controls"]["half"] < 20 and row["controls"]["marked"] < 200
        for record in row["radiation"]:
            assert sum(record["counts"]) == t.TRIALS
            lo, hi = record["emitted"]
            assert lo <= 1-t.vacuum(owner, record["charged"], record["delay"]) <= hi
        a, b = row["current"]["interval"]
        assert sum(row["current"]["counts"]) == 2**73
        assert a < np.linalg.norm(t.currents(owner)[0])**2/4 < b
    r, j = (data["measured"][i]["current"]["interval"] for i in (t.R, t.J))
    assert 34 < r[0]/j[1] < 36 < r[1]/j[0] < 38
