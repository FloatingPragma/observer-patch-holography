"""Check the two exposures against integer identities and independent counters."""

from math import sqrt

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import weak_pair as p

w = p.w


def test_singlet_cost_and_exact_yields():
    a = w.ob.marker.geometry()[0]
    h, c, z = w.chamber()
    d = h-10*np.eye(66, dtype=int)
    opposite = w.ob.chamber()[2]
    identity = np.eye(12, dtype=int)
    rev = identity[opposite]
    assert np.array_equal((a+identity)@(identity+rev), np.ones_like(a))
    assert np.array_equal(a@a@(identity-rev), 5*(identity-rev))
    assert np.trace(a) == np.trace(a@rev) == 0
    for x in range(12):
        v = identity[:, np.flatnonzero(a[x])]
        t = v[:, 1:]-v[:, :1]
        b = t-t[opposite]
        assert np.array_equal(a@a@b, 5*b)
        assert not (a@b)[x].any() and not b[x].any()
        raw = np.rint(w.source(x, b)*sqrt(24)).astype(int)
        m = z.T@raw
        assert np.array_equal(raw.T@raw, 22*(b.T@b))
        assert np.array_equal(m.T@c@m, 5445*(b.T@b))
        assert np.array_equal(m.T@d@c@m, -7623*(b.T@a@b))
        u = p.reference(x)
        assert abs(u[x]) < 1e-14
        np.testing.assert_allclose(a@u, sqrt(5)*u, atol=1e-14)
        np.testing.assert_allclose(a@p.reference(x, True), -p.reference(x, True), atol=1e-14)
        for s, line in zip((-1, 1), p.lines(x)[1], strict=True):
            np.testing.assert_allclose(line@line, 11/384*(1-s*7*sqrt(2)/10), atol=1e-14)


def test_same_selected_output_on_different_blanks():
    for x in p.MOUTHS:
        a, b = [p.lines(x, excited)[1][0] for excited in (False, True)]
        np.testing.assert_allclose(a/np.linalg.norm(a), b/np.linalg.norm(b), atol=1e-13)
        state = w.chamber()[2]@a
        bins = w.signs(x, state/np.linalg.norm(state))
        np.testing.assert_allclose(np.sum(abs(bins)**2, axis=1), [0, .5, 0, 0, .5], atol=1e-13)


def test_lower_port_vector():
    for x in p.MOUTHS:
        u = p.reference(x)
        v = np.array([2*u[i]-u[j]-u[k] for i, j, k in w.WORDS])
        v /= np.linalg.norm(v)
        np.testing.assert_allclose(p.lower_control(x, 2.), (121/1920, 1.), atol=1e-13)
        np.testing.assert_allclose(w.select(v)[1], 0, atol=1e-13)


def test_matching_and_changed_readers():
    record = p.run()
    lower = (5+sqrt(5)-sqrt(10))/2
    high = lower+sqrt(10)
    other = 2-sqrt(10)/2
    costs = dict(first=lower, second=lower, both=2*lower, reverse=2*lower,
                 half=lower, mixed=lower+high, excited=2*other, other=0.)
    for key, target in costs.items():
        lo, hi = record["corrected"][key]
        assert lo < target < hi and hi-lo < .002
    for key, target in (("parked", .25), ("neutral", 2*lower)):
        lo, hi = record["data"][key]["cost"]
        assert lo < target < hi
    lo, hi = record["predicted_pair"]
    a, b = record["corrected"]["both"]
    assert lo < a < b < hi
    for edges in record["edges"].values():
        for meter, target in zip(edges, (lower, high, other), strict=True):
            lo, hi = meter["excess"]
            assert lo < target < hi
    with pytest.raises(ValueError, match="No resolved coherence"):
        p.angle(record["marked"])


def test_cost_needs_all_pointer_outcomes():
    banks = p.run()
    history = banks["data"]["both"]["counts"]
    clocks = banks["clocks"]
    with pytest.raises(ValueError, match="Short clock"):
        p.price(history, clocks[::-1])
    history[1][0][0] -= 1
    with pytest.raises(ValueError, match="Incomplete"):
        p.price(history, clocks)
    with pytest.raises(ValueError, match="Impossible"):
        p.branch(2, -3)
