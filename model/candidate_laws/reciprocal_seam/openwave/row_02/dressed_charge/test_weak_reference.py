"""Audit the four blank words and the signed local insertions without a factorial rule."""

from itertools import combinations
from math import cos, pi, sin, sqrt

import numpy as np
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import weak_reference as m


def test_extremal_star_outcomes_from_independent_blanks():
    # Build three ordinary chamber permutations, with no minus in any booking.
    k = np.zeros((24, 24))
    for leaf in range(1, 4):
        order = np.arange(4)
        order[0], order[leaf] = leaf, 0
        dest = [m.ORDER.index(tuple(np.array(x)[order])) for x in m.ORDER]
        k += (np.eye(24)-np.eye(24)[dest])/2
    values, states = np.linalg.eigh(k)
    assert values[1] > .49 and values[-2] < 2.51
    for odd, v in [(True, states[:, -1]), (False, states[:, 0])]:
        np.testing.assert_allclose(m.reference(odd), v[0]*v, atol=1e-14)
        np.testing.assert_allclose(v[0]**2, 1/24)
    slow = m.slow()
    np.testing.assert_allclose(slow@slow.T, np.eye(3), atol=1e-14)
    adj = m.w.ob.marker.geometry()[0]
    np.testing.assert_allclose(slow@adj, sqrt(5)*slow, atol=1e-14)
    u = m.p.reference(0)
    np.testing.assert_allclose(u@u[m.TURN], cos(2*pi/5))


def test_fields_on_every_placement_and_crossing():
    for n in (0, 1, 2):
        for occupied in combinations(range(4), n):
            fields = m.electric(n, occupied)
            for i, leaf in enumerate(m.SITES[1:], 1):
                dest = tuple(i if x == 0 else 0 if x == i else x for x in occupied)
                after = m.electric(n, dest)
                fields[leaf, m.o.A] += 3*((i in occupied)-(i in dest))
                assert after == fields
                fields = m.electric(n, occupied)
        start = tuple(range(1, n+1))
        assert m.price(n, start)-m.price(0, ()) == -n/4


def test_rotated_sources_and_lost_interference():
    # Derive a single service from the actual sharp terms, including both coins.
    terms = [t for t in m.p.repair_terms(0, 6, 3) if t.flux == 0]
    assert len(terms) == 2
    rate = sum(float(t.amplitude)**2 for t in terms)
    q = rate*(11/192)*(1+7*sqrt(2)/10)/144
    np.testing.assert_allclose(m.launch(1), q/96)
    for turns in range(5):
        a = 2*pi*turns/5
        row = sqrt(q/2)*np.array([cos(a)+sin(a), cos(a)-sin(a), 0., 0.])
        np.testing.assert_allclose(m.branch(turns), row, atol=1e-15)
        for odd, visibility in [(True, sin(a)**2), (False, cos(a)**2)]:
            prob = m.launch(2, turns, odd)
            assert abs(prob-q*q*visibility/288) < 1e-21
            np.testing.assert_allclose(m.launch(2, turns, odd, copied=True), q*q/576)
    assert m.launch(2, 0) < 1e-35


def test_stored_words_reproduce_entire_clock():
    # No projected energy or timing phase as an input to the local contractions.
    from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import weak_threshold as threshold

    words = m.w.chamber()[2]@m.tag()/sqrt(66)
    h = threshold.generator().toarray()
    for tau in (.143, .75):
        v = expm((-1j*tau)*h)@words
        for r in m.slow():
            singlet = m.p.blank(r)
            waiting = expm((-.5j*tau)*m.w.ob.chamber()[0])@singlet
            direct = (singlet@waiting)*np.vdot(v, words)*np.exp(-.25j*tau)
            np.testing.assert_allclose(direct**2, m.clock(tau, 2), atol=1e-12)
    out = m.run()
    assert sum(out["flags"]) == 2**30
    for counts in out["launches"].values():
        assert sum(counts) == m.SHOTS
    assert out["launches"]["0-odd"][1] == 0
    assert out["launches"]["0-marked"][1] > 10**8
    for n in (1, 2):
        rows = out["clock"]["rows"]
        a, b = rows[f"{n}-0"]["price"]
        lo, hi = rows[f"{n}-1"]["corrected"]
        assert a < -n/4 < b
        assert lo < n*(5+sqrt(5)-sqrt(10))/2 < hi and hi-lo < .001
