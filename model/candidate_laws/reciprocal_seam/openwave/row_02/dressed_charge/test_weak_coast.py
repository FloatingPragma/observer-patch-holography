"""Audit the measured chamber words and keep actual seam readings during the flight."""

from collections import defaultdict
from cmath import exp
from fractions import Fraction
from math import cos, pi, sin, sqrt

import numpy as np
from scipy.integrate import quad

from model.candidate_laws.reciprocal_seam.electric import ElectricField, swap_term
from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import weak_coast as c


def test_receipt_and_signed_transfers():
    edges = c.contacts()
    assert len(set(map(frozenset, edges))) == 13
    for charged in (True, False):
        # Stage each of the twelve corresponding pairs in turn. Start at the
        # actual receiver, follow full circuits either way and read both ends.
        tag = [0]*12
        for i, x in zip(c.TRIPLE, (4, 5, 5) if charged else (5, 4, 4), strict=True):
            tag[i] = x
        for direction in (-1, 1):
            meter = ElectricField(edges, c.opening(charged))
            for n in range(0, 29*direction, direction):
                a, b = c.RING[n % 6], c.RING[(n+direction) % 6]
                blank = [6*int(i == n % 12) for i in range(12)]
                for x, y in zip(tag, blank, strict=True):
                    read = meter.read(a, b)
                    out = swap_term(x, y, read)
                    assert out.flux == -swap_term(y, x, -read).flux
                    meter.apply_term(a, b, out)
                end = n+direction
                report = {e: meter.read(*e) for e in edges}
                assert report == c.opening(charged, end if charged else end % 6)
                assert meter.enclosed((b,)) == (-6 if charged else -3)
                total = sum(report[e]+Fraction(3, 2) for e in c.CYCLE)/3
                assert total == (end if charged else 0)
                cost = sum(report[e]**2-Fraction(9, 4) for e in c.CYCLE)/36
                assert cost == (c.price(end) if charged else 0)


def test_projection_and_source():
    h, odd, z = c.w.chamber()
    at = c.w.WORDS.index(c.TRIPLE)
    incident = odd@z[at]
    column = z@(incident+(10*incident-h@incident)/sqrt(10))/3960
    p = column[at]
    assert abs(p-column@column) < 1e-14
    assert abs(c.preparation(True)-p*p*3/(8*8*12*66)) < 1e-20
    assert c.preparation(False) == c.preparation(True)
    rows = {word: i for i, word in enumerate(c.w.WORDS)}
    action = np.zeros(660)
    for i, j in c.w.ob.marker.frame_turns.CELL_SEAMS:
        perm = list(range(12))
        perm[i], perm[j] = j, i
        moved = [rows[perm[a], *sorted((perm[b], perm[d]))] for a, b, d in rows]
        action += (column-column[moved])/2
    np.testing.assert_allclose(action, (5-sqrt(10)/2)*column, atol=1e-15)


def test_winding_and_impulse():
    responses = []
    for q in (*c.PILOTS, c.HOLD):
        direction = -int(np.sign(q))
        v = c.packet(q, True)
        for i in range(2, 5):
            # Fixed sweeps of three full transpositions advance the packet.
            j, fields = i, c.opening(True, i)
            for s in range(6):
                centre = 3+direction*s
                for d in (1, 0, -1):
                    a = (centre+direction*d) % 6
                    b = (a+direction) % 6
                    if j == a:
                        edge = c.CYCLE[a if direction == 1 else b]
                        fields[edge] += 3*direction
                        j = b
                    else:
                        assert j != b
            assert j == i and fields == c.opening(True, i+6*direction)
            cost = sum(fields[e]**2 for e in c.CYCLE)/36-Fraction(3, 8)
            assert cost == (i if direction == 1 else 6-i)/2
        np.testing.assert_allclose(v/v[0], c.packet(q, False, True)/c.packet(q, False, True)[0])
        assert np.array_equal(c.packet(q, False), c.packet(0, False))
        # Direct integral of the unwrapped translation spectrum.
        def moment(p):
            return p*abs(sum(x*exp(-1j*i*p) for i, x in enumerate(v)))**2/(2*pi)
        assert abs(quad(moment, -pi, pi)[0]-4*sin(q)/3+sin(2*q)/6) < 1e-12
        v[1] *= -1
        responses.append([quad(moment, -pi, pi)[0]]*2)
    np.testing.assert_allclose(c.slope(responses[:4]), -5/3, atol=1e-13)


def direct(launch, charged, wait, first, gain, counter):
    """Propagate all nonzero paths by site and six sharp twice-fluxes."""
    def transfer(key, direction):
        j, e, turn = key
        k = (j+direction) % 6
        e = list(e)
        e[j if direction == 1 else k] += 6*direction*charged
        return k, tuple(e), turn+counter*((j+direction)//6)

    def parity(v, order, angle):
        step = defaultdict(complex)
        for key, x in v.items():
            step[key] += cos(angle/2)*x
            step[transfer(key, 1 if key[0] % 2 == order else -1)] += 1j*sin(angle/2)*x
        return step

    def phase(v):
        return {key: x*exp(-1j*sum(e*e for e in key[1])/(144*2*c.STEPS))
                for key, x in v.items()}

    key = 0, (-3,)*6, 0
    v = {}
    for i in range(1, 5):
        key = transfer(key, 1)
        if i >= 2:
            v[key] = launch[i-2]
    for _ in range(wait*c.STEPS):
        v = phase(v)
        for order, scale in ((first, .5), (1-first, 1.), (first, .5)):
            v = parity(v, order, scale*gain/c.STEPS)
        v = phase(v)
    corr = sum(x.conjugate()*v.get(transfer(key, 1), 0.) for key, x in v.items())
    prob = defaultdict(float)
    for (j, e, turn), x in v.items():
        prob[j, e, turn] += abs(x)**2
    return prob, corr


def test_independent_signed_histories_and_odd_meter():
    for charged, counter, gain, delay in (
            (True, False, 1., 2), (True, False, .5, 2), (False, False, 1., 2),
            (False, True, 1., 2), (True, False, 1., 8)):
        p, corr = defaultdict(float), 0j
        launch = np.array([exp(-.5j), 2., exp(.5j)])/sqrt(6)
        for first in (0, 1):
            events, z = direct(launch, charged, delay, first, gain, counter)
            for k, x in events.items():
                p[k] += x/2
            corr += z/2
        n, prob, j, odd = c.records(.5, charged, delay, gain, not charged, counter)
        assert abs(corr.imag-j) < 1e-12 and abs(1-corr.real-2*odd) < 1e-12
        for r, x in zip(n, prob, strict=True):
            e = c.opening(charged, int(r) if charged else int(r % 6))
            key = r % 6, tuple(2*e[edge] for edge in c.CYCLE), counter*(r//6)
            assert abs(p.pop(key, 0.)-x) < 1e-12
        assert not p


def test_seeded_intervals_and_controls():
    data = c.run()
    assert data["field_prices"] == ["33/8", "39/8", "33/8"]
    for name in ("charged", "matched", "neutral", "half"):
        row = data[name]
        gain = .5 if name == "half" else 1.
        driven = name != "neutral"
        for interval, expected in ((row["gain"], gain), (row["impulse_slope"], int(driven)),
                                   (row["curvature"], 2*gain*driven/3)):
            assert interval[0] <= expected <= interval[1]
        if driven:
            lo, hi = row["delays"][0]["inertia"]
            assert lo < 1.5/gain < hi
        if name in ("charged", "half"):
            flight = row["flight"]
            lo, hi = flight["inertia"]
            assert 0 < lo < 1.5/gain < hi and hi-lo < .08
            assert all(sum(b["counts"])+b["failures"] == c.STARTS for b in flight["banks"])
        for t, delay in row["delays"].items():
            end = delay["end"]
            assert sum(end["counts"])+end["failures"] == c.STARTS
            a, b = delay["held_odd"], delay["forecast"]
            assert max(a[0], b[0]) <= min(a[1], b[1])
            if not driven:
                assert "inertia" not in delay and a[0] < 0 < a[1]
            elif t < 8:
                assert delay["velocity_slope"][0] > 0
    charged = data["charged"]["delays"]
    assert charged[8]["velocity_slope"][1] < 0
    assert charged[0]["inertia"][1] < charged[2]["inertia"][0]
    assert charged[2]["end"]["displacement"][0] > .63
    assert data["half"]["delays"][2]["end"]["displacement"][1] < .33
    assert data["matched"]["delays"][2]["end"]["home"][0] > .096
    assert data["neutral_with_counter"]["interval"][1] < .060
    assert charged[2]["end"]["home"][0] > .060
