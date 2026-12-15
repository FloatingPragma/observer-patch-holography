"""Audit the charge and two neutral readings in a different, fixed three-upper basis."""

import json
from itertools import combinations
from pathlib import Path

import numpy as np
import pytest
from scipy.linalg import expm

from ....runner import check
from . import companion as m

DATA = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())
PULSES = json.loads(Path(m.push.__file__).with_suffix(".json").read_bytes())
# Ordered neutral places after removing the lower, with the reference upper at home.
BITS = [sum(1 << x for x in t) for t in combinations(range(7), 3)]


def swaps():
    """A lower hop keeps the order of the seven other seats."""
    for j in range(7):
        order = np.arange(280).reshape(8, 35)
        for i in range(8):
            if i in (j, j+1):
                order[i] = (2*j+1-i)*35+np.arange(35)
            else:
                k = j-int(i < j)
                for r, u in enumerate(BITS):
                    if (u >> k) & 3 in (1, 2):
                        order[i, r] = 35*i+BITS.index(u ^ (3 << k))
        yield order.ravel()


def direct(row, alternating):
    """Use a uniform three-upper background or the alternating three-pair state."""
    f = row["field"]
    d = (2*f+3)/72
    g = np.pi/4
    ops = list(swaps())
    cost = np.diag(np.tile(np.repeat([-d, d], 35), 4))
    a, b = [cost+g*sum(np.eye(280)-np.eye(280)[s] for s in ops[p::2]) for p in (0, 1)]
    half = expm(-1j*a)
    sweep = expm(-1j*b) @ half
    cell = np.array([[-d, -g], [-g, d]])
    line = np.linalg.eigh(cell)[1][:, 0]
    reader = np.eye(2)[row["lower_start"]]
    for delay in row["waits"]:
        reader = np.exp(1j*delay*np.array([d, -d]))*(expm(-1j*cell) @ reader)
    local = np.zeros((8, 35))
    for j in range(4):
        for r, u in enumerate(BITS):
            if u & (1 << (2*j)):
                continue
            other = [k for k in range(7) if k != 2*j]
            # Three rows in the symmetric two-seat basis, in their physical order.
            pairs = [((u >> left) & 1)+((u >> right) & 1)
                     for left, right in zip(other[::2], other[1::2], strict=True)]
            factor = np.linalg.det(np.eye(3)[pairs])/np.sqrt(12) if alternating else 1/np.sqrt(20)
            local[2*j:2*j+2, r] = line*factor
    assert np.allclose(np.linalg.norm(local.reshape(4, -1), axis=1), 1)
    phases = np.exp(2j/3*np.outer(np.repeat(np.arange(4), 70), [1, -1, 2, -2, 3, -3, 4, -4]))
    kick = local.reshape(-1, 1)*phases/2
    v = local.ravel().copy()
    v[70:] = 0

    def sign(t):
        # Complement every neutral for the opposite reference. It reverses
        # the alternating background. Require a vacancy at the compared end.
        x = [r for r, u in enumerate(BITS) if u < 64]
        y = [BITS.index(63 ^ BITS[r]) for r in x]
        odd = t[:, x]+(-1 if alternating else 1)*t[:, y]
        return [np.linalg.norm(t)**2, np.linalg.norm(odd)**2/4]

    detections, right, incident = [], [], []
    for stop in range(1, 28):
        v = sweep @ v
        if stop <= 2:
            kick = sweep @ kick
            right.append((abs(kick[140:])**2).sum(axis=0))
        if stop in DATA["stops"]:
            y = v.reshape(8, 35)
            detections.append(sign(reader[None, :] @ y[6:])+sign(y[:6]))
        if stop == 25:
            for p, w in enumerate((v, half @ v)):
                odds = [np.linalg.norm(w-w[s])**2/4 for s in ops[p::2]]
                incident.append([np.linalg.norm(w.reshape(8, -1)[1::2])**2, *odds])
    return detections, right, incident


def test_independent_release_with_a_different_stock():
    check(m.read(), DATA)
    assert DATA["electron_rest_energy"] is None
    launch = json.loads(Path(m.seats.send_line.__file__).with_suffix(".json").read_bytes())
    for panel, row in zip(DATA["panels"], launch["panels"], strict=True):
        assert row["field"] == panel["field"]
        for trial in panel["trials"]:
            rates, right, incident = direct(row, trial["uppers"] == 4)
            for x, y in [(rates, trial["records"]), (right, trial["right"]),
                         *zip(incident, trial["incident_25"], strict=True)]:
                np.testing.assert_allclose(x, y, rtol=0, atol=1e-10)


def test_coincidences_separation_and_controls():
    for panel in DATA["panels"]:
        strict, extra = panel["trials"]
        for trial, hit, split in [(strict, 25, 27), (extra, 8, 6)]:
            p, q, _, _ = trial["records"][DATA["stops"].index(hit)]
            assert p > (.553 if hit == 25 else .276)
            assert q/p > (.913 if hit == 25 else .802)
            p, q, r, s = trial["records"][DATA["stops"].index(split)]
            assert min(q/p, s/r) > .52
            p, q, r, s = trial["marked_25"]
            assert max(q/p, s/r) < .5
            assert [p, r] == trial["records"][3][::2]
            p, q, r, s = trial["parked_25"]
            assert max(abs(4*q-p), abs(4*s-r)) < 1e-9
            p, q, r, s = trial["records"][0]
            assert p > .0077 and abs(4*q-p) < 1e-9


def test_held_line_and_opposite_second_responses():
    for panel, source in zip(DATA["panels"], PULSES["panels"], strict=True):
        f = panel["field"]
        d = (2*f+3)/72
        for trial in panel["trials"]:
            a, b = trial["slopes"]
            bare = source["measured"]["first"]
            assert a[0] <= bare[1]/2 and a[1] >= bare[0]/2
            assert b[0] > .187 if trial["uppers"] == 1 else b[1] < -.077
            # At either sharp side the three other cells are even.
            index = m.bank(trial["uppers"])
            x = m.source(index, False)
            for j in (2, 4, 6):
                np.testing.assert_array_equal(x[m.exchange(index, j, j+1)], x)
            np.testing.assert_array_equal(x[m.exchange(index, 0, 1)], x[:, ::-1])
            price = np.mean([d*(2*z[0]-1)+np.pi/2*sum(z[1:]) for z in trial["incident_25"]])
            assert (.376 < price < .406) if trial["uppers"] == 1 else (1.57 < price < 1.61)
            bad = np.array(trial["right"])
            bad[1, 7] += .01
            with pytest.raises(ValueError, match="second response"):
                m.slopes(bad.tolist(), panel["impulse"])


def test_seven_neutral_seats_and_duration_bound():
    # Project onto all seven symmetric placements, including an independent
    # reference. The largest eigenvalue of the compressed odd test is 4/7.
    v = np.eye(8)[[word.bit_count() for word in range(128)]]
    x = np.kron(v/np.linalg.norm(v, axis=0), np.eye(2))
    flip = np.arange(256).reshape(64, 2, 2).swapaxes(1, 2).ravel()
    assert abs(np.linalg.eigvalsh(x.T @ (x-x[flip])/2)[-1]-4/7) < 1e-13
    g, d = np.pi/4, 1/24
    assert np.hypot(g/2, d)-g/2 < .00221
    assert .8*g*(1-np.cos(np.pi/8))-(np.hypot(g/10, d)-g/10) > .0374
    w = .553*(np.sqrt(3*.913/7)-np.sqrt(4*.087/7))**2
    assert w > .0896 and .0374*w-.00221*(1-w) > .00133


def test_packed_motion_clock_and_control():
    g = np.pi/4
    for row in [*DATA["panels"], dict(field=-1, clock=DATA["changed"],
                                     shift=DATA["changed_shift"])]:
        extra = 0 if "trials" in row else DATA["extra"]
        d = (2*row["field"]+3)/72
        w = np.hypot(g, d)
        lo, hi = row["shift"]
        assert lo < w-g-extra < hi
        assert hi-lo < 1.2e-8
        for side, rates in enumerate(row["clock"]):
            t = d*(-1)**side
            for n, (x, y) in zip(DATA["holds"], rates, strict=True):
                p = .75+.25*(1j)**n
                z = np.exp(-1j*n*(g+t+extra))*(np.cos(n*w)+1j*t*np.sin(n*w)/w)
                assert abs(4*complex(x-.5, y-.5)-p*z) < 3e-11
                if n == 1:
                    assert abs(p*z-z) > .24
    assert DATA["changed_shift"][1] < 0
    with pytest.raises(ValueError, match="frequency"):
        m.companion_clock.shift(np.full((2, 4, 2), .5))
