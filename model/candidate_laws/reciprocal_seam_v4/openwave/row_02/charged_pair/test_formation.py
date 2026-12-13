"""Bounds from the central charge frequencies and checks against whole-sector dynamics."""

import json
from pathlib import Path

import numpy as np
import pytest
from scipy.linalg import eig

from ....dynamics import Sector
from ....runner import check
from . import formation as m, formation_meter as q
from .meter import iv

DATA = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())


def test_complete_reading():
    check(m.read(), DATA)
    assert DATA["electron_rest_energy"] is None
    for p in DATA["panels"]:
        assert max(abs(np.subtract(p["half_exchange"], p["registered"]))) > .29
        assert .4999 < p["launch_transfer"] < .5001
        assert p["joint_reading"]["launch_weight_on_transfer"][0] > .0075
        a, b = p["joint_reading"]["angle"]
        assert b-a < 5.2e-8


def test_independent_arm_and_pair():
    for panel in DATA["panels"]:
        f, b = panel["field"], panel["bridge"]
        theory = panel["prediction"]
        observed = panel["joint_reading"]
        path = m.PATH[8:]
        edges = list(zip(path[:-1], path[1:], strict=True))
        order = edges[::2]+edges[1::2]
        flux = dict(zip(edges, m.preparation(f, b)[1][0][8:], strict=True))
        arm = Sector(order, {j: 5 if i == 0 else 4 for i, j in enumerate(path)},
                     [flux[e] for e in order])
        unit = np.column_stack([arm.evolve(2, v) for v in np.eye(8)])
        unit *= np.exp(2j*arm.electric[0])
        vals, vectors = np.linalg.eig(unit)
        angles = -np.angle(vals)
        for side in ("left", "right"):
            assert max(abs(np.sort(angles)-theory[side])) < q.LINE
        price = 2*((b+3)**2-b*b)/108
        assert abs(price-theory["wait"]) < 1e-8
        j = np.argmin(angles)
        low, high = observed["angle"]
        assert low < price+2*angles[j] < high
        low, high = observed["launch_weight_on_transfer"]
        assert low < abs(vectors[0, j])**4 < high

        # Independently test the tensor reduction on every joint input.
        source, sweep = m.flight(f, b, DATA["visits"])
        assert abs(source[1])**2 == pytest.approx(panel["launch_transfer"], abs=1e-10)
        positions = [arm.words.index(tuple(5 if i == t else 4 for i in arm.owners))
                     for t in path]
        u = unit[np.ix_(positions, positions)]
        assert np.linalg.norm(sweep(1, 1)[1:, 1:]-np.exp(-1j*price)*np.kron(u, u)) < 1e-12


def box(z):
    return iv.mpc(float(z.real), float(z.imag))


def test_meter_residuals():
    # Certify the stored records with interval products. The singular-value bound
    # follows from an approximate inverse and the error on each reported entry.
    for panel in DATA["panels"]:
        stopped, left, right = panel["idle_left_right"]
        idle = q.signs(stopped, q.LAST+1)
        for label, bank in zip(("left", "right"), (left, right), strict=True):
            z = q.signs(bank, q.LAST+1)
            g, h = q.pencil(z/idle)
            inv = np.linalg.inv(g)
            assert sum(abs(box(z))**2 for z in inv.ravel()) < 400
            for i, row in enumerate(g):
                for j, col in enumerate(inv.T):
                    assert abs(sum(box(a)*box(b) for a, b in zip(row, col, strict=True))
                               - int(i == j)) < 1e-10
            values, vectors = eig(h, g)
            for angle, v in zip(panel["prediction"][label],
                                vectors.T[np.argsort(-np.angle(values))], strict=True):
                lam = iv.mpc(iv.cos(angle), -iv.sin(angle))
                assert sum(abs(box(t))**2 for t in v) > .99
                residual = [sum((box(a)-lam*box(b))*box(t)
                                for a, b, t in zip(u, w, v, strict=True))
                            for u, w in zip(h, g, strict=True)]
                assert sum(abs(t)**2 for t in residual) < 1e-16

    e = 8*iv.mpf("6.1e-9")
    minimum = (1-8*iv.mpf("1e-10"))/20-e
    assert (iv.mpf("1.1e-8")+2*e)/minimum < 2*iv.sin(iv.mpf("4e-6")/2)
    assert (1/(q.WIDTH*iv.sin(iv.mpf(".139")/2)))**q.REPEATS < iv.mpf("5e-11")
    assert (1-(q.WIDTH*iv.mpf("8.1e-6"))**2/2)**q.REPEATS > iv.mpf(".99999")


def test_formation_cost_and_invisible_price():
    p, _, other, _, reverse = DATA["panels"]
    minus, plus = [t["joint_reading"]["angle"] for t in (p, reverse)]
    assert minus[0] > .11 and plus[1] < -.00088
    assert minus[0]-plus[1] < 1/9 < minus[1]-plus[0]
    # Compensate a change in the arm prices by reversing the bridge.
    alt = other["joint_reading"]
    assert max(alt["angle"][0], plus[0]) < min(alt["angle"][1], plus[1])
    assert abs(alt["launch_weight_on_transfer"][1]
               -reverse["joint_reading"]["launch_weight_on_transfer"][0]) > .007
    src, changed = m.flight(-1, -1, DATA["visits"], extra=.73*16)
    right = m.terminal(-1)
    assert max(abs(np.subtract(right(changed(1, 1) @ src), p["registered"]))) < 1e-9


def test_load_control_and_complete_record():
    for panel in DATA["panels"]:
        f, b = panel["field"], panel["bridge"]
        vacant, filled = panel["far_end"]
        assert .12 < vacant["charged"] == filled["charged"] < .13
        assert vacant["occupied"] == vacant["charged"] and filled["occupied"] == 1
        src, empty = m.flight(f, b, DATA["visits"])
        alt, full = m.flight(f, b, DATA["visits"], neutral=4)
        assert np.array_equal(alt, src)
        for settings in ((True, True), (True, False), (False, True), (False, False)):
            assert np.array_equal(empty(*settings), full(*settings))
        assert sorted((c, a, p) for c, a, _, p in panel["strict"]["reports"]) == [
            (c, a, .25) for c in (0, 1) for a in (4, 5)]


def test_reversal_and_local_terminal():
    rng = np.random.default_rng(4139)
    for p in DATA["panels"][:2]:
        f, b = p["field"], p["bridge"]
        d = (6*f+9)/108
        _, original = m.flight(f, b, DATA["visits"])
        _, other = m.flight(-3-f, b, DATA["visits"])
        assert np.linalg.norm(original(1, 1)[1:, 1:]*np.exp(4j*d)
                              -other(1, 1)[:0:-1, :0:-1]) < 1e-12
        # Apply the last central turn independently to every incoming word,
        # accumulating the outgoing alternatives before asking about 1950.
        words, fields = m.preparation(f, b)
        v = rng.normal(size=65)+1j*rng.normal(size=65)
        v /= np.linalg.norm(v)
        for z, estimate in zip((1, -1, -1j, 1j), m.terminal(b)(v), strict=True):
            post = {}
            for word, field, t in zip(words, fields, v, strict=True):
                local = Sector([(7, 8)], {7: word[7], 8: word[8]}, [field[7]])
                for i, out in enumerate(local.evolve(1)):
                    key = word[:7]+local.words[i]+word[9:]
                    post[key] = post.get(key, 0)+t*out*(z if word[8] == 5 else 1)
            assert abs(sum(abs(c)**2 for w, c in post.items() if w[8] == 5)-estimate) < 1e-9


def test_stationary_prediction_of_moving_comparison():
    for panel in DATA["panels"]:
        idle, _, arm = panel["idle_left_right"]
        calibration = panel["prediction"]["right"]
        measured = panel["moving"]
        price = (sum(calibration)-7*np.pi/2)/8
        # Independently measured arm spectrum fixes the visit price on its branch.
        assert abs(price-(6*panel["field"]+9)/108) < q.LINE
        a = q.signs(arm, 19)[1]/q.signs(idle, 19)[1]
        p = 1-abs(a)**2
        lo, hi = measured["crossing"]
        assert lo-1.3e-8 < p < hi+1.3e-8
        assert measured["centre"][0]-q.LINE < np.pi/2+price < measured["centre"][1]+q.LINE
        # Check each measured matrix entry by direct exponentiation on the right.
        t = (6*panel["field"]+9)/108
        link = m.expm(-1j*np.array([[m.RATE, -m.RATE], [-m.RATE, m.RATE+t]]))
        expected = np.array([link[0, 0]**2, link[1, 1]**2, link[0, 1]**2, link[1, 0]**2])
        got = q.signs(panel["interior"], 4)/q.signs(idle, 19)[1]
        assert max(abs(got-expected)) < 6.1e-9
        centre = np.pi/2+t
        z = np.trace(link @ link)*np.exp(1j*centre)/2
        assert abs(z.imag) < 1e-13
        inertia = np.sqrt(1-z.real**2)/abs(link[0, 1])**2
        assert measured["inertia"][0] < inertia < measured["inertia"][1]
        assert measured["bottom"][0] < centre-np.arccos(z.real) < measured["bottom"][1]
        assert measured["bottom"][0]-calibration[0]-q.LINE > .00019
        assert abs(measured["bottom"][1]) < .086 and measured["inertia"][0] > 2
    inputs = DATA["panels"][0]
    bad = [row.copy() for row in inputs["interior"]]
    bad[2], bad[0] = bad[0], bad[2]
    with pytest.raises(ValueError, match="hops"):
        q.interior(bad, inputs["idle_left_right"][0][1])


def test_fails_without_coherence_or_with_displaced_line():
    row = DATA["panels"][0]
    bank = row["idle_left_right"]
    with pytest.raises(ValueError, match="blank"):
        q.predict(np.full((19, 4), .5), *bank[1:])
    with pytest.raises(ValueError, match="span"):
        q.predict(bank[0], bank[0], bank[0])
    with pytest.raises(ValueError, match="charge"):
        q.signs([[0., 0., 0., np.nan]], 1)
    with pytest.raises(ValueError, match="pulse"):
        q.signs([[0., 0., 0., .1]], 1)
    with pytest.raises(ValueError, match="misses"):
        q.resolve([row["both"][0], row["both"][1][::-1]], bank[0][0], row["prediction"])
