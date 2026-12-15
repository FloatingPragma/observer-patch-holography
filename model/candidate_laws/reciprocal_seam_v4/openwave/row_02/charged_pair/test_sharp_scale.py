"""Full nine-site generators, sign filters and an independent curvature calculation."""

from copy import deepcopy
import json
from pathlib import Path

import numpy as np
import pytest
from mpmath import mp
from scipy.linalg import expm

from ....dynamics import Sector
from . import displacement, sharp_scale as m, test_displacement as full

SOURCE = 3
DATA = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())
LOW = {row["field"]: row for row in full.DATA["panels"] if row["width"] == displacement.LONG}


def replay_layers(field):
    """Include the packed word and every spectator in both the forward and return trials."""
    s = Sector([(j, j+1) for j in range(8)], dict(enumerate([5]+[4, 0]*4)), [-3-field, field]*4)
    words = np.array(s.words)
    x = np.argmax(words == 5, axis=1)-1
    price = s.electric-s.electric[0]
    levels = np.array([price[x == j][0] for j in range(8)])
    assert np.max(abs(price[x >= 0]-levels[x[x >= 0]])) < 1e-12
    assert np.max(abs(price[x < 0])) < 1e-12
    operators = [np.eye(630, dtype=complex) for _ in range(3)]
    for links in ((1, 3, 5, 7), (2, 4, 6)):
        h = s._generator(links)-s.electric[0]*np.eye(630)
        live = expm(-1j*h)
        # Keep exactly the rows with a charged pair for the target.
        charge = np.diag(price)
        for link in links:
            moving = np.flatnonzero((x == link-1) | (x == link))
            charge[moving, moving] += np.pi/4
            charge[moving, s.swaps[link, moving]] -= np.pi/4
        target = expm(-1j*charge)
        changed = expm(-.5j*(h+charge))

        def run(visits, step):
            pulses = m.refocus.programme(levels, np.subtract(links, 1), visits)
            result = np.eye(630, dtype=complex)
            for k, row in enumerate(pulses):
                if k:
                    result = step@result
                result *= np.append(row, 1.)[x, None]
            return np.exp(-1j*(4-abs(visits))*price)[:, None]*result

        assert np.linalg.norm(run(1, live)-live) < 1e-10
        assert np.linalg.norm(run(-3, live)-live.conj().T) < 1e-10
        assert np.linalg.norm(run(4, live)-target) < 1e-10
        assert np.linalg.norm(run(-4, live)-target.conj().T) < 1e-10
        other = run(4, changed)
        assert np.linalg.norm(run(-4, changed)-other.conj().T) < 1e-10
        operators = [a@b for a, b in zip((live, target, other), operators, strict=True)]
    return s, x, operators


@pytest.mark.parametrize("row", DATA["panels"], ids=lambda p: str(p["field"]))
def test_full_physical_readings(row):
    f = row["field"]
    rec = row["record"]
    s, x, operators = replay_layers(f)
    start, launch, pos, _, sweep, _, delay = full.pulses(f, np.pi/4, True)
    mobile = np.flatnonzero(x >= 0)
    assert np.array_equal(pos, x[mobile])
    assert np.linalg.norm(operators[0][np.ix_(mobile, mobile)]-sweep) < 1e-10
    tune = LOW[f]["tune"]
    left, right = delay(start, tune, 18, True), delay(launch, tune, 18)
    k = right@left.conj().T
    sites = [np.flatnonzero(pos == i) for i in range(8)]
    probe = sites[SOURCE]
    for key, op in zip(("ordinary", "reset", "half_neutral"), operators, strict=True):
        t = op[np.ix_(mobile, mobile)]
        for n in (1, 2, 3):
            u = np.linalg.matrix_power(t, n)
            joint = np.empty((8, 8), complex)
            for j, out in enumerate(sites):
                for i, inp in enumerate(sites):
                    block = u[np.ix_(out, inp)]
                    joint[j, i] = np.vdot(block, block@k[np.ix_(inp, inp)])
            if key == "half_neutral":
                assert abs((1+joint[SOURCE, SOURCE].real)/2-rec[key][n-1]) < 1e-9
            elif n == 3:
                assert abs((1+joint[SOURCE, SOURCE].real)/2-rec[key]["third"]) < 1e-9
            else:
                np.testing.assert_allclose((1+joint.real)/2, rec[key]["joint"][n-1], atol=1e-9, rtol=0)
                data = u[pos >= 4]
                signal = np.vdot(data, data@((2*(pos//2)/3-1)[:, None]*k))
                assert abs(signal-displacement.score(rec[key]["recoil"][n-1])) < 1e-9
        if key == "reset":
            # Return the two charged hops in reverse order, with the two factors 1/2.
            after = t[:, probe]@k[np.ix_(probe, probe)]
            path = s.swaps[2, s.swaps[3, mobile[probe]]]
            assert np.all(x[path] == 1)
            for target, scale, rate in zip((probe, np.searchsorted(mobile, path)),
                                           (1, .25), rec["orientation"], strict=True):
                assert abs(scale*np.trace(after[target])-displacement.score(rate)) < 1e-9


def test_replay_and_transfer_to_the_other_weighing():
    m.verify(m.read(), DATA)
    assert DATA["electron_rest_energy"] is None
    other = json.loads(Path(displacement.guide.__file__).with_suffix(".json").read_bytes())
    for panel in DATA["panels"]:
        f, measured = panel["field"], panel["readings"]
        row, = [r for r in other["panels"] if r["field"] == f and not r["flat"]]
        lo, hi = measured["inertia"]
        a, b = row["bare"]["inertia"]
        assert lo <= a <= b <= hi
        # The central-cut response of the unpulsed setting uses a different detector.
        for n, value in enumerate(measured["ordinary"]["central_flux"]):
            assert abs(value-LOW[f]["reading"]["response"][n]["half"][0]) < 6e-6
        assert measured["ordinary"]["central_flux"][1]-measured["reset"]["central_flux"][1] > .1
        assert max(measured["ordinary"]["arrival_sums"][3:5]) > 1.02
        assert measured["ordinary"]["third_prediction"][0]-measured["ordinary"]["returns"][2][1] > .036
        assert measured["half_neutral"][1][0]-measured["reset"]["returns"][1][1] > .14


@pytest.mark.parametrize("row", DATA["panels"], ids=lambda p: str(p["field"]))
def test_shell_from_independent_interior_matrices(row):
    """Track eigenphases from the two moving contact matrices without a return fit."""
    d = (2*row["field"]+3)/72
    local = expm(-1j*np.array([[-d, -np.pi/4], [-np.pi/4, d]]))

    def clock(k):
        pitch = np.diag([1, np.exp(1j*k)])
        sweep = (pitch@local@pitch.conj().T)@local
        return -max(np.angle(np.linalg.eigvals(sweep)))

    shell = row["readings"]["shell"]
    # Expand the clock from the matrix trace without the return identities.
    with mp.workdps(55):
        offset = mp.mpf(2*row["field"]+3)/72
        h = mp.matrix([[-offset, -mp.pi/4], [-mp.pi/4, offset]])
        u = mp.expm(-1j*h)

        def branch(k):
            z = mp.diag([1, mp.exp(1j*k)])
            v = z*u*(z**-1)*u
            return -mp.acos((v[0, 0]+v[1, 1])/2).real

        a, b, c = mp.taylor(branch, 0, 6)[2::2]
        for value, key in ((a*c-2*b*b, "sixth_order_residual"), (-a*a/(2*b), "fourth_order_rest")):
            lo, hi = shell[key]
            assert lo < value < hi
        assert shell["sixth_order_residual"][1] < -.000043
    for n, reading in enumerate(shell["pushes"], 1):
        k = n*2/3
        delta = clock(k)-clock(0.)
        rest = delta**2/(2*float(a)*k*k-2*delta)
        for value, key in ((k, "pitch"), (delta, "increment"), (rest, "required_rest")):
            lo, hi = reading[key]
            assert lo < value < hi
    one, two = shell["pushes"]
    assert one["required_rest"][0]-two["required_rest"][1] > .016


def test_detector_controls():
    with pytest.raises(ValueError, match="accessible"):
        m.refocus.phases(np.eye(2), 4)
    with pytest.raises(ValueError, match="too strong"):
        m.refocus.phases(np.array([[.4, 1j*np.sqrt(.84)], [1j*np.sqrt(.84), .4]]), 4)
    original = DATA["panels"][0]
    stops = LOW[original["field"]]["records"]["stops"]
    push = m.inputs()[2][original["field"]]
    rec = deepcopy(original["record"])
    rec["orientation"][1] = [.5, .5]
    with pytest.raises(ValueError, match="carrier"):
        m.decode(stops, rec, push)
    rec = deepcopy(original["record"])
    rec["reset"]["third"] = rec["ordinary"]["third"]
    with pytest.raises(ValueError, match="third return"):
        m.decode(stops, rec, push)
    rec = deepcopy(original["record"])
    rec["reset"]["joint"][1] = rec["ordinary"]["joint"][1]
    with pytest.raises(ValueError, match="neutral cancellation"):
        m.decode(stops, rec, push)
    altered = deepcopy(DATA)
    altered["panels"][0]["record"]["reset"]["joint"][0][0][0] += 3e-9
    with pytest.raises((AssertionError, ValueError)):
        m.verify(DATA, altered)
