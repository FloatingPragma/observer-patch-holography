"""Audit the work identity on the complete alphabet and on detector records."""

import json
from itertools import product

import numpy as np
import pytest
from scipy.linalg import expm

from ...dynamics import PHASE_DENOMINATOR, RATE
from ..native_pairs import cable, visit
from . import banks, joint, predict, read, source


def test_gate_and_boundary():
    for x, y in product(range(-4, 5), repeat=2):
        links = (x, y)
        assert source.channels(links) == tuple(
            i for i in source.contact.BASIS[1:] if source.charge(i)
            and source.charge(i) == -x-y)
        for i, l, r in source.words():
            source.check(i, (l, r), links, (-1, 1))
    assert source.channels((0, 1)) == (-1, -2, -3)
    assert source.channels((0, -1)) == (1, 2, 3)
    assert source.channels((1, 2)) == (5,)
    assert source.channels((-1, -2)) == (-5,)
    for n in range(-60, 220, 2):
        high, low = source.supply(n)
        assert source.square(high)-source.square(low) == n
    with pytest.raises(ValueError):
        source.supply(3)


@pytest.mark.parametrize("links", banks.ORIENTATIONS)
def test_complete_work(links):
    i, = source.channels(links)
    for ends, active in product(((0, 0), (-1, 1)), source.ARMS):
        n = 54
        b = n/PHASE_DENOMINATOR
        h = source.operator(n, links, ends, active)
        np.testing.assert_array_equal(h, h.T)
        np.testing.assert_array_equal(h, source.operator(n, links, ends, active, odd=.75))
        x = source.evolve(n, 6, links, ends, active)
        u = expm(-6j*h)
        np.testing.assert_allclose(x, u[:, 0], atol=1e-12)
        np.testing.assert_allclose(u.conj().T @ x, np.eye(len(x))[0], atol=1e-12)
        assert abs(np.vdot(x, h @ x)-b) < 1e-12
        if sum(active) > 1:
            continue
        occ, switch, *extra = banks.record(x, links, active)
        p = sum(occ[:2])
        work = b*p-RATE*(switch[0]-switch[1])/np.sqrt(10)
        if extra:
            k = active.index(1)
            q = source.charge(i)*(-1)**k
            f = ends[k]
            d = ((f-q)**2-f*f)/PHASE_DENOMINATOR
            expected = 2*RATE*extra[0][1]+d*occ[1]
        else:
            expected = 0.
        assert abs(work-expected) < 1e-12
        assert abs(b*p-expected) > .001


def test_hidden_work_and_rejections():
    control = read.analyse(banks.sample(even=1/108, seed=967))
    for panel in control["panels"]:
        idle = panel["idle"]
        assert abs(idle["value"][0]-2/108) < idle["radius"][0] < .0003
    x = source.evolve(0, 3, source.LINKS, (0, 0), (0, 0), unguarded=True)
    with pytest.raises(ValueError, match="third path"):
        banks.record(x, source.LINKS, (0, 0))
    with pytest.raises(ValueError):
        read.analyse(banks.sample(trials=50))
    data = banks.sample()
    rows = data["panels"][0]["idle"]["rows"]
    rows[0]["hits"][0][0] -= 1
    with pytest.raises(ValueError, match="outcome"):
        read.analyse(data)
    rows[0] = rows[1]
    with pytest.raises(ValueError):
        read.analyse(data)


def test_one_live_then_both():
    data = json.loads(json.dumps(banks.sample()))
    out = read.analyse(data)
    assert out["rates"] == 408
    for panel in out["panels"]:
        idle = panel["idle"]
        assert abs(idle["value"][0]) < idle["radius"][0] < .0003
        assert abs(idle["value"][1]-RATE/np.sqrt(10)) < idle["radius"][1]
        for bank in panel["live"]:
            f = -abs(bank["ends"][0])
            actual = cable.target(5, f)
            a, bound, (lo, hi) = read.activate(bank["work"], idle)
            assert np.linalg.norm(actual-a, 2) <= bound < .0061
            assert 0 < lo < visit.prepare(f)[1]["energy"] < hi
            assert hi < .02 if f else lo > .034
    forecasts = predict.forecast(out)
    assert len(forecasts) == 48
    for test in joint.sample(forecasts)["rows"]:
        assert test["leakage"] == 0
        assert test["discrepancy"] < .001 < test["limit"] < test["control"]
        assert sum(test["hits"]) == predict.TEST_TRIALS
