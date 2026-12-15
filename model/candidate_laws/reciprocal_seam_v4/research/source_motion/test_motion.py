"""Falsify the inference with omitted, altered and invisible terms."""

from math import hypot, pi, sin

import numpy as np
import pytest

from . import crossing, fringe, guide, motion, physical, pulse, receivers, wiring


@pytest.mark.parametrize("f", motion.FIELDS)
def test_account(f):
    port, plan = guide.prepare(f)
    assert .19 < plan["held"] < .193
    assert abs(plan["held"]+plan["refused"]-1) < 1e-12
    assert plan["contact"]["spread"] < 1e-9
    for t in (0, 5, 23):
        w = guide.work(f, t)
        assert abs(w["total"]-w["input"]) < 1e-12
        assert abs(w["contacts"]+w["creation"]-w["total"]) < 1e-12
        assert abs(w["receivers"]-1) < 1e-12
    assert np.linalg.norm(port) == pytest.approx(1)


def test_direction_and_long_waits():
    data = motion.sample()
    measured = fringe.sample()
    assert data["rates"] == 312 and measured["rates"] == 432
    for r in data["rows"]:
        f = r["field"]
        m = guide.prepare(f)[1]["contact"]["energy"]
        assert r["rest"][0] < m < r["rest"][1]
        assert r["slope"][0] < guide.GAIN < r["slope"][1]
        for j in motion.MODES:
            p = 2*pi*j/guide.SIZE
            d = 2*guide.GAIN*sin(p/2)
            e = hypot(m, d)
            t = np.array(data["times"])
            expected = 1-(d/e*np.sin(e*t))**2
            rates = motion.counts(f, j)
            assert max(abs(rates[:, 1]-rates[:, 0]-expected)) < 1e-7
            t = np.asarray(fringe.STOPS)
            z = np.exp(1j*m*t)*(np.cos(e*t)-1j*m/e*np.sin(e*t))
            a, b, c, u = fringe.detector(f, j).T
            assert max(abs(z-(a-b+1j*(c-u)))) < 1e-7
    for row in measured["rows"]:
        target = guide.prepare(row["field"])[1]["contact"]["energy"]
        lo, hi = row["interval"]
        assert lo < target < hi and hi-lo < 2e-8
    with pytest.raises(ValueError):
        fringe.sample(home=True)
    with pytest.raises(ValueError):
        motion.sample(home=True)


def test_held_out_local_readings():
    p = motion.predict(motion.sample())
    results = receivers.test_plan(p)
    assert results["rates"] == 256
    for row in results["rows"]:
        assert row["difference"] < row["limit"] < .0017
        assert row["direct"] < 1e-9
    assert min(receivers.removals().values()) > .06


@pytest.mark.parametrize("even", (0., 1/108))
def test_switch_work(even):
    r = pulse.sample(even=even)
    assert r["rates"] == 144
    for row in r["rows"]:
        f = row["field"]
        target = guide.prepare(f)[1]["contact"]["energy"]+even
        a, b = row["switches"]
        assert row["work"][0] < a-b < row["work"][1]
        assert row["even"][0] < target < row["even"][1]
        d = 2*guide.GAIN*sin(pulse.HOLDS/72)
        e = hypot(target, d)
        blocked = (d*sin(e*row["count"])/e)**2
        assert row["blocked"][0] < blocked < row["blocked"][1]
        assert abs(a-b-2*target*blocked) < 1e-10
    for data in (fringe.sample(even=even), motion.sample(even=even)):
        for row in data["rows"]:
            lo, hi = row.get("interval", row.get("rest"))
            assert lo < guide.prepare(row["field"])[1]["contact"]["energy"]+even < hi
    with pytest.raises(ValueError):
        pulse.sample(copy=True)


def test_odd_fee():
    for net in (0, 1, 2):
        h = physical.operator(0, 2, net)
        shift = physical.operator(0, 2, net, odd=.05)-h
        np.testing.assert_allclose(shift.toarray(), .05*net*np.eye(h.shape[0]), atol=1e-12)
    for mode in motion.MODES:
        x = fringe.detector(0, mode)
        y = fringe.detector(0, mode, odd=.05)
        np.testing.assert_allclose(x, y, atol=1e-7, rtol=0)


def test_spatial_and_exchange():
    c = crossing.chart()
    assert c["actions"] == 120
    assert max(c["leakage"], c["turn"], c["axes"]) < 1e-9
    for f in motion.FIELDS:
        for i, row in enumerate(crossing.arrive(f)):
            target = row["hand"]*np.eye(3)[i//2]
            np.testing.assert_allclose(row["axes"], target, atol=1e-11)
            assert row["return_port"] < 1e-12 and row["signal"] > .01
            assert row["fork"] > 1-1e-10 and row["ordinary"] < 1e-10
        x = crossing.coincidence(f, seed=997-f)
        lo, hi = x["measured"]
        assert lo < x["complete"] < hi < .005
        assert abs(x["complete"]-x["aligned"]) < 1e-10
        assert min(x["altered"], x["distinct"], x["constructive"]) > .03


def test_electric_ledger():
    standard = wiring.audit()
    loop = wiring.audit(loop=True)
    paid = wiring.audit(funded=True)
    assert standard["words"] == loop["words"] == paid["words"] == 32318
    assert standard["exterior"] > 0 and loop["exterior"] == paid["exterior"] == 0
    assert paid["initial"] == 0 and paid["degree"] == 3
    assert paid["peak"] == 152 and paid["peak_words"] == 14
    assert paid["battery"] == list(range(1382, 13, -9))
    assert [r["squares"] for r in wiring.curl()] == ["12", "76/3"]
    assert sum(len(physical.basis(4, net)[0]) for net in range(3)) == paid["words"]
