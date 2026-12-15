"""The contact price, the motion clock and failures of candidate schedules."""

from math import cos, pi, sin, tan

import numpy as np
import pytest

from . import bounds, cable, clocks, frequency, order, sites, visit


def test_recover_price():
    motion = frequency.sample()
    clock = clocks.sample()
    long = order.timed()
    assert motion["rates"] == 156 and clock["rates"] == 243
    for a, b, c in zip(motion["rows"], clock["rows"], long["rows"], strict=True):
        f = a["field"]
        proof = bounds.check(f)
        m = proof["low"]
        for lo, hi in (a["rest"], b["addition"], b["withdrawal"], b["work"]["price"]):
            assert lo < m < hi
        assert a["curvature_mass"][0] < tan(m) < a["curvature_mass"][1]
        assert a["rest"][1] < a["curvature_mass"][0]
        assert b["prep"]["kept"] > .5 and b["prep"]["spread"] < 1e-9
        assert len(b["prep"]["losses"]) == visit.ROUNDS
        for (lo, hi), p in zip((a["angle"], b["moving"], c["angle"]),
                               proof["comparisons"], strict=True):
            assert p["error"] < 1e-6
            assert lo < p["angle"] < hi < p["continuous"]
        assert b["discrete"][0] <= b["moving"][0] <= b["moving"][1] <= b["discrete"][1]
        assert b["discrete"][1] < b["continuous"][0]
        assert abs(proof["comparisons"][-1]["bias"]) < abs(proof["comparisons"][0]["bias"])/100


def test_local_and_occupied():
    plan = frequency.predict(frequency.sample())
    result = sites.sample(plan)
    assert result["rates"] == 96
    for row in plan:
        f = row["field"]
        for goal in row["rows"]:
            t = goal["t"]
            p = sites.detectors(f, t)
            assert np.max(abs(p-goal["rates"])) < goal["error"]
            delta = (p[1]-p[0]).reshape(2, 3).sum(axis=0)
            np.testing.assert_allclose(delta, visit.site_rates(f, t), atol=1e-11)
        m = visit.prepare(f)[1]["energy"]
        empty, full = visit.flags(f)
        assert abs((full-empty).sum()-sin(m)**2) < 1e-12
        assert visit.site_rates(f, 2, shift=False)[0] == pytest.approx(1)
    check = sites.occupied()
    assert check["leakage"] < 1e-10
    for r in check["reports"]:
        assert r["fork"]["distance"] < 1e-11
        assert r["idle"]["distance"] > .3
    with pytest.raises(ValueError, match="launch"):
        sites.sample(plan[::-1])


def test_schedules_and_witnesses():
    choices = order.search()
    assert sum(r["words"] for r in choices) == 335922
    assert all(not r["solutions"] for r in choices[:5])
    assert choices[5]["solutions"] == [[4, 3, 12]]
    assert choices[6]["solutions"] == [[3, 4, 56]]
    for f in frequency.FIELDS:
        six = order.census(f, order.SIX)
        assert six["neutral"][0] > .9999 and six["low"] < six["rest"]-.01
        seven = order.census(f, order.SEVEN)
        assert seven["neutral"][0] < 1e-12
        assert abs(seven["low"]-seven["rest"]) < 1e-12
        assert max(six["error"], seven["error"]) < 1e-11
        for x in np.linalg.eigvalsh(cable.target(5, f)):
            series = order.terms(order.SEVEN)
            for k in (0, 1, 2, 3):
                assert abs(order.trace(series, 6, x, k*pi/2)-cos(3*x)) < 1e-12
    r = bounds.shortest()
    assert r["schedules"] == 188 and r["better"] == 16
    assert not r["surviving"] and r["largest_witness"] < r["intended"]-.17
    assert order.certificate(bounds.THREE_MOVES)["second"] == 0


def test_no_information():
    with pytest.raises(ValueError, match="resolved motion"):
        frequency.fit([.5]*len(frequency.TIMES), .001)
    with pytest.raises(ValueError, match="line"):
        clocks.phase([[50, 50]]*len(clocks.WAITS), 100, .001)
