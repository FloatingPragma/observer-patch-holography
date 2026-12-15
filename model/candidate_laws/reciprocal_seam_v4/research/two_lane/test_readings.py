"""Check the frozen comparisons, failures and aliases from both banks."""

import json
from math import cos, pi, sin

import numpy as np
import pytest

from ...openwave.row_26 import seven_sweep
from . import counts, guide, identity, motion, reader
from .__main__ import replay


@pytest.fixture(scope="module")
def result():
    return replay()


def encloses(interval, x):
    assert interval[0] <= x <= interval[1]


def test_prices_and_tail(result):
    report, raw = result
    bills = report["readings"]
    for c, direction in (("add", 1), ("remove", -1), ("pair", 0)):
        records = bills[c]
        encloses(records["scale"]["gain"], pi/4)
        encloses(records["scale"]["unit"], 1/108)
        for i, stop in enumerate(records["exposures"]):
            centre = pi/4 if direction else pi/2
            field = i*direction/12
            encloses(stop["accepted"], 1)
            assert stop["accepted"][0] > .99999
            encloses(stop["field"], field)
            encloses(stop["store"], -direction*3*pi/4)
            encloses(stop["guide"], direction*3*pi/4+centre)
            encloses(stop["price"], centre+field)
            encloses(stop["lag"], centre+field)
            assert reader.half(stop["price"]) < .002
            assert reader.half(stop["lag"]) < .000016
        base, shifted = records["exposures"]
        assert counts.overlap(base["price"], shifted["price"]) == (direction == 0)
        if c != "pair":
            assert len(records["gaps"]) == 3
            for gap, kick in zip(records["gaps"], raw["scale"][c]["kicks"], strict=True):
                encloses(gap, pi/4)
                assert reader.half(gap) < .00005
                neutral = reader.moving(kick["neutral"], "neutral")
                encloses(neutral, pi/2*sin(pi*kick["wave"]/16))
    for k in (0, 1):
        a, b, pair = [bills[c]["exposures"][k] for c in ("add", "remove", "pair")]
        assert counts.overlap(reader.plus(a["lag"], b["lag"]), pair["lag"])


def test_forecast(result):
    report, raw = result
    assert report["charged"] == dict(tested=60, misses=0)
    assert report["unwound"] == dict(tested=60, misses=60)
    for row in raw["charged"]:
        c = row["case"]
        assert row["wave"] in (1, 3, 5, 7, 8)
        assert row["count"] in (1, 3, 7)
        k = pi*row["wave"]/16
        e = pi/4*(1+4*sin(k)**2)**.5
        a, b = reader.point(row["counts"], c)
        assert abs(a-cos(row["count"]*e)) < 2*counts.ERROR
        assert abs(b-pi/(4*e)*sin(row["count"]*e)) < 2*counts.ERROR
        assert row["forecast"][2] < .012365


def test_positions_and_charge(result):
    report, raw = result
    misses = 0
    for name, sign in (("add", 1), ("remove", -1)):
        stats = report[name]
        for arrival in stats["arrival"]:
            assert arrival["full"]["worst"] < arrival["allowance"] < .000711
            misses += arrival["sights"]["misses"]
        assert stats["field_misses"] == 0
        test = stats["charge"]
        encloses(test["stock"], -3)
        encloses(test["change"], sign)
        encloses(test["delivered"], -3*sign)
        assert reader.half(test["delivered"]) < .016
        assert len(test["faces"]) == 20
        for path, pair in zip(guide.triangles(), test["faces"], strict=True):
            encloses(pair, (1+guide.loop(path, -3).real)/2)
            assert pair[0] > .974 and pair[1] < .977
            assert (1+guide.loop(path, 1).real)/2 < .207
        # Compare with the opposite forecast on the same arrival.
        gain = report["readings"][name]["scale"]["gain"]
        y = motion.arrival(raw[name]["history"][5], 21, gain)
        assert identity.check_positions(test, -y, .000711,
                                        report["readings"][name]["scale"]["unit"]) > 40
        effects = [x["plus"] for x in stats["exchange"]]
        n = counts.TRIALS
        assert effects == ([n, n, n, 0, n, n] if sign == 1 else [0, n, n, n, n, n])
    assert misses == 490


def test_bound_covers_all_marginals(result):
    def number(x):
        if isinstance(x, dict):
            return sum(number(y) for y in x.values())
        if isinstance(x, list):
            return sum(number(y) for y in x)
        return 1
    assert number(result[1]) < counts.BUDGET
    json.dumps(result, allow_nan=False)


def test_failed_readers():
    n = counts.TRIALS
    for bad in (True, -1, 1., n+1):
        with pytest.raises(ValueError):
            counts.frequency(bad)
    with pytest.raises(ValueError):
        counts.scales([0, n], n//2)
    with pytest.raises(ValueError):
        reader.clock([[n, 0], [n//2, n//2]], "add")
    with pytest.raises(ValueError):
        reader.moving([[n, 0], [0, 0]], "neutral")
    with pytest.raises(ValueError):
        reader.gap([[n//2, 0], [0, 0]], [[n//2, 0], [0, 0]], "add")
    with pytest.raises(ValueError):
        identity.signed_ratio([0, 1], [-.1, .1])
    with pytest.raises(ValueError):
        reader.bill(dict(gain=[1, 1], unit=[1, 1]), 0, 0,
                    [dict(guide=[0]*3, store=[0]*3, tail=0)]*2)


def test_registered_tree_control():
    control = seven_sweep.report()
    assert control["manifest_sha256"] == "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47"
    assert np.array_equal(control["cases"]["arrival_B"]["first"],
                          control["cases"]["arrival_F"]["first"])
    assert not np.array_equal(control["cases"]["arrival_B"]["second"],
                              control["cases"]["arrival_F"]["second"])
