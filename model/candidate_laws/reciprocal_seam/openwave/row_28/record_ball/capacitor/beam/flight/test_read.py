"""The live and delayed translations have to decode on each local hand."""

from fractions import Fraction as Q
import json
from math import ceil

import pytest

from . import read


def test_replay():
    saved = json.loads((read.HERE / "record.json").read_bytes())
    assert json.loads(json.dumps(read.measure(), default=str)) == saved


def test_local_times():
    r = read.measure()
    for item in r["quartet"]["records"]:
        host = read.HOSTS[item["sender"]]
        hand = r["clocks"][host]["hand"]
        d = len(item["out"]) - 1
        for field, delta in [("live", 0), ("late", 1)]:
            changed = [
                read.stamp(hand, hand[i])
                for i, x in enumerate(item[field])
                if abs(x) > Q(11, 1053)
            ]
            assert changed == [2 * d + delta]
        assert not any(item["blocked"])
    for entry in r["clocks"].values():
        with pytest.raises(ValueError):
            read.stamp(entry["hand"], 100)
        with pytest.raises(ValueError):
            read.stamp([*entry["hand"], entry["hand"][0]], entry["hand"][0])


def test_two_arms():
    r = read.measure()["arms"]
    trials = {tuple(t["turns"]): t for t in r["launches"]}
    assert not any(trials[1, 2]["A1"]) and not any(trials[1, 0]["B1"])
    assert any(trials[1, 2]["F2"]) and any(trials[1, 0]["F2"])
    z, a, b, both, twice = [trial["F2"] for trial in r["counterturns"]]
    assert any(a) and any(b) and not any(both)
    assert [x + y for x, y in zip(a, b, strict=True)] == z
    assert [2 * x for x in z] == twice
    u, v = [x["live_minus_blocked_S2_to_S4"][-1] for x in r["replies"]]
    assert u[0] * v[1] != v[0] * u[1]


def test_rounding():
    trials = read.measure()
    control = trials["rounded_control"]
    for r in trials["quartet"]["records"]:
        i, j = r["sender"], r["listener"]
        assert ceil(control[i][j]) == len(r["live"]) - 1
    d = Q(7, 100)
    assert (2 - d) ** 2 + (1 - d) ** 2 > 4 * (1 + d) ** 2
