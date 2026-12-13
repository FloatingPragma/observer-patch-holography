"""Clock, trigger, failed-branch and order sensitivities."""

import json
from math import pi
from functools import cache

import pytest

from . import read


@cache
def receipt():
    return json.loads((read.HERE / "record.json").read_bytes())


def test_replay():
    data = read.audit()
    assert data == receipt()
    assert [item["contact"] for item in data["activations"]] == [51, 1]
    expect = {
        "13": [96, 194],
        "31": [98, 194],
        "1324": [96, 194, 290, 388],
        "1234": [96, 192, 290, 388],
    }
    for run in data["programs"]:
        for word, dates in expect.items():
            actual = run["orders"][word]
            assert [r["free_age"] for r in actual["active"]] == dates
            if len(word) == 4:
                assert run["conjugate"][word]["returns"] == dates
                assert run["conjugate"][word]["flags"] == ["2", "4"]
        assert [run["orders"][word]["switch_wait"][-1] for word in expect] == [
            195,
            194,
            390,
            389,
        ]


def test_unique_dates_with_errors():
    for entry in receipt()["watch"]:
        assert entry["other_gap_floor"] >= 471621
        for sign in (-1, 1):
            reading = entry["contrast_floor"] + sign * read.PRECISION // 10**6
            assert read.decode(reading) == [entry["stamp"]]


def test_markers():
    route, _ = read.paths()
    for wait, skip, expected in ((0, False, 194), (1, False, 195), (0, True, 193)):
        # No appointment numbers at the two ends. Altering only the second
        # delivery by one comparison changes the apparent elapsed age.
        pilot = read.Pilot(route)
        for i in range(194):
            pilot.step(park=skip and i == 120)
        for _ in range(wait):
            pilot.step()
        pilot.report("return")
        value = pilot.finish()["return"]
        assert read.decode(value) == [expected]


def test_relay_assignment():
    route, probe = read.paths()
    relays = receipt()["activations"]
    short = read.physical("13", pi / 2, relays[::-1], route, probe)
    assert [r["free_age"] for r in short] == [98, 194]
    assert [r["sign"] for r in short] == pytest.approx([1 / 3, 0])
    assert [r["first_failure"] for r in short] == pytest.approx([1 / 4, 1 / 4])
    assert short[-1]["survival"] == pytest.approx(1 / 2)
    for k, expected in [("1", 4), ("3", 102)]:
        failure = read.physical("13", pi / 2, relays[::-1], route, probe, fail=k)
        assert failure["date"] == expected
        assert failure["stop"] == k
        assert failure["prob"] == pytest.approx(1 / 4)
    blocked = read.physical("13", pi / 2, [relays[0], None], route, probe)
    assert blocked == dict(stop="no reply", after="3")
