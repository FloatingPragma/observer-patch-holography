"""Regress the sealed comparisons and the limits of the inertial reading."""

import json
from pathlib import Path

import numpy as np
import pytest

from ..reading_check import check_readings
from . import read as twin


REPORT = json.loads(Path(__file__).with_name("results.json").read_bytes())


@pytest.mark.parametrize("key", twin.clock.FILES)
def test_readings(key):
    data = twin.read(key)
    check_readings(data, REPORT[key])
    h, tape, _ = twin.clock.read(key)
    clean = [r for r in twin.clock.routes(h, tape["lab"]) if not r["ambiguous"]]
    count = 0
    for row in clean:
        path = row["closes"][: row["t"]]
        indices = [
            (i, j)
            for i in range(1, len(path))
            for j in range(i + 2, len(path))
            if path[i] == path[j] and path[i] not in path[i + 1 : j]
        ]
        actual = list(twin.loops(row))
        assert sorted((r["start"], r["end"]) for r in actual) == indices
        count += len(indices)
    assert count == data["loops"]
    duration = data["best"]["end"] - data["best"]["start"]
    assert duration == data["best"]["m"] + data["best"]["n"]
    for name in ("joint", "fixed", "all_inertial"):
        item = data["projection"][name]
        assert item["direct_log_ratio"] <= twin.clock.LIMIT
        assert np.isclose(sum(item["split"]["duration"]), item["duration"][1])
        assert 0 < item["split"]["radius"] <= item["max_radius"][0] + 1e-10
        assert item["max_radius"][1] < duration / 2
        if name == "all_inertial":
            assert max(item["witness"]) <= 1
    # A detector sign is not an input to routing. A broken reverse report must fail.
    code = twin.words(h).copy()
    row = clean[0]
    t, _, _, other, _, slot, _, _ = row["events"][-1]
    code[other, t - 1, slot] ^= 1
    with pytest.raises(ValueError):
        twin.backward(row, tape["lab"], code)


def test_paired():
    data = twin.paired()
    check_readings(data, REPORT["matched"])
    a, b = data["00"], data["10"]
    assert a["release"] == b["release"] == [541, 23, -1]
    assert a["loop"] == REPORT["1973001"]["best"]
    assert a["loop"]["m"] == b["loop"]["m"] + 1
    assert a["loop"]["n"] == b["loop"]["n"] - 1
    assert a["return_peers"].index(543) == 1
    assert b["return_peers"].index(543) == 0
    assert a["plus"] > b["plus"]
    assert data["first_difference"] == dict(lo=23, hi=23, peer=22, word=22, sign=None)


def test_saturating_and_excluding_examples():
    # Two equal straight legs attain the bound. Exact unit time excludes any detour.
    assert 6**2 + 4 * 4**2 == 10**2
    assert 3**2 + 4**2 == 5**2
    for key in twin.clock.FILES:
        b = REPORT[key]["best"]
        d = b["m"] + b["n"]
        assert d * d + 4 > (b["end"] - b["start"]) ** 2


def test_same_ordinary_prefix_and_opposite_lags():
    h, tape, y = twin.clock.read("1973001")
    (ref, t0, y0), _ = twin.pair.pair()
    np.testing.assert_array_equal(twin.words(ref), twin.words(h))
    np.testing.assert_array_equal(y, y0)
    for name in ("lo", "hi", "lab"):
        np.testing.assert_array_equal(tape[name], t0[name])
    arms = REPORT["matched"]
    for key in twin.clock.FILES:
        lags = []
        for case in REPORT[key]["projection"]["five_percent"]:
            assert case["direct_log_ratio"] < twin.clock.LIMIT
            s, r = case["rates"]
            elapsed = [
                arms[t]["loop"]["m"] * s + arms[t]["loop"]["n"] * r
                for t in ("00", "10")
            ]
            lags.append(elapsed[1] - elapsed[0])
        np.testing.assert_allclose(lags, [0.05, -0.05])
