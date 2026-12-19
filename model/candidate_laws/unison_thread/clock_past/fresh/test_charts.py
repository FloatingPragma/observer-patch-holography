"""Verify stored certificates against the full delivery. No optimizer required."""

import json
import numpy as np
import pytest
from .. import certify, dimension, hill, mixed
from . import axis, audit, four, pair, read, unit


def saved(name):
    return json.loads((read.HERE / (name + ".json")).read_bytes())


def test_hand_selection_and_actual_comparisons():
    doc = saved("panel")
    info, packet = read.load()
    events, rel = mixed.panel(info, packet, "contacts")
    for name, part, n in [("six", doc, 6), ("five", doc["five"], 5)]:
        indices = np.array(doc["ids"][:n])
        match = read.subset(events, rel, indices)
        for k, v in match.items():
            assert json.loads(json.dumps(v)) == part[k]
        c = saved("charts")[name]
        mat = read.graph(part)
        if n == 5:
            dimension.validate(mat, 5)
        assert dimension.verify(c["tx_yz"], mat) == c["min_squared_margin"]
    assert doc["used"] == 256 and doc["missing"] == [28, 35]
    assert doc["first75"] == len(events)
    mask = rel | rel.T
    scores = hill.replacements(mask, doc["ids"][:5], hill.packed(mask))
    assert scores[doc["ids"][5]] == 62
    check = json.loads(json.dumps(audit.report()))
    assert check == saved("audit")
    assert check["singles_test"] is None


@pytest.mark.parametrize("home", [0, 1279])
def test_receiving_clocks(home):
    info, clock, graph, panels = axis.packet(home)
    fixed = saved(f"axis-{home}")
    for key, tests in panels.items():
        rest, _, bounds = axis.constraints(clock, graph, tests)
        assert fixed[key]["bounds"] == bounds.tolist()
        fit = fixed[key]["fit"]
        if fit:
            coords = fit["coordinates"] + [
                [s * fixed["grid"], 0, 0, 0] for s, h in clock
            ]
        else:
            fit = saved(f"lapse-{home}-{key}")
            assert rest == list(map(tuple, fit["events"]))
            coords = fit["coordinates"] + [[s, 0, 0, 0] for s in fit["ticks"]]
        assert fit["verified"] == certify.verify_pairs(rest + clock, coords, graph)


@pytest.mark.parametrize("key", ["five", "six"])
def test_both_clocks(key):
    _, events, graph, rel, _, both = pair.inputs(key)
    n = len(rel)
    doc = saved("moving-" + key)
    rows = (
        doc["coordinates"]
        + [[t, 0, 0, 0] for t in doc["central_ticks"]]
        + doc["travelling_clock"]
    )
    assert certify.verify_pairs(events, rows, graph) == doc["verified"]
    assert min(x[1] for x in doc["travelling_clock"]) > 0
    sign = read.load()[1]["sign"]
    doc = saved("unit-" + key)
    assert events[:n] == list(map(tuple, doc["events"]))
    assert len(doc["traveller"]) == len(both)
    assert (
        unit.check(events, graph, doc["coordinates"], doc["traveller"], sign)
        == doc["verified"]
    )
    # Direct check of the spacelike exclusions and the excess links,
    # independent of the reader that counts them.
    coords = (
        doc["coordinates"]
        + [[t * doc["grid"], 0, 0, 0] for t in range(1, len(both) + 1)]
        + doc["traveller"]
    )
    marked = [bool(sign[t - 1, h]) for t, h in events]
    extra = sharp = 0
    for j, e in enumerate(events):
        a = coords[j]
        for i, p in enumerate(events[:j]):
            dt, *dx = [v - u for u, v in zip(coords[i], a, strict=True)]
            q = dt**2 - sum(x * x for x in dx)
            assert q
            if graph[p][1] & graph[e][0]:
                assert q > 0 and dt > 0
            elif graph[e][1] & graph[p][0]:
                assert q > 0 and dt < 0
            elif q > 0:
                assert j > n
                extra += 1
                sharp += int(marked[i] and marked[j])
    assert (extra, sharp) == (doc["verified"]["extra"], doc["verified"]["extra_sharp"])


def test_four_closes():
    actual = json.loads(json.dumps(four.report()))
    assert actual == saved("four")
    assert all(r["signs"] == [-1, -1] for r in actual["pairs"][-2:])
