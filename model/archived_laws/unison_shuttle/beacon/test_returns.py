"""Check chronology, interval selection and exact clock certificates."""

from hashlib import sha256
from itertools import permutations
import json
from math import erfc, sqrt

import numpy as np
import pytest

from . import ranges, returns
from .returns import HERE, STATIONS


def test_collision_breaks_a_return():
    q = np.array([[1, 0], [0, 1], [0, 1], [1, 0]])
    p = np.full(q.shape + (2,), -1)
    p[1, 1] = (0, 0)
    p[3, 0] = (2, 1)
    legs, back = returns.journeys(p, q)
    assert len(legs) == 2 and back == []
    p[2, 1] = (1, 1)
    assert returns.journeys(p, q)[1] == [
        dict(
            origin=0,
            other=654,
            sign=1,
            local=[1, 4],
            remote=[2, 3],
            elapsed=3,
            intermediate=1,
            net=2,
        )
    ]
    p[2, 1] = (3, 0)
    with pytest.raises(ValueError, match="predecessor"):
        returns.journeys(p, q)


def shortest_simple(legs, a, b, aligned=False):
    costs = {}
    for i, s, j, t, _ in legs:
        assert t > s
        costs[i, j] = min(costs.get((i, j), t - s), t - s)
        if aligned:
            costs[j, i] = min(costs.get((j, i), t - s), t - s)
    options = []
    other = [h for h in STATIONS if h not in (a, b)]
    for length in range(len(other) + 1):
        for visit in permutations(other, length):
            path = (a,) + visit + (b,)
            pairs = list(zip(path, path[1:]))
            if all(pair in costs for pair in pairs):
                options.append(sum(costs[p] for p in pairs))
    return min(options, default=None)


def test_certificates():
    record = json.loads((HERE / "returns.json").read_bytes())
    assert record["plan"] == sha256((HERE / "RETURN_PLAN.md").read_bytes()).hexdigest()
    saved = json.loads((HERE / "ranges.json").read_bytes())
    assert json.loads(json.dumps(ranges.run())) == saved
    assert record["stations"] == STATIONS
    checks = []
    pins = (*returns.surveys.ARCHIVES, (returns.fresh.KEY, HERE / "fresh_l3"))
    for (k, v), (key, folder) in zip(record["histories"].items(), pins, strict=True):
        legs = v["legs"]
        assert (
            k in key
            and v["manifest"]
            == sha256((folder / "manifest.json").read_bytes()).hexdigest()
        )
        result = saved["histories"][k]
        checked = 0
        for r in result["pairs"]:
            a, b = r["pair"]
            f = shortest_simple(legs, a, b)
            g = shortest_simple(legs, b, a)
            assert r["twice_upper"] == (f + g if f and g else None)
            assert (r["aligned"] or [None])[0] == shortest_simple(legs, a, b, True)
            for key, i, j in (("forward", a, b), ("reverse", b, a)):
                if r[key]:
                    trail = [legs[x] for x in r[key][1]]
                    assert trail[0][0] == i and trail[-1][2] == j
                    assert all(
                        left[2] == right[0] for left, right in zip(trail, trail[1:])
                    )
                    assert sum(t - s for _, s, _, t, _ in trail) == r[key][0]
            pos = dict(zip(STATIONS, r["twice_position"], strict=True))
            offset = dict(zip(STATIONS, r["twice_offset"], strict=True))
            assert all(
                abs(pos[j] - pos[i]) <= 2 * (t - s) + offset[j] - offset[i]
                for i, s, j, t, _ in legs
            )
            if f and g:
                assert abs(pos[a] - pos[b]) == f + g
                checked += 1
        sat = result["saturation"]
        if "different_lags" in sat:
            one, two = [legs[i] for i in sat["different_lags"]]
            assert one[::2][:2] == two[::2][:2] and one[3] - one[1] != two[3] - two[1]
        else:
            pos = dict(zip(STATIONS, sat["twice_position"], strict=True))
            offset = dict(zip(STATIONS, sat["twice_offset"], strict=True))
            assert all(
                abs(pos[j] - pos[i]) == 2 * (t - s) + offset[j] - offset[i]
                for i, s, j, t, _ in legs
            )
        checks.append((len(legs), len(v["returns"]), checked))
    assert checks == [(6, 1, 1), (2, 1, 1), (2, 0, 0), (9, 1, 6), (16, 2, 3)]


def test_round_trip_readings():
    d = json.loads((HERE / "round.json").read_bytes())
    raw = (HERE / "returns.json").read_bytes()
    assert d["returns"] == sha256(raw).hexdigest()
    assert d["plan"] == sha256((HERE / "ROUND_PLAN.md").read_bytes()).hexdigest()
    for count, field in ((30, "critical"), (90, "wider")):
        assert count * erfc(d[field] / sqrt(2)) == pytest.approx(0.01)
    for k, entry in json.loads(raw)["histories"].items():
        for event, row in zip(entry["returns"], d["histories"][k], strict=True):
            assert row["event"] == event
            path = row["homes"]
            assert (
                path[0] == path[-1] == event["origin"]
                and len(path) == event["elapsed"] + 1
            )
            labels = [
                i + event["local"][0] for i, h in enumerate(path) if h == event["other"]
            ]
            assert [min(labels), max(labels)] == event["remote"]
            for key in ("path", "quiet", "near", "reverse"):
                result = row[key]
                assert result["se"] == pytest.approx(sqrt(3 * result["squares"]))
                assert result["z"] == pytest.approx(result["contrast"] / result["se"])
                for cutoff, floor in (("critical", "floor"), ("wider", "wider_floor")):
                    assert result[floor] == pytest.approx(
                        3 * max(0, result["z"] - d[cutoff]) ** 2
                    )
