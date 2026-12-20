"""Check every detector site, route censoring, missing outcomes and score direction."""

import json
from hashlib import sha256
from math import fsum, log, log1p

import numpy as np
import pytest

from ...chime import memory, sphere
from .. import law, window
from ..natural_return.read import follow
from ..reading_check import check_readings
from ..route_hand.collect import moves
from . import layers, read


@pytest.fixture(scope="module", params=tuple(read.PACKETS))
def delivery(request):
    key = request.param
    head, tape, sign = read.packet(read.BASE, key)
    rows, delta = read.compare(head, tape)
    return key, head, tape, sign, rows, delta


def test_rebuild_and_scores(delivery):
    key, head, _, sign, rows, delta = delivery
    original = json.loads((read.HERE / "results.json").read_bytes())
    assert original["plan"] == sha256((read.HERE / "PLAN.md").read_bytes()).hexdigest()
    assert original["limit"] == read.LIMIT == log(800)
    result = read.summarize(head, sign, rows, delta)
    expected = original["cases"][key].copy()
    assert expected.pop("maximum_error") <= read.EPS
    assert result.pop("maximum_error") <= read.EPS
    check_readings(result, expected)
    assert result["exchange"]["full_over_control"] > read.LIMIT
    assert result["split"]["full_over_control"] < read.LIMIT
    for index, name in ((1, "exchange"), (2, "split")):
        values = []
        for (t, j), r in rows.items():
            if not (r["like"] if index == 1 else r["moves"] >= 2):
                continue
            p, q = r["p"][0], r["p"][index]
            if sign[t - 1, j] == 1:
                values.append(log(p - read.EPS) - log(q + read.EPS))
            else:
                values.append(log1p(-p - read.EPS) - log1p(-q + read.EPS))
        assert len(values) == result[name]["signs"]
        np.testing.assert_allclose(
            fsum(values), result[name]["full_over_control"], rtol=0, atol=1e-10
        )


def test_routes_match_launch_and_signs(delivery):
    key, head, tape, sign, rows, _ = delivery
    n = len(head["faces"])
    words = sphere._codes(head).reshape(n, -1, 3)
    np.testing.assert_array_equal(law.trigger(words), abs(sign.T) == 1)
    addresses = [
        dict(zip(ns, map(int, ids), strict=True))
        for ns, ids in zip(head["neighbors"], memory.chart(head)[2], strict=True)
    ]
    with np.load(
        read.HERE.parent / "seat_wave" / "stay_reports.npz", allow_pickle=False
    ) as record:
        launch = {(int(t) + 1, int(j)) for t, j, _ in record[key + "_rows"]}
    seen = set()
    elsewhere = 0
    for origin, load in enumerate(head["initial_loads"]):
        if load == 1:
            continue
        item = follow(origin, load - 1, words, tape["lab"], addresses)
        if not item:
            continue
        detector = (item["t"], item["j"])
        assert detector not in seen
        seen.add(detector)
        r = rows[detector]
        assert r["q"] == load - 1 and r["origin"] == origin
        assert len(item["same"]) == r["like"]
        assert r["moves"] == len({t for t, *_ in moves(item) if t < item["t"]})
        assert r["opportunities"] == sum(
            (t, x) in launch for t, x in enumerate(item["closes"][:-1]) if t > 0
        )
        elsewhere += int(item["cancel"][2] != item["j"])
        p, swapped, split, blank = r["p"]
        assert abs(p - blank) < 1e-10
        if not r["like"]:
            assert r["other"] == origin and abs(p - swapped) < 1e-10
        if not r["moves"]:
            assert abs(p - split) < 1e-10
    assert seen == rows.keys()
    assert elsewhere == {"1963001": 25, "1973001": 18}[key]


def test_prefix_without_outcomes(delivery):
    _, head, tape, sign, rows, _ = delivery
    prior, view = window.through(head, tape, 6)
    short = layers.forecast(prior, view)
    assert short.keys() == {k for k in rows if k[0] <= 6}
    for k, v in short.items():
        check_readings(v, rows[k])
    with pytest.raises(ValueError):
        layers.forecast(prior, dict(**view, sign=sign[:6]))
    with pytest.raises(ValueError):
        read.score(rows, 1, np.zeros_like(sign))
