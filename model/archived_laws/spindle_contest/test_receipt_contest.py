"""Verify the stated signs, controls and admission limits."""

import json
from math import log, sqrt
from .generate import HERE, KEYS, REVISION


def test_receipts():
    r = json.loads((HERE / "measured.json").read_bytes())
    assert r["bookings"] == len(KEYS) == 64 and r["ldc"] == REVISION
    assert (
        r["one"]["pin"] != r["two"]["pin"] and r["one"]["memory"] != r["two"]["memory"]
    )
    for report in ("first", "second", "movers"):
        assert r["two"][report]["log_advantage"] > log(1000)
        assert r["one"][report]["log_advantage"] < -log(1000)
    v = r["channel"]
    assert v["n"] == r["two"]["movers"]["n"] == 3229
    assert v["observed"] > v["upper"] + v["allowance"]
    assert abs(v["observed"] - v["projected"]) <= v["allowance"]
    time = json.loads((HERE / "clock.json").read_bytes())
    assert not time["field"]["omitted"] and time["field"]["used"] == 64
    w = time["two"]
    assert sum(w["counts"][1:]) == 633 and w["positive"] == 147
    assert w["immediate"]["keep"] and w["native"]["keep"]
    assert not w["stopped"]["keep"] and not w["only_last"]["keep"]
    ((low, high),) = w["retained"]
    ((a, b),) = time["field"]["common"]
    assert 0 < low < sqrt(a) < 1 / 3 < sqrt(b) < high
