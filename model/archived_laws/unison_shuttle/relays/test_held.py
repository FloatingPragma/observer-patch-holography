"""Replay the frozen scores, including scalar checks on the fresh settlement."""

from hashlib import sha256
import json
from math import log, sqrt

import numpy as np
import pytest

from . import exit, held, odds, weight
from .read import HERE, SEEDS
from .test_exits import check_odds, cutoff, log_average
from .test_relay import check_json


def check_weight(d, scores):
    earlier = (d["y"] + d["past"]) / 2
    for label, x in (
        ("incoming", d["y"]),
        ("average", earlier),
        ("combined", earlier + d["kick"]),
    ):
        for key in ("winner", "actual"):
            trial = scores[label][key]
            logs = []
            for k in range(6):
                signs = [
                    y if value > 0 else -y
                    for value, g, y in zip(x, d["gradient"], d[key], strict=True)
                    if abs(value) >= k * sqrt(6)
                    and ((value > 0 and g < -1e-8) or (value < 0 and g > 1e-8))
                ]
                hits = signs.count(1)
                misses = signs.count(-1)
                assert trial["counts"][k] == dict(
                    k=k, n=len(signs), hits=hits, misses=misses
                )
                for i in (1, 2, 4, 8, 16, 24, 28, 30):
                    logs.append(hits * log(1 + i / 32) + misses * log(1 - i / 32))
            assert trial["log_e"] == pytest.approx(log_average(logs), abs=1e-11)


def test_previous_weighted_scores():
    w = json.loads((HERE / "weight.json").read_bytes())
    check_json(weight.run(), w)
    for seed in SEEDS:
        check_weight(odds.load(seed), w["histories"][seed])


def test_fresh_receiver_tables():
    pin = HERE / "held_l3"
    meta = (pin / "manifest.json").read_bytes()
    archive = json.loads(meta)
    assert archive["frozen"] == held.frozen()
    assert archive["plan"] == sha256((HERE.parent / "PLAN.md").read_bytes()).hexdigest()
    case = archive["cases"][held.KEY]
    assert case["strict"] == 179 and case["writes"] == 4113
    receipts = json.loads((pin / "receipts.json").read_bytes())[held.KEY]
    assert [r["receiver"] for r in receipts] == [0, 1279]
    assert receipts[0]["active_sha256"] == receipts[1]["active_sha256"]
    for r in receipts:
        assert r["last_repair"] == case["writes"] < r["last_receipt"] < r["seal"]
    result = json.loads((HERE / "held.json").read_bytes())
    assert result["manifest"] == sha256(meta).hexdigest()
    with np.load(HERE / "held.npz", allow_pickle=False) as saved:
        d = dict(saved)
    assert result["digest"] == exit.digest(d) and result["max_error"] < 1e-9
    assert d["t"].min() >= 2 and d["t"].max() < case["writes"]
    r = result["margins"]
    assert r["selected"] == len(d["t"]) and r["positive_ties"] == 0
    assert r["positive_pair"] == np.count_nonzero(d["winner"])
    assert r["minimum_margin"] > 0
    s = result["scores"]
    check_json(held.score(d), s)
    check_weight(d, s["wide"])
    q = s["calibrated"]
    check_odds(d, dict(motion=q["actual"], order=q["winner"]))
    assert s["cutoff"] == pytest.approx(log(1400))
    assert s["normal"] == pytest.approx(cutoff(14))
    assert not np.any((d["actual"] != 0) & (d["actual"] != d["winner"]))
    assert np.all(d["winner"] * d["close"] >= 0)
