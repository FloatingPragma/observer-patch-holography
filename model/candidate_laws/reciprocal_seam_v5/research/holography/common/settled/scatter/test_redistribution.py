"""Check source, clock and entropy equations separately from their simulation."""

import json
from math import log, sqrt

from ..journey.test_readings import assert_same
from . import redistribution as r


def saved():
    return json.loads((r.HERE / "redistribution.json").read_text())


def test_replay_and_control():
    receipt = saved()
    assert_same(r.run(), receipt)
    assert receipt["failure_bound_new"] < 3e-8
    assert receipt["rim_reader"]["area"] == "9/32"
    assert receipt["rim_reader"]["exterior_bits"] == "75/32"
    assert receipt["rim_reader"]["pooled_inputs"] == ["1/2", "7/16", "1/16"]
    assert len(receipt["rim_reader"]["probabilities"]) == 19
    for rec in ("held", "pooled"):
        for heading in ("high", "low"):
            t = receipt[rec][heading]
            assert sum(t["totals"]) == 2 * r.N
            for b in t["cells"]:
                assert sum(b["offered"]) == r.N
                assert sum(b["passed"]) + sum(b["fresh"]) == r.N
                assert all(
                    a >= p for a, p in zip(b["offered"], b["passed"], strict=True)
                )


def test_renewals():
    bank = saved()["clocks"]
    tapes = [(bank["rim"], 7 / 32)]
    for c, ds in zip(bank["cells"], [(0.5,) * 3, (0.375, 0.375, 0.5)], strict=True):
        tapes.extend(zip(c["axes"], ds, strict=True))
    for tape, d in tapes:
        count = pairs = hit = 0
        survival = 1.0
        mass = 0.0
        for j, (a, b) in enumerate(tape["first_disagreement_or_tie_only"], 1):
            mass += d * survival
            survival *= (1 - d) * (1 - 1 / (2 * j))
            pairs += j * (a + b)
            count += a + b
            hit += a
        assert count == r.N and pairs == tape["pairs"]
        assert abs(mass - sqrt(d)) <= survival + 1e-14
        assert abs(hit / count - sqrt(d)) <= r.ERR
        assert abs(count / pairs - sqrt(d)) < 0.0003


def test_entropy_and_price():
    data = saved()
    ideal = [(4 - sqrt(7)) / 3, (4 - sqrt(14)) / 3]
    target = log(2) * (ideal[0] - ideal[1]) / 2
    for key in ("predicted", "held"):
        lo, m, hi = data[key]["interval_and_estimate"]
        assert 0 < lo < target < hi and lo < m < hi
    for i, b in enumerate(ideal):
        for key in ("predicted", "clocks"):
            l, _, u = data[key]["cells"][i]["weight"]
            assert l < b < u
    b0, b1 = (c["ticket"] / r.TOSS for c in data["clocks"]["cells"])
    t = r.HALF * (b0 - b1) / 2

    def shannon(x):
        p = 0.5 + x
        return r.entropy([p / 2, p / 2, 1 - p])

    real = (shannon(t) - shannon(-t)) / (2 * r.HALF)
    assert abs(real - log(2) * (b0 - b1) / 2) < 1e-14
    assert abs(real - target) < 0.0002
    lo, _, hi = data["pooled"]["interval_and_estimate"]
    assert lo < 0 < hi < data["held"]["interval_and_estimate"][0]
