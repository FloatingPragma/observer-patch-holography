"""Check only the recorded arrival times and independent metric identities."""

from fractions import Fraction as F
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.unison_thread.seat_range import read
from model.candidate_laws.unison_thread.seat_stock import eight as e, refresh_run


def reverse(p, t):
    """Trace the arrival from 294 back to close 5. Stop at the first like pair."""
    h = 294
    i = t + 4
    (j,) = np.flatnonzero(p["lab"][i, h] == 295)
    w = p["word"]
    assert w[i, h, j] == 68
    while i >= 5:
        while j > 0:
            j -= 1
            if w[i, h, j] == 80:
                return None
            if w[i, h, j] == 52:
                h, other = p["lab"][i, h, j], h
                (j,) = np.flatnonzero(p["lab"][i, h] == other)
                assert w[i, h, j] == 68
            else:
                assert w[i, h, j] == 70
        i -= 1
        j = 3
    assert w[i, h, 2] // 3 % 3 == 2
    return h


def test_replies():
    report = json.loads((Path(__file__).parent / "results.json").read_text())
    assert json.loads(json.dumps(read.report())) == report
    for tag, panel, count, now in (
        ("fixed", e.r, 64, [0] * 4),
        ("fresh", refresh_run, 127, [9, 2, 2, 0]),
    ):
        published = report[tag]
        trials = {k: row for k, *row in published["events"]}
        assert len(trials) == count
        hits = [0] * 4
        matches = 0
        for k, p in e.packets(panel.VIEW, panel):
            if p["word"][4, 294, 0] != 52:
                assert k not in trials
                continue
            h, d, any_d, kind = trials[k]
            assert p["word"][4, h, -1] // 3 % 3 == 2
            i, j = np.where((p["lab"][5:, 294] == 295) & (p["word"][5:, 294] == 68))
            assert d == (i[0] + 1 if len(i) else 0)
            assert (d == 1) == (any_d == 1)
            if d == 1:
                hits[e.OUTER.index(h)] += 1
                assert kind == "identified"
            if d:
                previous = reverse(p, d)
                if previous == h:
                    assert kind == "identified"
                    matches += 1
                else:
                    assert kind != "identified"
            else:
                assert kind == "none"
        assert hits == now
        assert matches == published["custody"].get("identified", 0)


def test_metric():
    ident = [[F(i == j) for j in range(4)] for i in range(4)]
    erase = [[p * F(3, 4) for p in a] for a in ident] + [[F(1, 4)] * 4]
    assert read.measure(ident)["ratios"] == [1] * 3
    assert read.measure(erase) == dict(ratios=[0.75] * 3, gap=0)
    grouped = [[F(1), F(1), F(0), F(0)], [F(0), F(0), F(1), F(1)]]
    assert read.measure(grouped)["gap"] > 0
    for name in ("fixed", "fresh"):
        d = json.loads((Path(__file__).parent / "results.json").read_text())[name]
        p = np.array(d["by_label"]) / np.array(d["counts"])
        v = np.array([1, 0, 0, -1]) / 4
        for t, expected in zip([-0.5, 0, 0.5], d["all_times"]["ratios"], strict=True):
            w = 0.25 + t * v
            num = sum((p @ v) ** 2 / (p @ w))
            den = sum(v * v / w)
            assert abs(num / den - expected) < 1e-13
        assert float(F(d["next_contribution"])) <= d["all_times"]["gap"]
