"""Audit all reserved panel calls without treating simultaneous paths as independent."""
import json
from math import log, sqrt
from pathlib import Path

from ...janus.fields.transit.erasure import contacts
from .analysis import D
from .detector import opposite


def records(stem):
    rows = (Path(__file__).with_name(stem+".jsonl")).read_text().splitlines()
    result = list(map(json.loads, rows))
    assert [r["n"] for r in result] == [20, 80]
    return result


def test_chart_and_crossover():
    for row in records("survey"):
        n = row["n"]
        assert row["edge"] == opposite(contacts(n)).tolist()
        assert row["sham_links"] == 0
        assert max(row["sham_max"], row["strongest_other"]) < 512*D < row["weakest"]
        for arm in ("active", "sham"):
            windows = row[arm]
            assert [w["r"] for w in windows] == [2, 3]
            assert sum(w["count"] for w in windows) == 1024
            assert sum(w["slots"] for w in windows) == 1024*3*n
            for w in windows:
                width = sqrt(2*log(3200)/w["count"])
                for r, total in enumerate(w["sums"], 2):
                    matched = arm == "active" and r == w["r"]
                    mean = total/w["count"]
                    assert abs(mean-(D if matched else 0)) <= width
                    assert abs(mean-(0 if matched else D)) > width


def test_two_contacts():
    for row in records("survey"):
        assert [p["r"] for p in row["live_paths"]] == ([2] if row["n"] == 20 else [2, 3])
        for a, b in zip(row["live_paths"], row["fixed_paths"], strict=True):
            for key in ("paths", "scheduled", "eligible", "turned", "reflected", "b_distinct",
                        "b_weight2", "sharp", "sharp_weight2", "sharp_distinct", "sharp_plus"):
                assert a[key] == b[key]
            assert 1024*6*row["n"] == a["paths"] > a["scheduled"] > a["eligible"]
            assert a["eligible"] > a["turned"] > a["reflected"] > a["sharp"]
            assert a["live_matches"] == b["fixed_matches"] == a["sharp"]
            assert a["fixed_matches"] == b["live_matches"] < a["sharp"]
            assert 0 < a["sharp_plus"] < a["sharp_distinct"] <= a["sharp"]
            size = a["reflected"]
            assert size <= a["b_weight2"] <= 3*size
            for p in (a, b):
                for gate in ("early_sum", "b_sum"):
                    fresh = p is a and gate == "b_sum"
                    weights = size if fresh else p["b_weight2"]
                    radius = sqrt(2*log(2400)*weights)/size
                    assert abs(p[gate]/size-(D if fresh else 0)) <= radius
                    assert abs(p[gate]/size-(0 if fresh else D)) > radius


def test_all_appointments():
    for row in records("phase"):
        assert sorted(r["t"] for r in row["readings"]) == list(range(5))
        for r in row["readings"]:
            for name in ("measured", "disconnected"):
                scores = r[name]["log_min"]
                assert min(abs(s-log(4000)) for s in scores) > 1e-4
                calls = [t for t, score in enumerate(scores) if score > log(4000)]
                assert calls == r[name]["calls"] == ([r["t"]] if name == "measured" else [])
        assert [q["t"] for q in row["mixture"]] == list(range(5))
        for q in row["mixture"]:
            assert .76 < q["lower"] < 1 and q["tail"] < q["mean"]
