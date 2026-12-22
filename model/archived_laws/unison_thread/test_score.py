"""Rebuild short-window decisions from the original delivered signs."""

from decimal import Decimal
import itertools
import json
from math import fsum, log

import numpy as np
import pytest

from . import counts, run, score


@pytest.mark.parametrize("panel", ["prefix", "first", "diagnostic", "phase"])
def test_receipts_and_decisions(panel):
    d = json.loads((run.HERE / f"{panel}.json").read_bytes())
    root = run.HERE / (panel if panel in ("prefix", "phase") else "sample")
    assert d["manifest"] == run.booking.digest(root / "manifest.json")
    assert list(d["cases"]) == list(run.manifest(root))
    assert d["shared_link_diagnostic"] == (panel == "diagnostic")
    assert d["passed"] == (panel != "first")
    if panel == "first":
        assert d["pooled"] is None
        assert [k for k, v in d["cases"].items() if not v["checked"]] == [
            "L2-1482002",
            "L2-1482003",
        ]
    for key, v in d["cases"].items():
        info, _, signs, seals = run.receive(key, root=root)
        assert seals[0]["active_sha256"] == v["active"]
        assert v["total_releases"] == 2 * info["strict_repairs"]
        assert v["writes"] == info["passes"]
        rows = v["releases"]
        assert len({(r["t"], r["j"]) for r in rows}) == len(rows)
        for r in rows:
            assert signs[r["t"] - 1, r["j"]] == r["sign"]
            if d["window"] == 22:
                assert r["t"] <= 22
        if not v["checked"]:
            assert v["groups"] is None and v["error"] > score.PAD
            continue
        assert v["error"] <= score.PAD
        assert score.groups(rows) == v["groups"]


def test_phase_comparison():
    d = json.loads((run.HERE / "phase.json").read_bytes())
    (case,) = d["cases"].values()
    rows = [r for r in case["releases"] if r["moves"] >= 2]

    def term(r):
        p, q = r["p"], r["dephase"]
        if r["sign"] < 0:
            p, q = 1 - p, 1 - q
        return log(p) - log(q)

    result = case["groups"]["all"]["dephase"]
    assert result["low"] < fsum(map(term, rows)) < result["high"]
    assert result["low"] > log(200) == d["primary"]["cutoff"]
    assert d["primary"]["decision"] == "full"
    assert len(rows) == 150
    assert sum(r["sign"] > 0 for r in rows) == 42
    assert len([r for r in rows if not r["ambiguous"]]) == 57
    assert counts.run() == json.loads((run.HERE / "counts.json").read_bytes())


def test_fixed_total_and_controls():
    ps = list(map(Decimal, [".1", ".5", ".8"]))
    got = counts.count_law(ps)
    expected = [Decimal(0)] * 4
    for bits in itertools.product((0, 1), repeat=3):
        expected[sum(bits)] += np.prod(
            [p if b else 1 - p for b, p in zip(bits, ps, strict=True)]
        )
    assert got == expected
    rows = [dict(p=0.9, reset=0.1, fair=0.5, dephase=0.9, sign=-1)] * 12
    assert score.compare(rows)["reset"]["decision"] == "reset"
    assert score.compare(rows)["dephase"]["decision"] == "open"
    assert score.compare([])["reset"]["decision"] == "open"
    assert abs(counts.inspect(rows)["conditional_advantage"]["reset"]) < 1e-42
