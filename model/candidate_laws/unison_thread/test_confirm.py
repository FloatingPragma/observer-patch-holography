"""Check the held count and conditional comparison by independent methods."""

from decimal import Decimal as D
from itertools import product
import json
from math import exp, log, prod

import numpy as np
import pytest

from . import audit, confirm, reader, run, score, window


def pattern(ps, signs):
    def chance(seq):
        return prod(p if s else 1 - p for p, s in zip(ps, seq, strict=True))

    return chance(signs) / sum(
        chance(seq)
        for seq in product([False, True], repeat=len(ps))
        if sum(seq) == sum(signs)
    )


def test_conditional_extremes_by_enumeration():
    ps = [D("0.25"), D("0.3"), D("0.5"), D("0.7")]
    h = D("0.02")
    for signs in product([False, True], repeat=len(ps)):
        values = [
            pattern([p + d for p, d in zip(ps, delta, strict=True)], signs)
            for delta in product([-h, h], repeat=len(ps))
        ]
        for delta, target in [(-h, min(values)), (h, max(values))]:
            assert exp(confirm.likelihood(ps, signs, delta)[1]) == pytest.approx(
                float(target), abs=1e-13
            )


def test_fresh_data():
    doc = json.loads((run.HERE / "confirm.json").read_bytes())
    pin = window.VIEW / "manifest.json"
    assert doc["manifest"] == run.booking.digest(pin)
    meta = json.loads(pin.read_bytes())
    assert meta["plan"] == run.booking.digest(run.HERE / "CONFIRM_PLAN.md")
    assert meta["kernel_sha256"] == run.KERNEL_HASH
    assert doc["case"] == confirm.KEY and doc["window"] == 22
    with pytest.raises(ValueError, match="count and pattern"):
        score.report(run.HERE / "confirm")
    info, tape, signs = window.read()
    assert "seed" not in info
    block, partial = window.through(info, tape, 22)
    left = reader.forecasts(block, partial)
    err = score.verify(left, audit.forecasts(block, partial))
    fresh = doc["history"]
    assert err == pytest.approx(fresh["error"], abs=1e-12)
    assert fresh["checked"] == (err <= score.PAD)
    assert fresh["writes"] == info["passes"] == meta["cases"][confirm.KEY]["writes"]
    assert all(
        s["active_sha256"] == fresh["active"]
        for s in meta["cases"][confirm.KEY]["seals"]
    )
    score.attach({"releases": left}, signs)
    assert left == fresh["releases"]
    out = doc["result"]
    if not fresh["checked"]:
        assert out is None
        return
    rows = [r for r in fresh["releases"] if r["moves"] >= 2]
    labels = np.array([r["sign"] > 0 for r in rows], dtype=bool)
    n = int(labels.sum())
    assert n == out["plus"] and len(rows) == out["n"]
    assert sum(not r["ambiguous"] for r in rows) == out["without_like_charge"]

    def probs(name, shift=0):
        return np.array([r[name] for r in rows]) + shift * (2 * labels.astype(int) - 1)

    def dist(ps):
        m = [1.0]
        for p in ps:
            m = np.convolve(m, [1 - p, p])
        return np.array(m)

    p = probs("p")
    assert p.sum() == pytest.approx(out["expected"])
    mass = dist(p)
    tail = min(1.0, 2 * mass[: n + 1].sum(), 2 * mass[n:].sum())
    count = out["count"]
    assert count["low"] - 1e-12 <= tail <= count["high"] + 1e-12
    assert count["decision"] == (
        "compatible"
        if count["low"] >= 0.01
        else "discrepancy"
        if count["high"] < 0.01
        else "open"
    )

    def likelihood(ps):
        return np.log(np.where(labels, ps, 1 - ps)).sum() - log(dist(ps)[n])

    place = out["placement"]
    for name, e in zip(
        ("low", "nominal", "high"), (-score.PAD, 0, score.PAD), strict=True
    ):
        a, b = probs("p", e), probs("dephase", -e)
        if np.any((a <= 0) | (a >= 1) | (b <= 0) | (b >= 1)):
            assert place["decision"] == "open"
            return
        if name in place:
            assert place[name] == pytest.approx(
                likelihood(a) - likelihood(b), abs=1e-10
            )
    assert place["decision"] == (
        "retention"
        if place["low"] > log(200)
        else "dephasing"
        if place["high"] < -log(200)
        else "open"
    )
