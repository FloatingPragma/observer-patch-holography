"""Check the bank, independent inverse, alternative clocks and controls."""

import gzip
import json
from math import pi, sin

import numpy as np
import pytest

from . import clocks, delays, meter, read, resolve, weigh


def saved(name):
    return json.loads((read.BASE / name).read_bytes())


def test_independent_delay_inverse_and_clock_comparison():
    recovered = resolve.report()
    read.compare(json.loads(json.dumps(recovered)), saved("resolved.json"))
    assert all(r["agrees"] and not r["zero"] for r in recovered["rest"])
    assert all(r["agrees"] and not r["unchanged"] for r in recovered["changes"])
    for r in recovered["panels"]:
        target = resolve.calibration(r["d"], r["split"], 1)
        assert resolve.contains(r["angles"], target)
    old = saved("weigh.json")
    assert (
        old["linear_lower"]
        < recovered["retrospective"]["coefficient"]
        < old["linear_upper"]
    )
    assert recovered["retrospective"]["lottery_gain_nats"] > 11
    for r in old["residuals"]:
        assert (r["cash"][0] == 0) == (r["split"] == 4)
    native = clocks.report()
    read.compare(json.loads(json.dumps(native)), saved("clocks.json"))
    for r in native:
        assert r["agrees"]
        d = r["post"]
        assert r["total"] == sum(p["paid"] for p in old["panels"] if p["d"] == d) + sum(
            sum(p["paid"]) for p in recovered["panels"] if p["d"] == d
        )
        if d:
            assert r["ratio"][0] <= r["native"] <= r["ratio"][1]
            assert all(t["compatible"] == (d == 2) for t in r["tests"])


def test_native_clock_uses_first_reply_in_address_order():
    test = [
        "transferred",
        19,
        5,
        [1, 1, 7, 8, 0],
        [["wait", "ready"], ["ready", "ready"]],
        [1, 1, 8, 7, 0],
    ]
    assert clocks.count([(2, test)])[2] == [1, 0, 1]
    with pytest.raises(AssertionError):
        clocks.count([(0, test)])


def test_nonconstant_release_replay():
    raw = gzip.decompress((read.BASE / "delays.json.gz").read_bytes())
    d, s, prep, groups = json.loads(raw)[0]
    sim, posts, fresh = meter.opening(d)
    assert prep == fresh
    signals, _ = meter.signals(posts, s, 1)
    for n, records in groups:
        rng = np.random.default_rng([delays.SEED, d, s, n])
        for expected in records[:2]:
            assert meter.cycle(sim, signals, rng, n) == expected
    # The upper sector is unchanged by closed cycles, including any skipped ones.
    assert np.all(sim.hands[:, :3] == 0)


def test_aliases_ties_and_bad_payments():
    assert delays.STOPS == resolve.STOPS
    for n in resolve.STOPS:
        bands = resolve.bounds(n, 256)
        assert len(bands) == n
        for j in range(n):
            angle = pi * (2 * j + 1) / (4 * n)
            assert resolve.contains(bands, angle)
            assert abs(sin(n * angle) ** 2 - 0.5) < 1e-12
        assert resolve.contains(resolve.bounds(n, 0), 0.0)
        assert resolve.contains(resolve.bounds(n, 512 if n % 2 else 0), pi / 2)
    assert resolve.difference([(0, 0.1)], [(0.2, 0.3)]) == []
    assert len(resolve.difference([(0.2, 0.3), (0.8, 0.9)], [(0.01, 0.02)])) == 2
    assert resolve.ratios([(0.2, 0.3)], [(0, 0)]) == []
    assert resolve.ratios([(0.2, 0.3)], [(0, 0.4)])[0][1] is None
    with pytest.raises(ValueError):
        weigh.cash_interval(4096)
    with pytest.raises(ValueError):
        resolve.infer([(n, [[0, 1]] * 512) for n in resolve.STOPS])
    with pytest.raises(ValueError):
        resolve.infer([(n, [[0, 0]] * 512) for n in resolve.STOPS[:-1]])
