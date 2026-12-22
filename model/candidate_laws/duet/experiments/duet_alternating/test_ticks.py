"""Check timing from the other endpoint's ready marks and the ambiguity of silent waits."""

import gzip
import json

import numpy as np
from scipy.stats import binom
import pytest

from model.candidate_laws.duet.experiments.duet_paid import read
from model.candidate_laws.duet.experiments.duet_transit import decode
from . import run, ticks


def test_reciprocal_rates_on_both_orders():
    # A payment must issue a tick to each participant. An extra donor tick
    # occurred on a failed request in both address orders.
    assert list(ticks.hops(0, [[5, [2, 0, 3]]])) == [(2, 1)]
    assert list(ticks.hops(19, [[5, [1, 3]]])) == [(2, 1)]
    with pytest.raises(AssertionError):
        list(ticks.hops(0, [[5, [3, 3]]]))
    with pytest.raises(ValueError):
        ticks.clock(2, 1)
    for d in (0, 16):
        held = run.opening(d, 1)
        p, q = run.ready(held, 5, 0), run.ready(held, 19, 0)
        # p belongs to the donor, q to the receiver. Ignore zero-zero replies.
        joint = np.array([(1 - p) * (1 - q), p * (1 - q), (1 - p) * q, p * q])
        for scale in (0.5, 1.0):
            alt = joint * scale
            alt[0] += 1 - scale
            np.testing.assert_allclose(
                alt[1:] / (1 - alt[0]), joint[1:] / (1 - joint[0]), rtol=0, atol=2e-14
            )
            assert abs(alt[3] / (alt[3] + alt[1]) - q) < 1e-14
            assert abs(alt[3] / (alt[3] + alt[2]) - p) < 1e-14


def test_clock_intervals_at_fixed_success_count():
    for n, t in ((5, 5), (21, 26), (41890, 42865)):
        lo, hi = ticks.clock(n, t)["interval"]
        assert abs(binom.sf(n - 1, t, lo) - ticks.TAIL) < 1e-13
        if n == t:
            assert hi == 1.0
        else:
            assert abs(binom.cdf(n - 1, t - 1, hi) - ticks.TAIL) < 1e-13


def test_two_fresh_endpoint_predictions():
    r = ticks.report()
    read.compare(
        json.loads(json.dumps(r)), json.loads((ticks.BASE / "ticks.json").read_bytes())
    )
    assert all(r["faces"]) and len(r["signals"]) == 5 and all(r["signals"])
    assert r["ratio"][0][0] < np.exp(-0.25) < r["ratio"][0][1]
    for d, case in zip((0, 16), r["cases"], strict=True):
        assert case["equality_p"] < 2 * ticks.TAIL
        assert case["missed"][0] <= case["joint_waits"] <= case["missed"][1]
        assert case["joint_waits"] < case["half_visible"][0]
        for k, rates in (("empty", decode.P), ("holder", decode.Q)):
            for sample in case["samples"].values():
                lo, hi = sample[k]["interval"]
                assert lo < rates * np.exp(-d / 64) < hi < 1
            lo, hi = case["refund_prediction"][k]
            assert lo <= case["samples"]["refund"][k]["other_ticks"] <= hi


def test_held_refund_and_inserted_wait_do_not_train():
    _, rows = json.loads(gzip.decompress((ticks.BASE / "returns.json.gz").read_bytes()))
    data = rows[:6]
    before = ticks.panel(data)
    outward, refund = data[1][-1][0]
    outward[0][1].insert(0, 0)
    refund[0][1].insert(0, 1)
    after = ticks.panel(data)
    assert before["refund_prediction"] == after["refund_prediction"]
    assert before["missed"] == after["missed"]
    assert before["samples"]["refund"] != after["samples"]["refund"]
    assert before["joint_waits"] + 1 == after["joint_waits"]
