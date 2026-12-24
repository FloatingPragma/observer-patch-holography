"""Check the settlement bound, local licenses and two independent price reads."""

from itertools import product
import json
import math
from pathlib import Path

import numpy as np
import pytest

from ....chime import sphere
from ....unison import observer
from .. import run, work_packets
from ..test_paired import deposited
from . import calibrate, read, rule, terminal, transfer


def test_last_contacts():
    rows = json.loads(Path(__file__).with_name("terminal.json").read_bytes())
    assert set(rows) == {f"L{l}-{seed}" for l, seed in terminal.QUIET}
    limits = []
    for key, row in rows.items():
        r, d = row["last"], row["excess"]
        if key.startswith("L2"):
            limits.append(terminal.bound(r, d, 10000))
    assert len(limits) == 12
    assert max(limits) == 10000 / (2**25)
    assert min(limits) == 10000 / (2**57)
    assert terminal.bound(12, 13, 1) == 1
    for o, price in product(np.linspace(-28, 28, 101), (0, 0.25, 1, 2)):
        # Creation has two disjoint sign events. Loss has at most one.
        for h in (1, -1):
            rates = [
                0.5 * math.exp(-max(0, 1 + s * o + 6 * price * h) / 3) for s in (-1, 1)
            ]
            failure = sum(rates) if h == 1 else 1 - max(rates)
            assert failure >= terminal.failure_floor(price) - 1e-14


def test_licenses():
    # Exhaust all one-contact histories with both signs forced favorable.
    layer = [np.array([[0, 0, 1, 0, 0]]).T]
    for a, b, word in product(range(3), range(3), range(81)):
        previous = np.array([word])
        gains = set()
        for z in (-6.0, 6.0):
            loads = np.array([a, b])
            rule.replay(loads, layer, [z], [-z], previous, 0)
            assert sum(loads) == a + b
            gains.add(loads[0] - a)
        if a != b:
            expected = np.sign(b - a)
        elif a == 1 and word % 9 == 4 and abs(word // 27 - word // 9 % 3) == 2:
            expected = word // 27 - 1
        else:
            expected = 0
        assert gains == {0, expected}


@pytest.mark.parametrize("kind", [-1, 1])
def test_interval_inverts_direct_tests(kind):
    o, z = np.meshgrid(np.linspace(-8, 8, 21), np.linspace(-5, 5, 21))
    tail = np.vectorize(math.erfc)(z / math.sqrt(6))

    def moves(price):
        return tail < np.exp(-np.maximum(0, 1 + o + 6 * kind * price) / 3)

    for price in (-1, 0, 0.25, 1):
        chosen = moves(price)
        lo, hi = read.interval(kind, o, z, chosen)
        assert lo < price < hi
        for p in (lo - 1e-7, lo + 1e-7, hi - 1e-7, hi + 1e-7):
            assert np.array_equal(moves(p), chosen) == (lo < p < hi)
    assert read.interval(
        kind, np.array([1.0]), np.array([-2.0]), np.array([False])
    ) == [None, None]


def test_meter_and_reused_errors():
    g = np.array([[1.0, -1.0], [1.0, 0.0], [-1.0, 1.0], [0.0, 1.0]])
    z = np.arange(4).reshape(4, 1) / 7
    B = np.array([[0.4], [-0.4]])
    c = np.cumsum(g - z @ B.T, axis=0)
    out = read.check_meter(g, c, z, B)
    assert out["total"] == pytest.approx(out["count"]) == 4
    # Propagate each meter error separately.
    var = 0
    for a, sigma2 in ((z, 39 / 25), (c, 3)):
        for i in np.ndindex(a.shape):
            a[i] += 1
            var += sigma2 * (read.check_meter(g, c, z, B)["total"] - 4) ** 2
            a[i] -= 1
    assert out["variance"] == pytest.approx(var)


def test_inbox_and_wrong_setting():
    log, tape, book = run.settle(1, 321001, "spindle", "return")
    items = list(observer.packets(log, tape, book))
    rx = rule.Reaction(0)
    info, data, signs, _ = work_packets.unpack(items[::-1], reactions=rx)
    assert terminal.count(info)["writes"] == 27
    assert read.measure(info, data, signs)["loss"]["moves"] == log["strict_repairs"]
    with pytest.raises(ValueError, match="Wrong reaction"):
        work_packets.unpack(items, reactions=rule.Reaction(0.25))
    with pytest.raises(ValueError, match="support"):
        sphere.verify(log)
    with pytest.raises(ValueError, match="stopping"):
        rx.certify(dict(log, stop_flags=[3] * (log["passes"] + 1)))
    with pytest.raises(ValueError, match="priorities"):
        rx.certify(dict(log, ballots=list(reversed(log["ballots"]))))


def test_both_arms_and_hands():
    deposits = {h: deposited(h) for h in run.HANDS}
    rows = {}
    for (level, seed), label in product(rule.BOOKINGS, rule.PRICES):
        a, b = [d[f"L{level}-{seed}-{h}-{label}"] for h, d in deposits.items()]
        assert a["result"] == b["result"]
        for name in ("home.json", "pass.npz"):
            assert a["files"][name] == b["files"][name]
        rows[f"L{level}-{seed}-{label}"] = a["result"]
    stats = read.combine(rows)
    for label, price in rule.PRICES.items():
        result = stats[label]
        for tag in ("loss", "creation"):
            cell = result[tag]
            assert min(cell["advantage"]) > 0
            lo, hi = cell["limits"]
            assert lo < price < hi and not lo < 0.25 - price < hi
            lower, _, upper = cell["gain"]
            assert lower < 1 < upper
            assert (lower <= 0) == (tag == "creation" and price == 0.25)
        assert result["loss"]["moves"] - result["creation"]["moves"] == 188
    assert rows["L1-323001-return"] == rows["L1-323001-test"]


def test_hidden_meter_calibration():
    # Generate decisions on a grid solely to check algebraic inversion.
    cases = []
    for kind, r, o in product(
        (0, -1), np.linspace(0.1, 2.1, 14), np.linspace(-2, 6, 30)
    ):
        cases.append([kind, r, o, 3 * r - o > 1 + 1.5 * kind])
    train = np.array(cases)
    box = calibrate.calibrate(train)
    for key, value in (
        ("inverse_slope", 3),
        ("loss", -0.5),
        ("ordinary", 1),
        ("opposite", 2.5),
    ):
        lo, hi = box[key]
        assert lo <= value <= hi
    with pytest.raises(ValueError, match="only"):
        calibrate.calibrate(np.vstack((train, [1, 1, 1, 0])))
    with pytest.raises(ValueError, match="Contradictory"):
        calibrate.slope_range(np.array([[0, 1, 2, 1], [0, 1, 1, 0]]))
    with pytest.raises(ValueError, match="Both choices"):
        calibrate.slope_range(np.array([[0, 1, 2, 1]]))


def test_frozen_calibration_and_each_fresh_receipt():
    a, b = deposited("spindle"), deposited("loom")
    rows = {}
    for level, seed in rule.TRANSFER:
        for label in rule.PRICES:
            x, y = (
                a[f"L{level}-{seed}-spindle-{label}"],
                b[f"L{level}-{seed}-loom-{label}"],
            )
            assert x["result"] == y["result"]
            assert x["files"]["pass.npz"] == y["files"]["pass.npz"]
            rows[f"L{level}-{seed}-{label}"] = x["result"]
    for label in rule.PRICES:
        trials = [r for key, r in rows.items() if key.endswith("-" + label)]
        assert all(t["calibration"] == trials[0]["calibration"] for t in trials)
        scores = transfer.totals(rows, label)
        assert scores["opposite"]["wrong"] == 0
        if label == "return":
            assert scores["ordinary"]["correct"] == 117
            assert scores["loss"]["wrong"] == 0
        else:
            assert scores["opposite"] == dict(correct=88, wrong=0, abstain=5)
            assert scores["ordinary"]["wrong"] == 17
            assert scores["loss"]["wrong"] == 31
