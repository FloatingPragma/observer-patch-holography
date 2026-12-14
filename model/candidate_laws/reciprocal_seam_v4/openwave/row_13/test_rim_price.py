"""One-site amplitudes, excluded translations and a conserving countercontrol."""

import json
from pathlib import Path

import numpy as np
import pytest

from . import rim_price as m


def record(path):
    return json.loads(Path(m.__file__).with_name(path).read_bytes())


DATA = record("rim_price.json")


def test_all_holders():
    assert DATA["source"] == m.source()
    assert DATA["unit"] == 10**9
    for name, minimum in (("N", 24_000_000), ("P", 12_000_000)):
        for stop in DATA[name]:
            assert len(stop) == 10
            assert np.all(abs(np.sum(stop, axis=0) - 10**9) <= 5)
            for a, b, c, d in stop:
                assert min(a, b, c, d) > 0
                assert (2 * c - a - b) ** 2 + (2 * d - a - b) ** 2 > (
                    2 * minimum + 120000
                ) ** 2
        assert len(DATA[name]) == 4


def test_no_common_translation():
    neutral = record("steady_floor.json")["duration"]
    positive = DATA["P_uniform"]
    assert (
        positive[:5]
        == json.loads(Path(m.f.m.c.__file__).with_suffix(".json").read_bytes())[
            "prices"
        ]
    )
    assert neutral[4] > 4115000000 and positive[7] > 4233400000
    for name, prices, margin in (("N", neutral[:4], 897), ("P", positive[:7], 1108)):
        extra = record("slot_floor.json")[name]
        known = list(prices)
        for row in extra[: 3 if name == "N" else 1]:
            assert row["lines"] == 1
            assert 80 * (row["residual_max_pico"] + 110) < 0.39 * row["chord_min_nano"]
            known.append(1000 * row["price_min_micro"])
        # Remainder of the complementary sector, with the same 80r allowance.
        for row in extra[3 if name == "N" else 1 :]:
            assert row["price_min_micro"] - 80000 * (
                row["residual_max_pico"] + 110
            ) / row["chord_min_nano"] > (3925000 if name == "N" else 5000000)
        known.sort()
        gap = known[1] - known[0]
        cutoff = 3925000000 if name == "N" else 4233000000
        err = 400000
        assert cutoff - known[0] - err > margin * 1000000
        for i, source in enumerate(known[1:], 1):
            if source - known[0] - 2 * err > margin * 1000000:
                continue
            assert source + gap + 3 * err < cutoff
            assert all(
                abs(target - source - gap) > 4 * err for target in known[i + 1 :]
            )


def test_error_margins_by_line():
    # Synthetic uncertainty perturbations on a spectrum with a separated tail.
    prefix = np.array(DATA["P_uniform"]) / DATA["unit"]
    p = np.concatenate((prefix, np.full(4200 - len(prefix), 5.0)))
    ratio = np.full(len(p), 1e-7)
    ratio[-1] = 0.0005
    assert m.high(p, ratio) == DATA["P_uniform"]
    for i, err in ((0, 6e-6), (7, 2e-5), (4199, 0.0011)):
        wrong = ratio.copy()
        wrong[i] = err
        with pytest.raises(AssertionError):
            m.high(p, wrong)


def test_translated_copy_control():
    # Same passive vacancy question on both flags. A translated pair can transfer.
    prices = np.array([0, 1, 3, 4])
    transfer = np.kron([[0, 0], [1, 0]], np.eye(2))
    vacancy = np.kron(np.eye(2), np.ones((2, 2)) / 2)
    assert np.array_equal(vacancy @ transfer, transfer @ vacancy)
    assert np.array_equal((prices[:, None] - prices) * transfer, 3 * transfer)
    k = np.kron(transfer, [[0, 1], [0, 0]])
    swap = np.eye(8) - (k - k.T).T @ (k - k.T) + k + k.T
    total = np.repeat(prices, 2) + np.tile([0, 3], 4)
    assert np.array_equal(swap @ swap, np.eye(8))
    assert np.array_equal(swap * total, total[:, None] * swap)
    assert np.array_equal(swap[:, [1, 3]], np.eye(8)[:, [4, 6]])


def test_split_prices_and_measured_retention():
    for margin, any_cut, gap, p, q in (
        (897, 362, 33, 572, 867),
        (1108, 408, 28, 655, 1076),
    ):
        assert margin * (1000 - any_cut) > 1000 * p
        assert margin * (1000 - gap) > 1000 * q
