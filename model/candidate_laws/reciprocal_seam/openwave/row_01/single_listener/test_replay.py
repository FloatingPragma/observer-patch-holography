"""A timed field detector with the material receipts held back."""

from fractions import Fraction as F
from hashlib import sha256
import json

import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_01.single_listener import (
    replay as r,
)

record = json.loads((r.HERE / "record.json").read_bytes())
chart, arms = record["chart"], record["arms"]
calibration = tuple(r.timed(arms[name]) for name in ("parentAH", "parentOut"))


def test_reference_and_blind_inversion():
    assert record["route_sha256"] == sha256(r.ROUTE.read_bytes()).hexdigest()
    assert chart["faces"] == 9 and len(chart["right"]) == 68
    assert calibration == (
        (-F(1, 3), -F(13, 18), -F(137, 162)),
        (0, F(1, 3), F(13, 18)),
    )
    with pytest.raises(ValueError, match="blind"):
        r.recover([0, 0, 0], calibration[::-1])
    for trial in ((F(3, 7), -F(5, 17), F(13, 3)), (0, 0, F(5, 11))):
        a, b, c = r.trace(chart, trial)
        assert (-9 * a, 9 * b - 39 * a / 2, 9 * c - 39 * b / 2 + 233 * a / 12) == trial
        for gain in (1, -F(17, 13)):
            h, j = ([v * gain for v in row] for row in calibration)
            assert (
                tuple(3 * x for x in r.recover([gain * a, gain * b, gain * c], (h, j)))
                == trial
            )


def test_tied_histories_and_missing_return():
    products = arms["orders"]
    assert {p["coin"] for p in products} == {0, 1}
    for coin in (0, 1):
        pair = [p for p in products if p["coin"] == coin]
        assert len(pair) == 2
        for arm, name in zip(pair, ["parentAH", "parentAB"], strict=True):
            assert r.timed(arm) == r.timed(arms[name])
            assert arm["snapshots"] != arms[name]["snapshots"]
            assert arm["snapshots"][0] == arm["snapshots"][-1]
    last = r.timed(record["controls"]["noReturn"])
    assert last == calibration[1]
    assert r.timed(arms["parentAB"]) == (0, F(1, 3), F(7, 18))
    assert r.recover(last, calibration) == (0, 1, 0)


def test_split_and_imitation():
    controls = record["controls"]
    assert all(
        r.timed(v) == (-F(1, 6), -F(7, 36), -F(37, 162)) for v in controls["half"]
    )
    rival = controls["changedTotal"]
    assert rival["beforeWait"] == arms["parentOut"]["beforeWait"]
    assert r.recover(r.timed(rival), calibration) == (F(1, 3), F(4, 3), -F(4, 3))
    for name in ("half", "quarter", "overshoot"):
        for arm in controls[name]:
            assert not arm["endpoint"] and arm["parentTotal"] and arm["returned"]
            x, y, z = r.recover(r.timed(arm), calibration)
            assert y == -z and x + y == 1
            assert tuple(
                x * v + y * w for v, w in zip(calibration[0], r.timed(arms["parentAB"]))
            ) == r.timed(arm)


def test_reject_corrupted_detector():
    broken = json.loads((r.HERE / "record.json").read_bytes())
    broken["arms"]["orders"][0]["timed"][2] = "0"
    with pytest.raises(ValueError, match="field prediction"):
        r.check_arms(broken, broken)
