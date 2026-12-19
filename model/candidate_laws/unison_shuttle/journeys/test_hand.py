"""Offline checks of stationary hand selection, calibration and held signs."""

from hashlib import sha256
import json
from math import log

import numpy as np
import pytest

from .. import records
from . import audit_hand, hand, survey


def test_bundled_delivery():
    name = "shuttle/L2-119093/quiet"
    pin = json.loads((records.ROOT / "manifest.json").read_bytes())["cases"][name]
    info, tape, hands, receipts = records.receive(records.ROOT, name, pin)
    assert [r["receiver"] for r in receipts] == [0, 319]
    # Both implementations use the active delivery. No sign or closing
    # reading enters either forecast.
    inputs = {key: tape[key] for key in ("lab", "lo", "hi")}
    rows, fired, uniform = hand.forecast(info, inputs)
    segments, mask = audit_hand.segments(info)
    np.testing.assert_array_equal(mask, fired)
    np.testing.assert_array_equal(mask, np.abs(hands))
    assert len(segments) == len(rows) == 48
    data = dict(audit_hand.settings(info, inputs, segments))
    assert uniform == pytest.approx(np.mean([1 - x / 2 for x, _ in data.values()]))
    for (t, i, start), r in zip(segments, rows, strict=True):
        assert (t + 1, i, start + 1) == (r["label"], r["home"], r["first"])
        assert not mask[start:t, i].any() and (start == 0 or mask[start - 1, i])
        steps = [data[k, i] for k in range(start, t + 1)]
        np.testing.assert_allclose(r["x"], [x for x, _ in steps], rtol=0, atol=1e-14)
        np.testing.assert_allclose(
            r["p"], audit_hand.predict(i, steps, uniform), rtol=0, atol=1e-13
        )
        r["sign"] = int(hands[t, i])
    check_scores(rows, hand.score(rows))


def test_exposure_uses_only_previous_eight_local_openings():
    sides = np.array([1, 3, 4])
    y = np.full((16, 6), np.nan)
    y[3:11, sides] = 2.0
    # Current, future, earlier and nonincident values are deliberately invalid.
    inputs = {"lo": y + 1, "hi": y - 1}
    assert hand.exposure(inputs, sides, 0) == 0
    assert hand.exposure(inputs, sides, 11) == pytest.approx(1 / 4)
    for k in (3, 10):
        inputs["lo"][k, 1] += 2
        assert hand.exposure(inputs, sides, 11) > 1 / 4
        inputs["lo"][k, 1] -= 2
    assert hand.exposure({"lo": y * 0, "hi": y * 0}, sides, 11) == 0
    assert hand.exposure({"lo": y[3:], "hi": y[3:]}, sides, 1) == pytest.approx(1 / 4)


def check_scores(rows, expected):
    p = np.array([r["p"] for r in rows])
    signs = np.array([r["sign"] for r in rows])
    assert p.shape == (len(rows), 6) and set(signs) == {-1, 1}
    assert (signs > 0).sum() == expected["plus"]
    assert p[:, 0].sum() == pytest.approx(expected["expected"])
    for result in (hand.score(rows), audit_hand.statistics(p, signs)):
        for field in ("ratios", "kl", "tail"):
            np.testing.assert_allclose(
                result[field], expected[field], atol=1.0e-11, rtol=0
            )


def test_all_survey_readings_and_decisions():
    base = hand.HERE
    report = json.loads((base / "hand.json").read_bytes())
    assert (
        report["plan"]
        == sha256((base / "HAND_PLAN.md").read_bytes()).hexdigest()
        == "04b3c64a3fd2765b169311ca7a65b618dae7dff3c27bba85a7b3787f2e63d5d8"
    )
    raw = (base / "survey.json").read_bytes()
    assert report["survey"] == sha256(raw).hexdigest()
    assert report["alternatives"] == ["frozen", "half", "slow", "fast", "uniform"]
    assert report["threshold"] == log(25 / 0.01)
    expected = {
        "717002": (208, 223, 58, 79435, 0),
        "818010": (189, 207, 59, 18619, 0),
        "919006": (193, 211, 48, 39989, 0),
        "1020040": (192, 207, 52, 66059, 3),
        "1130007": (212, 230, 66, 145041, 17),
    }
    assert report["histories"].keys() == expected.keys()
    for key, record in report["histories"].items():
        assert record["manifest"] == json.loads(raw)["histories"][key]["manifest"]
        _, charge, trips = survey.load(key)
        visits = {
            (t, i) for trip in trips for t, i in enumerate(trip["homes"], trip["start"])
        }
        times = {t for t, _ in visits}
        rows = record["readings"]
        events = [(r["label"], r["home"]) for r in rows]
        assert sorted(set(events)) == events
        assert record["home0"] == sum(i == 0 for _, i in events) == 0
        assert record["on_route"] == len(visits.intersection(events)) == 0
        assert record["during"] == sum(t in times for t, _ in events)
        for r in rows:
            assert 1 <= r["first"] <= r["label"] <= len(charge)
            assert charge[r["label"] - 1, r["home"]] == 0
            assert len(r["x"]) == r["label"] - r["first"] + 1
            assert all(0 <= x < 1 for x in r["x"])
            if r["first"] == 1:
                assert r["x"][0] == 0
        exposure = np.concatenate([r["x"] for r in rows])
        assert record["uniform"] == pytest.approx(1 - exposure.mean() / 2)
        assert (
            len(rows),
            len(exposure),
            record["plus"],
            record["total_firings"],
            record["during"],
        ) == expected[key]
        check_scores(rows, record)
        assert record["tail"] >= 0.01 / 5
        ratios = np.array(record["ratios"])
        assert (ratios > report["threshold"]).tolist() == [
            True,
            key != "1130007",
            False,
            False,
            False,
        ]
        assert min(ratios) > -report["threshold"]
