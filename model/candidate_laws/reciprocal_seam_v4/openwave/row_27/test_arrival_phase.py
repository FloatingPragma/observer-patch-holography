"""Heisenberg proof on every six-holder column and separate instrumental checks."""

import json

import numpy as np
import pytest

from . import arrival_phase as a


def swap(i, j):
    order = list(range(6))
    order[i], order[j] = j, i
    return np.eye(64).reshape((2,) * 6 + (64,)).transpose(order + [6]).reshape(64, 64)


def test_probability_operators_every_column_including_coherences():
    eye = np.eye(64)
    after = (eye + 1j * swap(0, 1)) @ (eye + 1j * swap(4, 5)) / (1 + 1j) ** 2
    p = sum((eye - swap(i, j)) / 2 for i, j in ((1, 3), (1, 4), (3, 4)))
    np.testing.assert_array_equal(p @ p, 1.5 * p)
    minus = after.conj().T @ p @ after / 32
    for phase, late in ((1, eye / 8 - minus), (-1, minus)):
        early = a.histories(phase)
        np.testing.assert_array_equal(early[[0, 2]], 0)
        np.testing.assert_array_equal(early[1], eye / 8)
        np.testing.assert_array_equal(early[3], late)
        delayed = a.histories(phase, 2)
        np.testing.assert_array_equal(delayed[:3], 0)
        np.testing.assert_array_equal(delayed[3], eye / 8)


def test_receipt_against_independent_mark_moments():
    saved = json.loads(a.OUT.read_text())
    observed = a.report()
    assert [saved[k] for k in ("sender", "receiver", "sweep")] == [1542, 1544, 360]
    for trial, other in zip(saved["trials"], observed["trials"], strict=True):
        shift = trial["shift"]
        assert shift == other["shift"]
        if shift is not None:
            indices, g = a.solo.d.source(1 / 80, ((shift, 1),))
            energy = a.solo.d.signs(indices, g)[1]
            assert abs(trial["energy"] - energy) < 1e-8
        np.testing.assert_allclose(trial["odd"], other["odd"], atol=1e-13, rtol=0)
        for record, new in zip(trial["records"], other["records"], strict=True):
            for key, val in record.items():
                np.testing.assert_allclose(val, new[key], atol=1e-9, rtol=0)
            alpha = record["delay"]
            p, r = record["first_plus"], record["first_minus"]
            assert sum(p) == pytest.approx(1)
            assert sum(r) == pytest.approx(1)
            assert p[1] == r[1] == pytest.approx((1 - alpha) / 8)
            assert r[3] == pytest.approx(
                alpha / 8 + (1 - alpha) * sum(trial["odd"]) / 32
            )
            assert p[3] + r[3] == pytest.approx((1 + alpha) / 8)
    _, centre, shifted = saved["trials"]
    assert shifted["energy"] / centre["energy"] == pytest.approx(81 / 80)
    late = [row["records"][0]["first_minus"][3] for row in (centre, shifted)]
    assert late[0] - late[1] > 8e-5


def test_unknown_losses_and_false_delay():
    for trial in a.report()["trials"]:
        for record in trial["records"]:
            p, r = record["first_plus"], record["first_minus"]
            early, plus, minus = np.array([p[1], p[3], r[3]]) / 3
            assert a.clock(early, plus, minus) == pytest.approx(record["delay"])
            assert a.calibrated(plus, minus, trial["odd"]) == pytest.approx(
                record["delay"]
            )
            if not record["delay"]:
                # Hide 40% of the early reports only. Every first hit still stops.
                assert a.clock(early * 0.6, plus, minus) == pytest.approx(0.25)
                assert a.calibrated(plus, minus, trial["odd"]) == pytest.approx(0)


def test_equal_tap_laws_different_arrival_probabilities():
    saved = json.loads(a.OUT.read_text())["loads"]
    idx, g = a.solo.d.source(1 / 80, ((0, 1),))
    marks = a.solo.d.marks
    stops = np.arange(marks.guide.HORIZON + 1)
    unit = a.solo.packet(idx, g, 360)
    signs = []
    for row, replay in zip(saved, a.reciprocal_loads(), strict=True):
        for key, value in row.items():
            assert replay[key] == pytest.approx(value, rel=1e-12, abs=1e-13)
        scaled = g * np.sqrt(row["load"])
        c, mean = marks.launch(idx, scaled, stops, marks.blank())
        assert c == pytest.approx(row["blank"], abs=1e-12, rel=0)
        signs.append(mean)
        assert abs(c * a.solo.d.signs(idx, scaled)[1] - row["weighted_mean"]) < 1e-8
        predicted = c * row["load"] * sum(a.spectator(unit, 1)) / 32
        early, plus, minus = (row[k] for k in ("early", "plus", "minus"))
        assert abs(minus - predicted) < 1e-14
        assert abs(early - 1 / 8) < 1e-14
        assert abs(plus + minus - early) < 1e-14
    np.testing.assert_allclose(*signs, atol=1e-13, rtol=0)
    low, high = saved
    assert abs(high["minus"] - 2 * low["minus"]) < 1e-14
    assert abs(high["weighted_mean"] - 2 * low["weighted_mean"]) < 1e-9
    assert high["minus"] - low["minus"] > 0.0012
