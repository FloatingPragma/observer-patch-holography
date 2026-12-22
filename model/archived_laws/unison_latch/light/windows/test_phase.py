"""Measured source phases and a held-out detector on the L1 late tapes."""

import json

import numpy as np
import pytest

from . import phase


@pytest.fixture(scope="module")
def rows():
    report = phase.report()
    saved = json.loads(phase.OUTPUT.read_text())
    assert report["receipts"] == saved["receipts"]
    keys = [(r["seed"], r["edge"]) for r in report["rows"]]
    assert keys == [
        (202612900 + s, e)
        for s, e in [(3, 68), (4, 69), (5, 68), (6, 77), (7, 64), (7, 68)]
    ]
    for row, ref in zip(report["rows"], saved["rows"], strict=True):
        for key in ("seed", "edge", "direct_changes", "gain_change"):
            assert row[key] == ref[key]
        for key in ("observed", "predicted", "decoded_gain_changes"):
            np.testing.assert_allclose(row[key], ref[key], atol=1e-11, rtol=0)
    return report["rows"]


def test_two_endpoint_estimates_and_phase_control(rows):
    for row in rows:
        assert abs(row["gain_change"]) == 1
        assert len(row["decoded_gain_changes"]) == 2
        np.testing.assert_allclose(
            row["decoded_gain_changes"], row["gain_change"], atol=1e-11, rtol=0
        )
        for p in row["source_phase"]:
            assert abs(abs(p["half_determinant_change"]) - 1 / 6) < 1e-11
            assert abs(p["midpoint_real"]) < 1e-11
            assert abs(p["modulus_change"]) < 1e-11
    with pytest.raises(ValueError):
        phase.gain_from_phase(0j, 0.0, 1)


def test_actual_bridges_and_independent_amplitude_changes(rows):
    clean = [r for r in rows if not r["direct_changes"]]
    assert len(clean) == 4
    first = clean[0]
    assert first["source_homes"] == [13, 15]
    assert first["source_signs"] == [[0, 0], [-1, 0]]
    assert first["endpoints"] == [14, 39]
    assert [b["bridge"] for r in clean for b in r["bridges"]] == [61, 63, 60, 61, 63]
    for row in clean:
        assert row["max_error"] < 1e-11
        assert row["reversed_error"] > 0.03
        for b in row["bridges"]:
            assert b["gains"] == [[0, 0], [0, 0]]
            assert abs(b["predicted_close_change"] - b["close_change"]) < 1e-11
        p = row["target_phase"]
        assert min(abs(p[k]) for k in ("midpoint_real", "modulus_change")) > 0.0002


def test_changed_incident_gains_break_forecast(rows):
    contaminated = [r for r in rows if r["direct_changes"]]
    assert [r["direct_changes"] for r in contaminated] == [[61], [5, 63]]
    for row in contaminated:
        assert row["max_error"] > 0.25
        assert any(
            abs(b["predicted_close_change"] - b["close_change"]) > 0.8
            for b in row["bridges"]
        )
