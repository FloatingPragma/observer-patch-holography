import numpy as np
import pytest

from .monitored import bank, run


def test_identical_presence_reports_can_leave_different_signed_states():
    # Keep both signs in four independent raw history bins. The signed
    # terminal meter detects the difference on this elementary two-tip input.
    dark = np.array([1, -1]) / np.sqrt(2)
    hit = np.outer(dark, dark)
    effects = np.stack((hit, np.eye(2) - hit))
    visits = [np.eye(2)] * 3
    shared = bank(dark, visits, effects, np.ones(2, dtype=int), 2)
    split = bank(dark, visits, effects, np.arange(2), 2)
    np.testing.assert_allclose(shared, [[0, 0], [0, 0], [0, 0], [1, 0]], atol=2e-15)
    np.testing.assert_allclose(split, [[.25, .25], [0, 0], [0, 0], [.25, .25]], atol=2e-15)


def test_original_start_transcripts_on_both_sources():
    result = run()
    assert result["exposures"] == (1, 7, 37, 150)
    assert result["cohorts"][-1] == {"strength": 0, "disposition": "inconclusive_clock"}
    assert 0 < result["commissioning_exhaustion"] < 1e-25
    for row in result["cohorts"][:-1]:
        for arm in row["transcripts"].values():
            records = np.asarray(arm["all_records"])
            assert records.shape == (arm["alphabet"]**3, 8)
            assert records.sum() + result["commissioning_exhaustion"] == pytest.approx(1, abs=2e-10)
        assert row["measured_floor"] > .99419
        native = row["transcripts"]["native"]["all_three"]
        assert sum(native) >= row["protected_weight"] - 2e-10
        assert native[-1] * 8 == pytest.approx(row["protected_weight"], abs=2e-10)
        assert row["transcripts"]["split"]["all_three"][-1] < .046
