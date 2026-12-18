"""Verify the observed scores independently of the field instrument's KL recursion."""
import json
from pathlib import Path

import numpy as np
import pytest

from model.candidate_laws.unison.round_screen.spectra import likelihood as ll
from model.candidate_laws.unison.test_record_law import dense_law


def test_each_filter_matches_dense_conditional_probabilities():
    rng = np.random.default_rng(491)
    k = np.array([0.11, 1.47, 2.33, 2.56])
    y = rng.normal(size=(6, 3, 4))
    force = rng.normal(size=(6, 4))
    residual, density = ll.innovations(k, 1.7, y, force)
    alt = ll.record_law.rotation(ll.field.frequencies(1.7, len(k)))
    laws = ((-k / 6, np.full_like(k, 1/3)), alt, (0*k, 0*k))
    for i, (kick, drift) in enumerate(laws):
        for j in range(len(k)):
            mu, cov = dense_law(k[j], ll.bands.S, force[:, j], kick[j], drift[j])
            chol = np.linalg.cholesky(cov)
            z = np.linalg.solve(chol, y[:, :, j].ravel() - mu)
            terms = -(z**2 + np.log(2*np.pi)) / 2 - np.log(np.diag(chol))
            np.testing.assert_allclose(residual[i, :, :, j].ravel(), z, atol=1e-12)
            np.testing.assert_allclose(density[i, :, :, j].ravel(), terms, atol=1e-12)


def test_only_past_updates_predictions():
    rng = np.random.default_rng(340)
    k = np.array([0.73])
    y = rng.normal(size=(40, 3, 1))
    force = rng.normal(size=(40, 1))
    first = ll.innovations(k, 2, y, force)
    y[32, 2] += 31
    second = ll.innovations(k, 2, y, force)
    assert not np.array_equal(first[0][:, 33:], second[0][:, 33:])
    for a, b in zip(first, second):
        np.testing.assert_array_equal(a[:, :32], b[:, :32])
        np.testing.assert_array_equal(a[:, 32, :2], b[:, 32, :2])
    with pytest.raises(ValueError):
        ll.innovations(k, 2, y[:-1], force)


def test_delivered_series_prefix():
    log, tape, receipt = ll.receive.both("series")
    sphere = ll.bands.chart(log["faces"])
    result = ll.score(log, tape, (sphere, ll.bands.modes(sphere)), sphere.radius, 96)
    previous = json.loads((Path(ll.field.__file__).parent / "series.json").read_text())["active"]
    assert receipt["first"] == previous["receipts"]["home"]
    rows = [r for r in previous["quiet"]["rows"] if r["passes"] == [96]]
    assert len(rows) == 5
    for row, expected in zip(result["all"], rows, strict=True):
        assert row["reports"] == expected["reports"]
        for lhs, rhs in (("round", "wave"), ("frozen", "frozen")):
            assert row[lhs]["log_arc_over"] == pytest.approx(expected[rhs]["log_ratio"], abs=1e-8)
        assert row["diagnostics"]["arc"]["chi2"] == pytest.approx(expected["source_chi2"])


def test_continuation_and_coverage():
    result = json.loads(Path(ll.__file__).with_suffix(".json").read_text())
    assert len(result["panels"]) == 9
    for row in result["panels"]:
        assert len({r["active_sha256"] for r in row["receipts"].values()}) == 1
        blocks = row["windows"]
        for j, score in enumerate(blocks["all"]):
            assert score["reports"] == 3 * (j+1)**2 * row["scored"]
            for key in ("round", "frozen"):
                value = score[key]["log_arc_over"]
                sub = [blocks[b][j][key]["log_arc_over"] for b in ("first_32", "continuation")]
                # Frozen controls after a launch exceed a billion nats.
                # Allow double-precision rounding from different summation orders.
                assert sum(sub) == pytest.approx(value, rel=1e-13, abs=1e-10)
                assert sum(score[key]["by_stroke"].values()) == pytest.approx(
                    value, rel=1e-13, abs=1e-10)
