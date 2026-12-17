from copy import deepcopy

import numpy as np
import pytest

from . import pace_frame as f
from . import pace_track as t


def test_witness_in_both_surveys_without_a_palette():
    result = f.run()
    survey = f.read()
    assert result["third_singular_lower"] > 0.220
    assert result["fourth_singular_upper"] < 0.0174
    for q, stored in zip(result["panels"], t.load("pace_frame")["panels"], strict=True):
        assert (
            q["grid"] == stored["grid"]
            and q["metric_numerator"] == stored["metric_numerator"]
        )
        X = np.asarray(q["positions"])
        assert len(q["held_forecast_and_measurement"]) == 3
        s = np.linalg.svd(X - X.mean(0), compute_uv=False)
        assert s[-1] ** 2 > 0.049
        for p in survey["panels"]:
            d = np.array(f.measured(survey, p), dtype=float)
            err = abs((np.linalg.norm(X[:, None] - X[None, :], axis=-1) ** 2) - d)
            assert err.max() < 0.000026
    assert result["common"]["max_vector_discrepancy"] < 3.1e-5


def test_held_range_cannot_determine_its_own_prediction():
    data = f.read()
    for p in data["panels"]:
        p = deepcopy(p)
        q = p["anchors"]
        old = f.propose(f.measured(data, p), q)
        k = next(
            k for k, (i, j) in enumerate(data["pairs"]) if i not in q and j not in q
        )
        p["range_counts"][k] += 10**9
        assert old == f.propose(f.measured(data, p), q)
        with pytest.raises(ValueError, match="rejects"):
            f.frame(data, p)


def test_a_fourth_small_coordinate_is_indistinguishable():
    # This is a control against inferring exact dimension from finite counts.
    data = f.read()
    X = np.asarray(t.load("pace_frame")["panels"][0]["positions"])
    X = np.column_stack([X, np.eye(7)[:, 3] * 0.005])
    s = np.linalg.svd(X - X.mean(0), compute_uv=False)
    assert 0.001 < s[-1] < 0.0174
    for p in data["panels"]:
        d = np.array(f.measured(data, p), dtype=float)
        assert (
            abs((np.linalg.norm(X[:, None] - X[None, :], axis=-1) ** 2) - d).max()
            < f.cell.errors(data)[0]
        )
    X[:, -1] *= 10
    assert (
        abs((np.linalg.norm(X[:, None] - X[None, :], axis=-1) ** 2) - d).max() > 0.001
    )
