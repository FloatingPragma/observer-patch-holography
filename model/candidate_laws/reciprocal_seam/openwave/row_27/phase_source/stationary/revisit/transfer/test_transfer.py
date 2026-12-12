"""Check two-filter elimination and independent delay controls."""

from fractions import Fraction as Q
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.revisit.transfer.whole import (
    survey,
    conv,
    all_lags,
)
from model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.revisit.transfer.compare import (
    compare,
)

HERE = Path(__file__).resolve().parent


def test_whole_traces():
    recorded = json.loads((HERE / "whole.json").read_text())
    result = survey()
    assert result == recorded and len(result["rows"]) == 6
    for row in result["rows"].values():
        assert row["disagreement"] < 5e-14
        assert row["lags"]["last"] == 44
        assert row["lags"]["native"] < 2.5e-8
        assert row["lags"]["last_control"] < 2.5e-8
        for trial, b in (("ordinary", 0), ("control", 0.25)):
            assert abs(row[trial]["b"] - b) < 3e-13
            assert row[trial]["radius"] < 5.4e-12
            assert row[trial]["held"] < 8e-14


def test_differences():
    stored = json.loads((HERE / "records.json").read_text())
    data = compare()
    assert data["sha256"] == stored["sha256"]
    for label, row in data["cases"].items():
        assert row["first"] == stored["cases"][label]["first"]
        for k in ("unaltered", "delayed"):
            for item, value in row[k].items():
                np.testing.assert_allclose(
                    value, stored["cases"][label][k][item], atol=1e-12, rtol=1e-9
                )
        assert row["disagreement"] < 5e-14
        assert (
            abs(row["unaltered"]["b"]) < 2e-7 and abs(row["delayed"]["b"] - 0.25) < 2e-7
        )


def test_arbitrary_current_and_unobservable_late_tap():
    j = [Q(i**2 - 2) for i in range(12)]
    g = [Q(0), Q(1), Q(-2)] + [Q(0)] * 9
    h = [Q(0)] * 3 + [Q(2), Q(1)] + [Q(0)] * 7
    x = conv(h, conv(g, j))
    y = conv(g, conv(h, j))
    assert x == y and x[4]
    assert all_lags(x, y, Q(0))["last"] == 7
    assert conv(x, [0] * 7 + [1] + [0] * 4)[-1] == x[4]
    assert not any(conv(x, [0] * 8 + [1] + [0] * 3))
