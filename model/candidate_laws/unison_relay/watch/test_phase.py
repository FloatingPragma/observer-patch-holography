"""Audits of the carrier chronology and the phase retrieval on real brackets."""

import json
from unittest.mock import patch
import pytest
from ..echo.test_echo import compare
from . import phase_test as phase, runs


def test_phase():
    raw = runs.brackets()
    with patch.object(runs, "brackets", return_value=raw):
        result = phase.report()
    compare(result, json.loads(phase.OUT.read_bytes()))
    for row in result["estimates"]:
        p = row["path"]
        n = p["write"] - 1
        assert p["collision"] == 21 and p["J"] == p["C"] == -n
        assert (p["D"]["origin"], p["D"]["detector"], p["D"]["M"]) == (11, 5, n)
        assert (p["V"]["origin"], p["V"]["detector"], p["V"]["M"]) == (1, 15, -n)
        assert row["phase"][0] < p["D"]["delta"] < row["phase"][1]
        assert len(row["forecasts"]) == 6
        # Exchange the measured polarity labels. The phase must reverse.
        first = {(q, j): raw[n + 1, -q, j] for q in (-1, 0, 1) for j in (0, 1)}
        factor, _, _ = phase.infer(first)
        assert factor.arg().contains(-p["D"]["delta"])
        # A neutral reference repeated for both polarities cannot supply a phase.
        with pytest.raises(ValueError, match="unresolved"):
            phase.infer({(q, j): first[0, j] for q, j in first})
        # An erroneous opposite-setting label must fail the holdout comparison.
        bad = dict(raw)
        bad[n + 1, 0, 2] = raw[n + 1, 0, 3]
        with pytest.raises(ValueError, match="withheld"):
            phase.check(n + 1, bad, p)
