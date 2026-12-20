"""Check the finite loop obstruction and alternatives on both routes."""

import json
import numpy as np
import pytest
from . import loop_read as R, loops as L


def test_energy_and_independent_penalty():
    raw = R.report()
    saved = json.loads((L.A.HERE / "loop_read.json").read_bytes())
    assert raw["receipt"] == saved["receipt"]
    assert len(raw["trials"]) == L.N
    for trial, expected in zip(raw["trials"], saved["trials"], strict=True):
        assert trial["least_singular"] > 0.006
        for name, row in trial["routes"].items():
            for key, value in row.items():
                np.testing.assert_allclose(
                    value, expected["routes"][name][key], atol=1e-10, rtol=0
                )
            k = np.array(row["circulation"])

            def gap(x):
                return 1 - np.cos(x) - x * np.sin(x) / 2

            direct = (6 / 25) * sum(3 * gap(k / 9) + 2 * gap(-k / 6))
            np.testing.assert_allclose(row["corrected"], direct, atol=1e-11)
            if name != "idle":
                assert row["corrected"] > 0.005 and row["potential"] > 0.3
                assert row["second_gap"] + row["second_error"] < -0.37
            else:
                assert abs(row["second_gap"]) < 1e-10 and not np.any(k)


def test_reject_inconsistent_circulation():
    rows = dict(L.load())
    x = (
        rows[0, "short", 1][1]["rate"][1]
        - rows[0, "idle", 1][1]["rate"][1]
        + [3, 0, 2, 0]
    )
    R.rate_meter(x)
    x[0, 3] *= -1
    with pytest.raises(AssertionError):
        R.rate_meter(x)
    x[0, 1] = 4
    with pytest.raises(ValueError):
        R.rate_meter(x)
