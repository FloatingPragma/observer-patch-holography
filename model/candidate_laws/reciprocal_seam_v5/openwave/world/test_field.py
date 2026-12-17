"""Compare distinct detectors, a spoiled calibration and all binary thresholds."""

import json
from pathlib import Path

import numpy as np
import pytest

from . import field, metric, pairs
from .frames import read

RECEIPT = json.loads(Path(field.__file__).with_suffix(".json").read_bytes())


def recover(arm, record):
    report = record["count_two_pair_rates"]

    def table(name):
        return {(a, b): p for a, b, p in report[name]}

    return pairs.recover(arm, table("E3_E4"), table("E3_E5"), *report["E4_E5_01_12"])


def test_independent_sharp_detector():
    run = field.report()
    for arm in ("N", "P"):
        got = run.pop(arm)
        old = RECEIPT[arm]
        for k in got:
            if k == "count_two_pair_rates":
                for p in old[k]:
                    np.testing.assert_allclose(got[k][p], old[k][p], atol=1e-12, rtol=0)
            else:
                np.testing.assert_allclose(
                    got[k], old[k], atol=1 if k != "E4_below" else 0, rtol=0
                )
    assert run == {k: v for k, v in RECEIPT.items() if k not in ("N", "P")}


@pytest.mark.parametrize("arm", ["N", "P"])
def test_forecast_from_saved_pairs(arm):
    rec = RECEIPT[arm]
    decoded = recover(arm, rec)
    unit = RECEIPT["unit"]
    assert set(decoded) == set(pairs.support(arm))
    assert abs(sum(decoded.values()) - 1) < 1e-12
    # The electric price entering the metric control comes from this
    # same field, within the earlier histogram's rounding allowance.
    price, error = metric.source(arm)
    value = sum(p * m**2 / 108 for (_, m, _), p in decoded.items())
    assert abs(value - float(price)) <= float(error)
    assert rec["E4_below"] == sorted({m for _, m, _ in decoded})[1:]
    assert len(rec["E4_below"]) == 5
    means = [field.forecast(decoded, t) * unit for t in rec["E4_below"]]
    np.testing.assert_allclose(means, rec["observed"], atol=1, rtol=0)
    assert rec["predicted"] == rec["observed"]
    assert abs(field.forecast(decoded, 999) * unit - rec["unmarked"]) < 1
    assert min(abs(y - rec["unmarked"]) for y in means) > 400000

    # Independent, older profile used a three-cut table read from stock labels.
    old = read("row_14/profile.json")[arm]
    for l, a, b, p, *_ in old["bins"]:
        assert abs(decoded[l, l + a, l + a + b] * unit - p) < 1
    assert rec["observed"][rec["E4_below"].index(0)] == old["centre_t0_to_4"][3][2]
    np.testing.assert_allclose(rec["shells"], old["shell"], rtol=0, atol=1)
    rings = field.shells(np.array(rec["mean_cuts_thirds"]), RECEIPT["radii"])
    np.testing.assert_allclose(rings, rec["shells"], rtol=0, atol=1.5)
    changes = rec["unmarked_changes_tv"]
    assert len(changes) == 8 and all(j - i > 1 and tv > 0 for i, j, tv in changes)
    assert next(tv for i, j, tv in changes if (i, j) == (2, 4)) > 6_000_000


def test_controls():
    with pytest.raises(ValueError, match="boundaries"):
        field.shells([0] * 9, [1, 3, 2, 4, 0, 1, 2, 3, 4, 5])
    with pytest.raises(ValueError, match="Single-cut"):
        field.differences(
            np.array([[1] * 9, [2] * 9]), np.array([0, 1]), np.array([1, 0])
        )
    with pytest.raises(ValueError, match="inventory|Inconsistent"):
        recover("P", RECEIPT["N"])
