"""Test the companion work by both ends of contact 8."""

from decimal import Decimal
import json
from math import isclose, pi, sin, sqrt

import pytest

from . import rest_binding as b


def test_receipt_and_local_prediction():
    def compare(x, y):
        if isinstance(x, dict):
            assert x.keys() == y.keys()
            for k in x:
                compare(x[k], y[k])
        elif isinstance(x, (list, tuple)):
            for u, v in zip(x, y, strict=True):
                compare(u, v)
        elif isinstance(x, float):
            assert isclose(x, y, rel_tol=1e-12, abs_tol=1e-12)
        else:
            assert x == y

    receipt = b.report()
    compare(receipt, json.loads(b.OUT.read_text()))
    native, joined, _ = (json.loads((b.HERE / k).read_bytes()) for k in b.INPUTS)
    c = native["stops"][2]
    first, second = joined["delayed"][:2]
    unit = native["unit"]
    assert joined["layers"] == [[6, 2], [7, 1, 5], [4, 8, 0], [3]]
    assert joined["holders"][8:] == [1557806850, 1557806862]
    for i, (entry, net) in enumerate(receipt["switch_and_net_N_P"]):
        # Read only seat 8 and the adjacent cut *before* C to predict entry.
        q = 3 * i
        mean = 3 * c["profile"][i][8] / unit
        square = c["square"][i][7] / unit - q * q + 2 * q * mean
        same = 1 - (square + 2 * mean) / 3 if i == 0 else (square - mean) / 12
        assert abs(entry - pi / 4 * (1 - same)) < 1e-8
        assert abs(entry - pi / 2 * first[2]["odd"][1][i] / unit) < 1e-8

        # Net work at matched A, including the switch back from D.
        def active(row):
            return (
                sum(v[i] for v in row["square"]) / 108
                + pi / 2 * sum(v[i] for v in row["odd"])
            ) / unit

        assert abs(active(second[0]) - active(first[0]) - net) < 1e-8
    gaps = receipt["windows_from_minus_one"]
    assert len(gaps) == 30
    assert receipt["four_local_forecasts"] == pytest.approx(gaps[:4], abs=1e-8)
    assert 0.0437 < receipt["net_gap"] < 0.0438
    assert -0.115 < receipt["switch_gap"] < -0.114
    assert abs(gaps[3] - gaps[2] - receipt["net_gap"]) > 0.041


def test_held_targets_and_tuned_control():
    for s in (Decimal(-1), Decimal(1)):
        c = (Decimal("0.00137841946") + s * Decimal("4e-10")) * (
            Decimal("1836.152673426") + s * Decimal("3.2e-8")
        )
        assert Decimal(str(b.C[0])) < c < Decimal(str(b.C[1]))
    for d in (0, 1, 8, 9):
        w = sqrt((pi / 4) ** 2 + (d / 216) ** 2)
        assert (pi / 4 * sin(w) / w) ** 2 > 0.499
    assert 2e-5 * (36 / 108 + 9 * pi / 2) < b.ERR
    assert 0.0002 + (6.4 + 0.6 + 6.3) * 1e-5 < b.ERR
    r = b.report()
    assert r["neutral_ceiling"] < 0.000425
    for panel, residual in zip(r["comparisons"], (0.00142, 0.01041), strict=True):
        lo, hi = panel["target"]
        assert panel["residual_lower"] > residual
        assert all(
            p + b.ERR + residual < lo or p - b.ERR - residual > hi
            for p in r["windows_from_minus_one"]
        )
        assert panel["upper_needed_after_net"][0] > 0.00343
        assert lo < panel["tuned_gap"] < hi
