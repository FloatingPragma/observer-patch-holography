"""Raw comparisons and controls for the neutral mass-balance hypothesis."""

from decimal import Decimal
import json
from math import isclose
from pathlib import Path

import pytest

from . import mass_ratios as mr


def test_replay_and_targets():
    def compare(x, y):
        if isinstance(x, dict):
            assert x.keys() == y.keys()
            for k in x:
                compare(x[k], y[k])
        elif isinstance(x, (tuple, list)):
            for u, v in zip(x, y, strict=True):
                compare(u, v)
        elif isinstance(x, float):
            assert isclose(x, y, rel_tol=1e-11, abs_tol=1e-11)
        else:
            assert x == y

    r = mr.report()
    compare(r, json.loads(mr.OUT.read_bytes()))
    a, b = r["np_difference_in_electrons"]
    for s in (-1, 1):
        for t in (-1, 1):
            ratio = (Decimal("0.00137841946") + s * Decimal("0.00000000040")) * (
                Decimal("1836.152673426") + t * Decimal("0.000000032")
            )
            assert Decimal(str(a)) < ratio < Decimal(str(b))
    assert 2.5309878 < a < b < 2.5309894
    assert 0.07487 < r["required_four_count_lower"][0]
    assert r["required_four_count_lower"][1] < 0.12405
    assert r["mobile_gap"][1] < -0.3889
    assert r["neutral_four_count"][1] < 0.000425


def test_independent_holders_and_readouts():
    root = Path(__file__).parent
    h = json.loads((root / "nine_meter.json").read_bytes())
    cells = json.loads((root / "../row_02/three_cells.json").read_bytes())
    r = mr.report()
    assert h["holders"][-1] == 1557806862
    assert cells["holders"] == [36, 39, 37, 78, 20, 23]
    for label, price in zip(("N", "P"), r["held_N_P"], strict=True):
        assert price == pytest.approx(h[label]["duration"][0] / h["unit"], abs=1e-8)
    # Earlier crossing and fringe decoder supplies a separate, tighter range.
    for cell, row in zip(cells["charged"], r["trials"], strict=True):
        lo, hi = row["four_count_lower"]
        a, b = cell["fit"]["half_gap"]
        assert lo < 2 * a < 2 * b < hi
        assert row["predicted_d_minus_c_min"] > 0.00111
    assert r["port_d_minus_c"] + 2 * r["port_error"] < -0.000184
    f, g = r["trials"]
    assert (f["field"], g["field"]) == (-1, 0)
    assert f["required_extra_N_minus_P"][0] > 0.0629
    assert g["required_extra_N_minus_P"][1] < -0.0398
    assert f["required_clock_multiplier"][0] > 1.496
    assert g["required_clock_multiplier"][1] < 0.827


def test_nonempty_target_and_attribution_control():
    # Synthetic additive pair. Any zero and compensating charge term cancel.
    c = (mr.NP[0] - 1) * mr.PE[0]
    for e in (0.05, 0.15):
        for u in (0, 0.5, 1):
            p = mr.PE[0] * e
            for xi in (-0.3, 0, 0.3):
                zero = 0.7
                n_total = p * mr.NP[0] + u * e + zero
                p_total = (p - xi) + (e + xi) + zero
                assert (n_total - p_total) / e == pytest.approx(c - 1 + u, abs=1e-10)
    # With an uncalibrated relative clock any ONE held gap can be matched.
    r = mr.report()
    for row in r["trials"]:
        k = sum(r["held_gap"]) / ((c - 1) * sum(row["four_count_lower"]))
        lo, hi = row["required_clock_multiplier"]
        assert lo < k < hi
