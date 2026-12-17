"""Numerical counterchecks of the analytic, untruncated heat bounds."""

import json
import sys
from fractions import Fraction as F
from math import exp, log
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import colour_gap as gap


def test_first_shells_and_heat_majorant():
    assert gap.dimension(0, 0) == 1 and gap.casimir(0, 0) == 0
    assert gap.dimension(1, 1) == 8 and gap.casimir(1, 1) == 3
    assert gap.dimension(2, 0) == 6 and gap.casimir(2, 0) == F(10, 3)
    assert gap.dimension(0, 1) == 3 and gap.casimir(0, 1) == F(4, 3)
    heat = 0.0
    for n in range(1, 101):
        for p in range(n + 1):
            c = gap.casimir(p, n - p)
            d = gap.dimension(p, n - p)
            assert c >= n + F(n * n, 4)
            assert d <= F((n + 2) ** 3, 8)
            heat += d**2 * exp(-5 * c)
    assert 0.022 < heat < gap.heat() < F(1, 40)


def test_comparison_and_variance():
    data = gap.estimate()
    assert data["influence_upper"] == F(1493, 2496) < F(3, 5)
    assert data["single_site_log_oscillation_upper"] < F(2, 7) < log(4 / 3)
    assert data["variance_lower"] == F(1, 24)
    assert data["energy_quotient_upper_in_electric_units"] == 16
    assert gap.estimate(0)["influence_upper"] < data["influence_upper"]
    assert not gap.estimate(F(1, 256))["contraction_certified"]
    with pytest.raises(ValueError):
        gap.estimate(F(-1, 512))
    saved = json.loads((ROOT / "receipts" / "colour_gap.json").read_text())
    assert json.loads(json.dumps(gap.report(), default=str)) == saved
