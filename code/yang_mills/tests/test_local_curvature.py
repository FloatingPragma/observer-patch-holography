"""Exact derivative checks and the spatial control for the local Wick square."""

import json
import sys
from fractions import Fraction as F
from math import comb, factorial
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import local_curvature as lc


def test_one_site_moments_and_two_site_kernel():
    for k in range(33):
        assert lc.gram(k, k) == factorial(2 * k) * comb(k + 3, 3)
        assert lc.home_moment(k, "time") == factorial(k + 7) // factorial(7)
        assert lc.gram(k, k + 1) == 0
    assert lc.cone(1) == 32 and lc.cone(2) == -88
    assert lc.report()["direct"] == F(256, 625)
    assert lc.report()["doubled_spatial_label_direct"] == F(1, 16)
    assert json.loads(json.dumps(lc.report(), default=str)) == json.loads(
        (ROOT / "receipts" / "local_curvature.json").read_text()
    )


@pytest.mark.parametrize("step", (F(1, 8), F(1, 4), F(1, 3), F(-1, 4)))
def test_finite_prediction_error(step):
    for count in (1, 4, 8, 16, 32):
        result = lc.predict(count, step)
        assert (
            abs(result["home_prediction"] - (1 + 4 * step * step) ** -4)
            <= result["error_upper"]
        )
    assert result["error_upper"] < F(1, 100)
    assert result["entry_error_multiplier_upper"] < 2


def test_no_unmeasured_orders():
    with pytest.raises(ValueError):
        lc.predict(0)
    with pytest.raises(ValueError):
        lc.predict(1, 0.1)
    with pytest.raises(ValueError):
        lc.one_component(1, "missing")
