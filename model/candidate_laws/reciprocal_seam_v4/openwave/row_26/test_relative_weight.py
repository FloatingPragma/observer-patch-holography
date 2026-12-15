"""Sharp endpoints, interval errors and failures of the support hypotheses."""

from fractions import Fraction as F
import json

import pytest

from . import relative_weight as w


def test_limits_and_controls():
    data = w.receipt()
    assert data == json.loads(w.OUT.read_bytes())
    lo, hi = map(F, data["equal_signal_bounds"])
    rows = data["controls"]
    assert {v["Y"] for v in rows.values()} == {"1"}
    assert lo == 1 / F(rows["second_limit"]["mass"]) == F(8, 9)
    assert hi == F(rows["first_limit"]["mass"]) == F(4, 3)
    for key, v in rows.items():
        if key != "outside_both":
            assert v["two_radius_estimate"] == v["mass"]
            assert v["held_residual"] == "0"
    assert F(rows["signed"]["mass"]) == 2 > hi
    assert rows["outside_both"]["two_radius_estimate"] == "1"
    assert rows["outside_both"]["mass"] == "2"
    assert rows["outside_both"]["held_residual"] == "32"


def test_uncertainty_and_unknown_support():
    assert w.bounds((9, 11), (8, 12), F(1, 2), F(1, 3)) == (F(2, 3), F(11, 6))
    for denominator, a in [((0, 1), 0), ((1, 2), 1)]:
        with pytest.raises(ValueError):
            w.bounds((1, 1), denominator, a, 0)
