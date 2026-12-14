"""Independent threshold checks and controls for the two timing intervals."""

from fractions import Fraction as F
import json

import pytest

from . import scale_window as w
from ..slice202 import ranges_space


def test_brackets_and_segments():
    result = w.read()
    assert result == json.loads(w.OUT.read_bytes())
    panel = w.records()
    D = panel["direct_records"]
    for index, (i, j, k) in enumerate(result["C_A_C"]):
        assert (j - i >= D[0][4]) == bool(index)
        assert (k - j >= D[4][0]) == bool(index)
    row = result["if_aligned"]
    assert row["N2_at_most"] == 9279 < row["N2_observed"] == 9280
    # A different 3-space panel admits all seven counts for this signal.
    ranges_space.check(panel)
    with pytest.raises(ValueError):
        w.ceiling(w.brackets(panel), 0, 10000)


def test_two_ramps():
    report = w.read()
    assert F(report["windows"][0]["fractional_growth_below"]) == F(1, 1975)
    assert F(report["windows"][1]["fractional_growth_below"]) == F(1, 3248)
    for n, row in zip((50, 51), report["controls"], strict=True):
        # Integrate the piecewise linear inverse scale by exact trapezoids.
        high = F(100000 + n, 100000)
        early = 7454 * high
        late = (9999 - 6496) * high + (1 + high) / 2 + 3952
        assert F(row["twice_distance_lower_open"]) == early
        assert F(row["twice_distance_upper"]) == late
        assert row["admissible"] == (n == 50)
        if n == 50:
            d = (early + late) / 4
            t1, t2 = early / 2, 6496 * high + late / 2
            assert t1 < t2
            assert (
                max(t1, early - t1)
                < d
                <= min(t2 - 6496 * high, 6496 * high + late - t2)
            )
        else:
            assert early > late


def test_no_step_can_beat_the_weight():
    # For any monotone change, a downward step at x contributes the
    # following difference in the lengths of its two intersections.
    for win in w.read()["windows"]:
        j, k = win["C_intervals"]
        q = 2 / F(win["fractional_growth_below"])
        assert min(min(t, 6496) - max(0, t - 7454) for t in range(j, k + 1)) == q
