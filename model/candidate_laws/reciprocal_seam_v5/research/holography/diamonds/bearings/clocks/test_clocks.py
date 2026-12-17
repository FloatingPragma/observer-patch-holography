"""Positive and deliberately broken order certificates."""

import json
from fractions import Fraction as F

import pytest

from .certificate import OUT, audit, paths, stream


def test_independent_clocks():
    saved = json.loads(OUT.read_text())
    assert audit() == saved
    bounds = saved["separation"]
    assert F(bounds["necessary_first_three_ratio_below"]) < F(981, 1000)
    assert F(bounds["angular_upper"]) < F(bounds["strict_lower_if_clock_test"])


def test_threshold_and_stop_are_used():
    _, table, hist = stream.inputs()
    stops = [hist[k]["productive_ticks"] for k in stream.PANEL]
    changed = table.copy()
    changed[0, 6] = changed[6, 0] = 3728
    with pytest.raises(AssertionError):
        paths(changed, stops)
    stops[2] = 7454
    with pytest.raises(AssertionError):
        paths(table, stops)
