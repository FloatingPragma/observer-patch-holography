"""Check the decoding test independently of the coordinate search."""

from fractions import Fraction
from itertools import permutations
import json
import math

import numpy as np
import pytest

from . import expansion as ex


def data():
    return json.loads(ex.archive.PANEL.read_bytes()), json.loads(ex.RECORD.read_bytes())


def test_records_and_strict_margins():
    panel, saved = data()
    assert ex.read() == saved
    assert sum(x + 1 for x in panel["productive_ticks"]) + 2 == 86528
    assert saved["inferred_lambda"] is None
    assert Fraction(saved["obstruction"]["strict_upper"]) < Fraction(974, 1000)
    assert Fraction(saved["drift"]["strict_upper"]) < Fraction(993, 1000)
    assert panel["direct_records"][0][4] == 3728
    assert [r["arrivals"][3] for r in saved["receipts"]] == [2938, 2939]


def test_removing_the_single_discrepancy_breaks_the_exclusion():
    panel, saved = data()
    rows = saved["receipts"]
    rows[1]["arrivals"][3] -= 1
    with pytest.raises(ValueError, match="shared record"):
        ex.bounds(panel, rows)
    assert ex.cost(ex.CONTROL, panel, rows) == []


def test_distance_brackets_are_essential():
    panel, saved = data()
    panel["direct_records"][1][4] += 1
    with pytest.raises(ValueError, match="neighbours"):
        ex.bounds(panel, saved["receipts"])


@pytest.mark.parametrize("h", [0.0, 5e-11])
def test_all_reception_times_by_independent_comoving_light_travel(h):
    """First chart arrival for each source epoch determines its full future."""
    panel, saved = data()
    control = saved["control"]
    coords = np.array(control["supplied_coordinates_milli"]) / 1000
    clocks = []
    for duration in panel["productive_ticks"] + [0, 0]:
        ticks = np.arange(duration + 1)
        clocks.append(-np.expm1(-h * ticks) / h if h else ticks)
    mismatch = []
    for i, j in permutations(range(9), 2):
        arrived = np.searchsorted(
            clocks[j], clocks[i] + math.dist(coords[i], coords[j])
        )
        if j >= 7:
            assert np.all(arrived == 1)
            continue
        delay = (
            panel["direct_records"][i][j]
            if i < 7
            else saved["receipts"][i - 7]["arrivals"][j]
        )
        actual = np.minimum(len(clocks[j]), np.arange(len(clocks[i])) + delay)
        for k in np.flatnonzero(actual != arrived):
            mismatch.append((i, k, j, arrived[k], actual[k]))
    assert mismatch == [(8, 0, 3, 2938, 2939)]


def test_two_clock_rate_bound_only():
    panel, saved = data()
    cap = float(Fraction(saved["drift"]["two_brackets_only_rate_upper"]))
    # The long interval has to be longer in conformal time than the short one.
    gap = panel["direct_records"][0][4]
    end = panel["productive_ticks"][0]

    def ratio(h):
        return (
            math.exp(-(end - 2 * gap) * h)
            * math.expm1(-2 * gap * h)
            / math.expm1(-2 * (gap - 1) * h)
        )

    assert ratio(cap / 2) > 1 > ratio(cap)
