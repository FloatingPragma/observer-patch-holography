from copy import deepcopy

import pytest

from tools.strict_json import load
from model.candidate_laws.reciprocal_seam.openwave.row_01.crossing_charge import probe


@pytest.fixture(scope="module")
def replay():
    return load(probe.HERE / "results.json"), probe.run()


def test_all_archived_setting_counts(replay):
    stored, calculated = replay
    probe.verify(stored, calculated)
    assert sum(2 * len(panel["pulse_counts"]) for panel in calculated["conditions"]) == 288


@pytest.mark.parametrize("change", ["swap", "float_count", "weighted_mean", "width", "extra"])
def test_preserved_counts_and_summary_bound(replay, change):
    stored, calculated = replay
    forged = deepcopy(stored)
    row = forged["conditions"][1]
    counts = row["pulse_counts"][10]["X"]
    if change == "swap":
        counts[2], counts[3] = counts[3], counts[2]
    elif change == "float_count":
        counts[1] = float(counts[1])
    elif change == "weighted_mean":
        row["charge_observed"] += 1e-10
    elif change == "width":
        forged["simultaneous_99pct_charge_halfwidth"] = True
    else:
        row["discarded"] = 0
    with pytest.raises(ValueError):
        probe.verify(forged, calculated)
