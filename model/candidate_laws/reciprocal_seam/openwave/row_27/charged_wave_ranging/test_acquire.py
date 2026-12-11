from copy import deepcopy
import json

import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_27.charged_wave_ranging import acquire


@pytest.fixture
def receipt():
    return json.loads(acquire.RECEIPT.read_bytes())


@pytest.mark.parametrize(("field", "value"), [
    ("law", "unit_area"), ("reply_enabled", False), ("polarity", -1), ("delayed", True),
])
def test_missing_control_family(receipt, field, value):
    remaining = [row for row in receipt["trials"] if row[field] != value]
    assert len(remaining) < len(receipt["trials"])
    with pytest.raises(ValueError, match="each registered trial"):
        acquire.verify(dict(receipt, trials=remaining))


def test_duplicate_and_equal_count_substitution(receipt):
    rows = receipt["trials"]
    assert len(rows) == 60
    for changed in ([*rows, rows[0]], [rows[0], *rows[:-1]]):
        with pytest.raises(ValueError, match="each registered trial"):
            acquire.verify(dict(receipt, trials=changed))


def test_unregistered_orientation(receipt):
    # A misspelled orientation must not fall through to the forward reader.
    rows = receipt["trials"]
    invalid = dict(rows[0], orientation="sideways")
    with pytest.raises(ValueError, match="each registered trial"):
        acquire.verify(dict(receipt, trials=[invalid, *rows[1:]]))


def test_charged_source_and_projection_are_bound_to_the_survey(receipt):
    receipt["source_preparations"][0]["outward_at_10_after"][0] += 3
    with pytest.raises(AssertionError):
        acquire.verify(receipt)


def test_custody_counts_must_match_each_survey_arm(receipt):
    receipt["source_survey_custody"][0]["source_survey_crossed_count"] += 1
    with pytest.raises(AssertionError):
        acquire.verify(receipt)


@pytest.mark.parametrize("recognizable", [True, False])
def test_unanswered_unit_area_trial_has_identical_home_copies(receipt, recognizable):
    row = next(r for r in receipt["trials"] if r["law"] == "unit_area" and r["orientation"] == "forward")
    traces = receipt["paired_counter_traces"]
    home = deepcopy(traces[row["home_trace"]])
    row["home_trace"] = len(traces)
    traces.append(home)
    if recognizable:
        for t, value in enumerate(receipt["directional_calibrations"][1]["signature"], 6):
            home[t][1] -= value
        row["events"][3] = 8
    else:
        home[-1][1] += 1
    with pytest.raises(ValueError, match="before a reply"):
        acquire.verify(receipt)
