"""Regression tests for the held-only clock and probability discrepancy checks."""
from copy import deepcopy
import itertools
import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))  # sibling modules are imported by bare name
from verify import HERE, SIGNS, control_draw, count_score, digest, join_trials  # noqa: E402
from verify_held import HELD_CASES, check_difference, score_held_trials  # noqa: E402

PROTOCOL = json.loads((HERE / "protocol.json").read_bytes())
RECEIPT = json.loads((HERE / "receipt.json").read_bytes())
PROTOCOL_SHA = digest(HERE / "protocol.json")
EXPECTED_D = RECEIPT["held"]["cohort"]["D"]


def trial_logs(banks, count):
    logs = {"protocol_sha256": PROTOCOL_SHA, "D": count, "A": [], "B": []}
    first = 0
    for setting, bank in banks["rows"].items():
        outcomes = list(itertools.chain.from_iterable(
            itertools.repeat(signs, n) for signs, n in zip(SIGNS, bank["counts"])
        ))
        for side, label in enumerate(("A", "B")):
            logs[label].extend({"id": k, "axis": setting[side], "count": count, "sign": signs[side]}
                               for k, signs in enumerate(outcomes, first))
        first += len(outcomes)
    return logs


def test_pilot_trial_banks_cannot_pass_as_held():
    pilot = RECEIPT["pilot"]["3"]
    banks = control_draw(PROTOCOL, pilot["reference"]["expected_settings"], PROTOCOL_SHA)
    assert sum(row["attempted"] for row in banks["rows"].values()) == 589824
    assert EXPECTED_D == 94 and pilot["D"] == 48
    assert count_score(PROTOCOL, banks, PROTOCOL_SHA)["statistical_decision_if_ideal_qualified_code"] == "pass"
    # Missing payload makes any regression that attempts the join before the D gate fail.
    with pytest.raises(ValueError, match="requires D=94; submitted D=48"):
        score_held_trials(PROTOCOL, {"protocol_sha256": PROTOCOL_SHA, "D": pilot["D"]}, PROTOCOL_SHA, EXPECTED_D)


def test_matching_held_clock_preserves_score_and_checks_each_record():
    protocol = deepcopy(PROTOCOL)
    protocol["counts"]["attempted_per_setting"] = 4
    banks = control_draw(protocol, RECEIPT["held"]["prediction"]["expected_settings"], PROTOCOL_SHA)
    trials = trial_logs(banks, EXPECTED_D)
    assert join_trials(protocol, trials, PROTOCOL_SHA)["rows"] == banks["rows"]
    assert score_held_trials(protocol, trials, PROTOCOL_SHA, EXPECTED_D) == (
        {"level": 4, "D": 94} | count_score(protocol, banks, PROTOCOL_SHA)
    )
    trials["B"][0]["count"] = 48
    with pytest.raises(ValueError, match="local record count"):
        score_held_trials(protocol, trials, PROTOCOL_SHA, EXPECTED_D)


@pytest.mark.parametrize("label", HELD_CASES)
def test_maximum_difference_must_be_nonnegative_and_match(label):
    published = RECEIPT["held"][label]["pointer_max_difference"]
    check_difference(label, published, published + 1e-15)
    with pytest.raises(ValueError, match="invalid pointer_max_difference"):
        check_difference(label, -1, published)
    with pytest.raises(ValueError, match="differs from the two-method replay"):
        check_difference(label, 1e-11, published)
