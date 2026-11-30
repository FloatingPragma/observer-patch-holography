"""Reject a lost source branch or an energy claim transplanted to another population."""
from fractions import Fraction
import json

import pytest

from model.candidate_laws.mamenas_visser.openwave.row_08.fixed_receiver import measure


def test_complete_receiver_record():
    data = measure.run()
    assert data == json.loads((measure.HERE / "results.json").read_bytes())
    # At length 14 both exact dyadic entries lie halfway between display decimals.
    tied = data["observations_by_path_length"]["14"]["coherent_launch_remote_plus_minus_other"]
    assert tied["0/turn_off"]["X"] == [0.00003051757812, 0.0, 0.99996948242188]
    for route in data["routes"]:
        edges = len(route["path"]) - 1
        expected = Fraction(1, 648 * 2**edges)
        assert Fraction(route["opposite_pair_neutral_energy_per_original_start"]) == expected
        observations = data["observations_by_path_length"][str(edges)]
        for name, record in observations["receiver_counts"].items():
            matched = record["cold_arm_hot_partner_by_input_postcontact_and_terminal_pair_then_detector"]
            positive = {k: Fraction(v, record["denominator"]) for k, v in matched.items()
                        if k.endswith("/positive")}
            if name == "native":
                assert positive == {"opposite/restored/restored/neutral/positive": expected,
                                    "uncharged/unrestored/unrestored/charged/positive": expected}
            else:
                assert not positive


@pytest.mark.parametrize("damage", ["missing_source", "missing_host", "host_weight", "source_energy", "host_eligibility"])
def test_damaged_enrollment_is_rejected(monkeypatch, damage):
    rows = json.loads(measure.ARCHIVE.read_bytes())
    if damage == "missing_source":
        rows["source_rows"].pop()
    elif damage == "missing_host":
        rows["reference_rows"].pop()
    elif damage == "host_weight":
        rows["reference_rows"][0]["probability"] *= 2
    elif damage == "host_eligibility":
        rows["reference_rows"][0]["cold_pair_eligible"] = True
    else:
        rows["source_rows"][0]["clock_discrepancy"] = 1

    class Missing:
        def read_bytes(self):
            return json.dumps(rows).encode()

    monkeypatch.setattr(measure, "ARCHIVE", Missing())
    with pytest.raises((ValueError, AssertionError)):
        measure.spectrum_and_census()


def test_impossible_path_and_negative_detector_probability_are_rejected():
    board = measure.federation(0)
    for path in ((0, board.n), (0, 0), (0, 1, 0)):
        with pytest.raises(ValueError, match="simple path"):
            measure.passage(path, board)
    with pytest.raises(ValueError, match="arrival probability"):
        measure.coherent_arrivals(0, Fraction(-1, 2))


def test_detector_counts_follow_the_supplied_arrival_distribution():
    _, source = measure.spectrum_and_census()
    path = measure.fixed_path(0, 0)
    for where in (path[0], path[1], path[-1]):
        result = measure.terminal_counts(source, 0, path, {where: 1})
        matched = result["cold_arm_hot_partner_by_input_postcontact_and_terminal_pair_then_detector"]
        arrivals = matched.get("opposite/restored/restored/neutral/positive", 0)
        assert Fraction(arrivals, result["denominator"]) == (Fraction(1, 648) if where == path[-1] else 0)
