from fractions import Fraction
import json

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.electric import swap_term
from model.candidate_laws.reciprocal_seam.openwave.row_09.released_neutral import released_neutral as rn


RECEIPT = json.loads(rn.OUTPUT.read_text())
NAMES = ("K1", "K2", "K3", "K4", "K5", "C1", "C2", "C3a", "C3b", "C4", "C5", "pass")


def sphere(level, every_birth):
    data = rn.load_level(level)
    return data, rn.read_sphere(data["graph"], data["reverse"], data["rows"], data["electric"],
                                every_birth=every_birth)


def four_owners(decision, settled):
    """Four owners, each a neighbour of the other three. Owner 0 holds a double and owner 1 a vacancy on the one
    mutually enrolled seam, served at depth one. Owners 2 and 3 hold singles and enroll nowhere."""
    graph = np.array([[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]])
    reverse = np.array([[0, 0, 0], [0, 1, 1], [1, 1, 2], [2, 2, 2]])
    rows = np.zeros((4, 48), dtype=np.uint8)
    prepared = (2, 0, 1, 1)
    for owner in range(4):
        rows[owner, 0], rows[owner, 1] = prepared[owner], settled[owner]
        for slot in range(3):
            peer = graph[owner, slot]
            rows[owner, 4 + slot] = (3 << 4) | (prepared[peer] << 2) | prepared[owner]
    for owner, peer in ((0, 1), (1, 0)):
        rows[owner, 4] = (decision << 4) | (prepared[peer] << 2) | prepared[owner]
        rows[owner, 7] = 1
        rows[owner, 8] = 1
    return graph, reverse, rows


def test_prereg_text_is_the_one_the_reader_holds():
    assert rn.digest(rn.PREREG) == rn.PREREG_SHA256 == RECEIPT["prereg_sha256"]


def test_receipt_reproduces_on_levels_1_and_2():
    # The --verify mode of the script recomputes all four levels.
    for level, every_birth in ((1, True), (2, False)):
        _, reading = sphere(level, every_birth)
        stored = dict(RECEIPT["levels"][str(level)])
        for key in ("manifest_counts_match", "inputs"):
            stored.pop(key)
        assert json.loads(json.dumps(reading)) == stored


def test_every_criterion_and_control_holds_on_every_level():
    assert RECEIPT["pass_on_level_1"] and RECEIPT["replication"] == {"2": True, "3": True, "4": True}
    for level, strict in (("1", 3), ("2", 20), ("3", 61), ("4", 218)):
        reading = RECEIPT["levels"][level]
        assert all(reading["criteria"][name] for name in NAMES)
        assert reading["strict_seams"] == strict and reading["manifest_counts_match"]
        # One exact output record serves every strict seam of the level.
        (shared,) = reading["strict_seam_records"]
        assert shared["strict_seams"] == strict
        assert [(row["parent_owner"], row["vacancy_owner"], row["pair_cut_change_thirds"], row["probability"])
                for row in shared["output_record"]] == [
            ({"load": 1, "cut_change_thirds": 0}, {"load": 1, "cut_change_thirds": 0}, 0, "1/2"),
            ({"load": 1, "cut_change_thirds": 3}, {"load": 1, "cut_change_thirds": -3}, 0, "1/2")]
        assert reading["third_owner_receipts"]["any other reading"] == 0


def test_level_1_names_its_three_strict_seams():
    seams = RECEIPT["levels"]["1"]["strict_seams_in_full"]
    assert [(row["parent_owner"], row["vacancy_owner"]) for row in seams] == [(25, 66), (10, 11), (1, 3)]
    assert all(row["probability_neutral_arrival_at_vacancy_owner"] == "1/2"
               and row["probability_parent_reads_load_two_after"] == "0" for row in seams)


def test_registered_write_on_four_owners():
    reading = rn.read_sphere(*four_owners(rn.STRICT, (1, 1, 1, 1)))
    verdict = reading["criteria"]
    assert all(verdict[name] for name in ("K1", "K2", "K3", "K4", "K5", "C1", "C2", "C3a", "C4"))
    # No quiet seam holds a single beside a vacancy here, so the sensitivity control has no instance.
    assert not verdict["C3b"] and not verdict["pass"]


def test_a_configuration_that_survives_its_service_is_reported():
    # The outcome against the row: loads (2, 0) on an enrolled seam whose completed service was quiet.
    reading = rn.read_sphere(*four_owners(rn.QUIET, (2, 0, 1, 1)))
    verdict = reading["criteria"]
    assert reading["enrolled_seams_quiet_at_contrast_two"] == [[0, 1, 1]]
    assert reading["contrast_two_pairs_in_the_settled_record"]["on mutually enrolled seams"] == 1
    assert not verdict["K1"] and not verdict["K2"] and not verdict["K5"] and not verdict["C2"]


def test_a_settled_record_that_contradicts_the_replay_stops_the_reader():
    with pytest.raises(rn.ReaderStop):
        rn.read_sphere(*four_owners(rn.STRICT, (2, 0, 1, 1)))


def test_the_reader_separates_the_four_records_of_a_vacancy_owner():
    kernel = RECEIPT["kernel"]
    assert kernel == json.loads(json.dumps(rn.kernel_table()))
    assert kernel["registered_service_on_double_beside_vacancy"] == {
        "load 1, cut change 0": "1/2", "load 1, cut change -3": "1/2"}
    assert set(map(tuple, kernel["registered_service_on_single_beside_vacancy"].values())) == {rn.NOTHING}
    assert tuple(kernel["full_exchange_on_double_beside_vacancy"]) == rn.WHOLE_DOUBLE
    assert kernel["registered_service_returns_double_beside_each_occupied_peer_unchanged"] == 6
    assert kernel["unguarded_write_on_single_beside_vacancy"]["neutral weak single"] == {
        "load 0, cut change 0": "1/2", "load 1, cut change 0": "1/2"}


def test_planted_labels_without_flux_are_flagged_and_registered_terms_are_not():
    reference = rn.Reference([(0, 1), (1, 2)])
    assert rn.planted_labels(reference, 0, 1) == (-3, 3)
    assert rn.strict_seam(reference, 0, 1)["gauss_residuals"] == [(0, 0)]
    # The field is back at its prepared reference after every reading.
    assert reference.field.divergence() == {0: 0, 1: 0, 2: 0}


def test_an_exchange_in_the_place_of_the_quiet_service_fails_the_quiet_control(monkeypatch):
    registered = rn.repair_terms

    def changed(left, right, flux=0):
        if {rn.LOADS[left], rn.LOADS[right]} == {0, 1}:
            return (swap_term(left, right, flux),)
        return registered(left, right, flux)

    monkeypatch.setattr(rn, "repair_terms", changed)
    data = rn.load_level(1)
    reading = rn.read_sphere(data["graph"], data["reverse"], data["rows"])
    quiet = reading["quiet"]
    assert not reading["criteria"]["C1"]
    assert quiet["quiet seams"] - quiet["quiet seams with every label pair unchanged"] == 22


def test_a_flux_on_a_quiet_seam_of_the_native_cohort_is_reported():
    data = rn.load_level(1)
    seams, _ = rn.decode(data["graph"], data["reverse"], data["rows"])
    quiet = next(seam for seam in seams if seam["decision"] == rn.QUIET)
    electric = data["electric"].copy()
    electric[quiet["a"], quiet["slot"]], electric[quiet["b"], quiet["back"]] = 3, -3
    reading = rn.read_sphere(data["graph"], data["reverse"], data["rows"], electric)
    assert not reading["criteria"]["C5"] and reading["criteria"]["K3"]


def test_exact_weights_are_fractions():
    record = rn.strict_seam(rn.Reference([(0, 1)]), 0, 1)
    assert record["distribution"] == rn.EXPECTED
    assert sum(record["distribution"].values()) == Fraction(1)
