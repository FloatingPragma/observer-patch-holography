"""Tests of the selection census of row 02, with the controls of prereg.json."""

import json
from pathlib import Path

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_02.selected_state import selection_census as sc

RECEIPT = json.loads((Path(__file__).parent / "receipt.json").read_text())
needs_archive = pytest.mark.skipif(not sc.ARCHIVE.exists(), reason="the external archive is not mounted")


def tetrahedron():
    """Four owners, each a neighbour of the other three: one double beside one vacancy and two prepared singles."""
    graph = np.array([[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]], dtype="<u4")
    reverse = np.array([[0, 0, 0], [0, 1, 1], [1, 1, 2], [2, 2, 2]], dtype="u1")
    rows = np.zeros((4, 14), dtype="u1")
    rows[:, 0] = (2, 0, 1, 1)                      # prepared loads
    rows[:, 1] = 1                                 # settled loads
    rows[:, 2] = (2, 2, 1, 1)                      # payload class
    rows[:, 3] = (0, 0, 255, 255)                  # strict partner slot
    rows[0, 4:7] = (0x12, 0x05, 0x05)              # strict (2, 0), then quiet as a single
    rows[1, 4:7] = (0x18, 0x05, 0x05)
    rows[2, 4:7] = 0x05
    rows[3, 4:7] = 0x05
    depth = np.array([[1, 2, 3], [1, 3, 2], [2, 3, 4], [3, 2, 4]], dtype="<u2")
    rows[:, 8:14] = depth.view("u1")
    flux = np.zeros((4, 8), dtype="i1")
    flux[:, 5] = (-3, 0, 1, 0)                     # prepared charge
    flux[:, 6] = (0, -3, 1, 0)                     # settled charge
    flux[0, 0], flux[1, 0] = 3, -3                 # the charge enters the former vacancy
    return {"rows": rows, "flux": flux, "graph": graph, "reverse": reverse, "core": np.ones(4, dtype=bool)}


def test_registered_service_changes_only_the_double_beside_a_vacancy():
    tables, criteria = sc.law_tables()
    registered = tables["registered_service"]
    assert registered["returned_with_probability_one"] == 47 and registered["changed"] == 2
    assert sorted(tuple(row["input"]) for row in registered["changed_inputs"]) == [
        ("double", "vacancy"), ("vacancy", "double")]
    for row in registered["changed_inputs"]:
        assert row["repeat_probability"] == "0"
        assert row["outcomes"] == {"weak upper | weak lower": "1/2", "weak lower | weak upper": "1/2"}
    assert registered["changed_inputs_holding_a_load_one_stock"] == 0
    assert criteria["T_law_table"]


def test_controls_on_the_law_table():
    tables, criteria = sc.law_tables()
    assert tables["K1_withheld_write"]["changed"] == 0            # forms nothing
    assert tables["K2_guard_removed"]["changed"] == 22            # moves singles with probability 1/2
    assert tables["K2_guard_removed"]["changed_inputs_holding_a_load_one_stock"] == 20
    assert tables["K3_full_exchange"]["returned_with_probability_one"] == 7
    assert tables["K3_full_exchange"]["changed_inputs_holding_a_load_one_stock"] == 40
    assert all(criteria.values())
    assert tables == RECEIPT["law_table"]


def test_lawful_toy_passes_and_reads_one_birth():
    result = sc.census(**tetrahedron())
    assert all(sc.passes(result).values())
    assert result["seams_by_kind"] == {"quiet": 5, "strict": 1, "abstained": 0}
    assert result["service_loads_by_kind"] == {"quiet 1-1": 5, "strict 0-2": 1}
    assert result["L4_charge_address"]["charged_endpoint_is_the_former_vacancy"] == 1
    assert result["later_services_at_formed_halves_with_partner_in_core"] == {"charged": 2, "neutral": 2}


@pytest.mark.parametrize("change, criterion", [
    (lambda a: a["rows"].__setitem__((slice(2, 4), 6), 0x15), "P3_localization"),   # quiet seam of two singles made strict
    (lambda a: a["rows"].__setitem__((slice(0, 2), 4), [0x02, 0x08]), "P2_unselected_state"),  # the birth made quiet
    (lambda a: a["rows"].__setitem__((2, 6), 0x01), "P4_shared_record"),            # peer load changed at one end
    (lambda a: a["rows"].__setitem__((0, 1), 2), "P1_formation"),                   # an endpoint of the birth keeps load two
    (lambda a: a["flux"].__setitem__((2, 2), 1), "P3_localization"),                # a quiet seam at a single writes flux
])
def test_reader_reports_each_planted_violation_on_the_toy(change, criterion):
    arrays = tetrahedron()
    change(arrays)
    assert not sc.passes(sc.census(**arrays))[criterion]


def test_receipt_holds_the_pre_registered_outcomes():
    assert RECEIPT["all_pre_registered_criteria_pass"]
    for run in sc.RUNS:
        assert all(RECEIPT["criteria"][run].values())
        assert RECEIPT["inputs"][run]["manifest_sha256"] == sc.RUNS[run]
    big = RECEIPT["census"]["level202-r3000"]
    assert big["seams_by_kind"]["strict"] == 577724
    assert big["P2_unselected_state"] == {
        "strict_seams_with_service_loads_2_0": 577724,
        "quiet_seams_with_service_loads_2_0": 0,
        "served_seams_with_settled_loads_2_0": 0,
    }
    assert big["L4_charge_address"]["charged_endpoint_is_the_former_vacancy"] == 288965
    assert big["later_services_at_formed_halves_with_partner_in_core"]["charged"] == 546053
    # The limits: a second carrier of the reading -e and an unserved contact are on record.
    assert big["L1_second_carrier"]["core_owners_settled_at_load_two"] > 0
    assert big["L2_unserved_contact"]["abstained_seams_with_settled_loads_2_0"] > 0
    assert RECEIPT["K4_planted_receipts"]["pass"] and RECEIPT["K5_cross_reader"]["pass"]


@needs_archive
def test_complete_spheres_and_planted_receipts_recompute():
    for run in ("level1", "level2"):
        arrays, provenance = sc.load_run(sc.ARCHIVE, run)
        result = json.loads(json.dumps(sc.census(**arrays)))
        assert result == RECEIPT["census"][run] and provenance == RECEIPT["inputs"][run]
        if run == "level1":
            planted = json.loads(json.dumps(sc.planted(arrays)))
            assert planted == RECEIPT["K4_planted_receipts"] and planted["pass"]


@needs_archive
def test_level_202_core_recomputes():
    arrays, provenance = sc.load_run(sc.ARCHIVE, "level202-r3000")
    result = json.loads(json.dumps(sc.census(**arrays)))
    assert result == RECEIPT["census"]["level202-r3000"] and provenance == RECEIPT["inputs"]["level202-r3000"]
