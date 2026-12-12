"""Tests of the frame-population reading after the registered feedback processes (row 03, link 10).

From the RER root:

    python3 -B -m pytest -q -W error model/candidate_laws/reciprocal_seam/openwave/row_03/frame_reference

The module recomputes the whole experiment once (about a minute) and checks it against the receipt, the four
controls of prereg.json, the classes of both tiers and three closed forms that share no code with the run.
"""
from fractions import Fraction
import json
from pathlib import Path
import sys

from mpmath import mp
import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[6]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from model.candidate_laws.reciprocal_seam.openwave.row_03.frame_reference import frame_reference as fr  # noqa: E402

HERE = Path(__file__).resolve().parent
ROOT5 = mp.sqrt(5)
LEVELS = [mp.mpf(0), (5 - ROOT5) / 2, mp.mpf(3), (5 + ROOT5) / 2]
WEIGHTS = [Fraction(1, 12), Fraction(1, 4), Fraction(5, 12), Fraction(1, 4)]


@pytest.fixture(scope="module")
def result():
    # Other experiments set the shared mpmath context during collection.
    with mp.workdps(80):
        return json.loads(json.dumps(fr.run()))


@pytest.fixture(scope="module")
def receipt():
    return json.loads(fr.RECEIPT.read_text())


def gibbs(betas):
    """Populations whose three consecutive gaps read the given constants."""
    logs = [mp.mpf(0)]
    for beta, low, high in zip(betas, LEVELS, LEVELS[1:]):
        logs.append(logs[-1] - beta * (high - low))
    weights = [mp.exp(value) for value in logs]
    return [w / sum(weights) for w in weights]


# ---------------------------------------------------------------- the reader and its classes (no run)

def test_reader_classes():
    half = mp.mpf(1) / 2
    assert fr.classify([mp.mpf(1) / 12] * 4, LEVELS)["class"] == "N"
    exact = fr.classify(gibbs([half] * 3), LEVELS)
    assert exact["class"] == "P" and all(abs(row["beta"] - 0.5) < 1e-15 for row in exact["beta_on_each_line"])
    inverted = fr.classify(gibbs([-half] * 3), LEVELS)
    assert (inverted["class"], inverted["reason"]) == ("X", "one negative constant")
    empty = fr.classify([half, half, mp.mpf(0), mp.mpf(0)], LEVELS)
    assert (empty["class"], empty["empty_frames"]) == ("X", [2, 3])
    flat_clock_line = fr.classify(gibbs([0, half, half]), LEVELS)
    assert flat_clock_line["class"] == "X"


def test_tolerance_of_one_percent_is_the_boundary():
    half = mp.mpf(1) / 2
    assert fr.classify(gibbs([half, half * mp.mpf("1.009"), half * mp.mpf("0.991")]), LEVELS)["class"] == "P"
    assert fr.classify(gibbs([half, half * mp.mpf("1.011"), half]), LEVELS)["class"] == "X"
    assert fr.classify(gibbs([half, half, half * mp.mpf("0.989")]), LEVELS)["class"] == "X"


def test_primary_repair_is_quiet_on_a_one_load_owner():
    repair = fr.primary_repair_on_one_load()
    assert repair["one_load_owner_against_peer_load"] == {"0": "quiet", "1": "quiet", "2": "quiet"}
    assert repair["internal_seam_evaluations_on_the_12_one_load_words"] == 360
    assert (repair["internal_evaluations_with_contrast_one"], repair["internal_evaluations_with_contrast_two"]) == (60, 0)
    # the guard is no constant: it fires on a double beside a vacancy
    assert repair["load_pairs_on_which_the_guard_fires"] == [[0, 2], [2, 0]]


# ---------------------------------------------------------------- receipt and pre-registration

def test_receipt_matches_the_recomputation(result, receipt):
    assert fr.same(result, receipt) == []


def test_receipt_comparison_leaves_the_place_of_a_rounding_difference_aside(receipt):
    # the float64 second method differs most at a place that follows the platform's rounding; its size is compared
    moved = json.loads(json.dumps(receipt))
    moved["second_method"]["where_the_largest_difference_occurs"] = "another word"
    assert fr.same(moved, receipt) == []
    moved["second_method"]["largest_difference_of_a_judged_population"] = 1e-6
    assert fr.same(moved, receipt) == ["/second_method/largest_difference_of_a_judged_population"]
    moved = json.loads(json.dumps(receipt))
    moved["second_method"]["passes"] = False
    assert fr.same(moved, receipt) == ["/second_method/passes"]


def test_receipt_names_the_registered_prereg(receipt):
    assert receipt["prereg_sha256"] == fr.digest(HERE / "prereg.json")
    prereg = json.loads((HERE / "prereg.json").read_text())
    assert prereg["criteria"]["P_one_positive_constant"].count("1 percent") == 1
    assert float(fr.TOLERANCE) == 0.01 and float(fr.ZERO) == 1e-40


# ---------------------------------------------------------------- the four controls

def test_control_1_native_unital_preparation_reads_zero(result):
    control = result["controls"]["1_native_unital_preparation"]
    assert control["passes"] and control["read_directly"]["class"] == "N"
    assert np.allclose(control["read_directly"]["populations"], 1 / 12, rtol=0, atol=1e-16)
    assert control["after_tier_1_words"] == {"N": 39, "P": 0, "X": 0}
    assert control["largest_abs_log_ratio_after_tier_1_words"] < 1e-40


def test_control_2_planted_gibbs_reads_one_half_on_every_gap(result):
    control = result["controls"]["2_planted_gibbs_beta_one_half"]
    assert control["passes"] and control["class"] == "P"
    assert len(control["beta_on_each_line"]) == 6
    assert all(abs(row["beta"] - 0.5) < 1e-15 for row in control["beta_on_each_line"])
    assert control["exact_distance_at_80_digits"] < 1e-40


def test_control_3_planted_non_gibbs_fails_the_criterion(result):
    control = result["controls"]["3_planted_non_gibbs"]
    curved = control["curved_exponent_E_over_2_times_1_plus_0p02_E"]
    assert control["passes"] and curved["class"] == "X"
    # 5.8 and 10.2 percent on the held-out gaps, as prereg.json states from the declared form
    fixed = curved["beta_fixed_on_the_first_gap"]
    assert [round((held - fixed) / fixed, 3) for held in curved["beta_on_the_held_out_gaps"]] == [0.058, 0.102]
    weights = control["frame_weights"]
    assert weights["class"] == "X"
    assert [round(row["beta"], 3) for row in weights["beta_on_each_line"]] == [-0.795, -0.536, -0.304, -0.316, 0.0, 0.827]


def test_control_4_changed_cell(result):
    control = result["controls"]["4_changed_cell"]
    assert control["passes"]
    # no main reading is class P, so the control runs as a check of the reader on the changed levels
    assert control["main_reading_positive"] is False
    planted = control["planted_gibbs_of_the_changed_generator"]
    assert planted["class"] == "P" and len(planted["beta_on_each_line"]) == 10
    assert all(abs(row["beta"] - 0.5) < 1e-15 for row in planted["beta_on_each_line"])
    changed = result["cells"]["ports_1_and_2_disconnected"]
    assert changed["port_zero_frame_weights"] == ["1/10", "1/5", "1/10", "2/5", "1/5"]
    assert changed["independent_gaps"] != result["cells"]["complete_cell"]["independent_gaps"]
    # the reading moves with the cell: the stopping program reads the changed frame weights
    assert np.allclose(control["stationary_population_of_program_0_1"], [0.1, 0.2, 0.1, 0.4, 0.2], rtol=0, atol=1e-15)
    assert control["classes_of_the_feedback_programs"] == {"N": 0, "P": 0, "X": 12}


def test_second_method_agrees(result):
    assert result["second_method"]["passes"]
    assert result["second_method"]["largest_difference_of_a_judged_population"] < 1e-9


# ---------------------------------------------------------------- the result

def test_no_registered_word_reads_one_constant(result):
    verdict = result["verdict"]
    assert verdict["tier_1_class_P"] == 0 and verdict["positive_for_link_10"] is False
    assert verdict["tier_1_classes"] == {"N": 121, "P": 0, "X": 138}
    assert verdict["all_controls_pass"]
    assert result["tier_1"]["T1a_primary_repair"]["strict_writes_on_the_hand"] == 0
    assert result["tier_1"]["T1b_journal_with_hand_program"]["largest_change_of_a_frame_population"] < 1e-40
    one_pass = result["tier_1"]["T1c_booked_clock_service"]["one_pass"]["classes_by_preparation"]
    assert one_pass == {"A": {"N": 0, "P": 0, "X": 33}, "B": {"N": 0, "P": 0, "X": 33}, "C": {"N": 0, "P": 0, "X": 33},
                        "D": {"N": 33, "P": 0, "X": 0}}


def test_repeated_service_is_uniform_unless_four_divides_the_pulses(result):
    rows = result["tier_1"]["T1c_booked_clock_service"]["repeated_word"]["rows"]
    assert len(rows) == 33 and all(row["unital"] for row in rows)
    for row in rows:
        classes = {entry["class"] for entry in row["from"].values()}
        if row["pulses"] % 4:
            assert row["null_dimension"] == 1 and classes == {"N"}
            assert all(np.allclose(entry["populations"], 0.25, rtol=0, atol=1e-16) for entry in row["from"].values())
        else:
            # closed form: the line at 3 turns a whole number of times, so the combination of the levels 0 and 3
            # that is dark at port zero is kept; the other three directions share the rest equally
            assert row["null_dimension"] == 2 and classes == {"X"}
            dark = {"A": Fraction(0), "B": Fraction(1, 2) * Fraction(5, 6), "C": Fraction(1, 2) * Fraction(5, 6)}
            for name, entry in row["from"].items():
                share = (1 - dark[name]) / 3
                expected = [dark[name] * Fraction(5, 6) + share * Fraction(1, 6), share,
                            dark[name] * Fraction(1, 6) + share * Fraction(5, 6), share]
                assert np.allclose(entry["populations"], [float(x) for x in expected], rtol=0, atol=1e-15)
    assert [row["pulses"] for row in rows if row["pulses"] % 4 == 0] == [24, 60, 72, 84, 96, 108]


def test_feedback_programs_leave_references_without_one_constant(result):
    tier = result["tier_2"]
    assert tier["programs_unital"] == [[0, 0], [1, 1], [2, 2], [3, 3]]
    assert tier["classes_of_the_feedback_programs"] == {"N": 0, "P": 0, "X": 36}
    assert tier["feedback_programs_with_four_occupied_frames"] == 12
    assert tier["smallest_relative_deviation_of_a_held_out_gap_on_a_feedback_program"] > 0.68
    assert result["verdict"]["tier_2_class_P"] == 0 and result["verdict"]["positive_on_tier_2_only"] is False
    assert len(result["verdict"]["feedback_programs_that_count_against_the_energy_reading"]) == 12
    for row in tier["rows"]:
        a, b = row["pulses_after_click"], row["pulses_after_no_click"]
        populations = [entry["populations"] for entry in row["from"].values()]
        if a == b and a:
            assert row["class"] == "N" and np.allclose(populations, 0.25, rtol=0, atol=1e-16)
        if a == 0 and b:
            # the program stops at the port-zero load, whose frame populations are the frame weights
            assert row["null_dimension"] == 1 and np.allclose(populations, [float(w) for w in WEIGHTS], rtol=0, atol=1e-15)
        if a and not b:
            assert row["null_dimension"] == 9 and not row["same_population_from_every_preparation"]


def test_hold_after_no_click_against_its_closed_form(result):
    """From the port-zero load the program (a, 0) ends in the dark part of the load after a pulses, normalized."""
    hand = fr.FloatHand()
    for row in result["tier_2"]["rows"]:
        a, b = row["pulses_after_click"], row["pulses_after_no_click"]
        if a and not b:
            moved = hand.pulses(a)[:, 0]
            dark = moved.copy()
            dark[0] = 0
            expected = [abs(frame @ dark) ** 2 / (1 - abs(moved[0]) ** 2) for frame in hand.frames]
            assert np.allclose(row["from"]["A"]["populations"], expected, rtol=0, atol=1e-12)


def test_one_gap_alone_would_mislead(result):
    """Program (1, 3) reads a positive constant on the clock line and negative ones on both held-out gaps."""
    row = next(r for r in result["tier_2"]["rows"] if (r["pulses_after_click"], r["pulses_after_no_click"]) == (1, 3))
    entry = row["from"]["A"]
    assert entry["beta_fixed_on_the_first_gap"] > 1.0 and max(entry["beta_on_the_held_out_gaps"]) < 0
    assert entry["class"] == "X"
