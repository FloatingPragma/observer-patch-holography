"""On the paid books check the hidden-source and clock premises separately."""

from pathlib import Path
import runpy

import pytest

ROOT = (Path(__file__).parent / "experiments/particle_identification/joint"
        / "exit_charge/cyclic/impulses")


def test_continuing_contact_reader_and_failed_clock_transfer():
    cycle = runpy.run_path(str(ROOT / "verify.py"))["verify"]()
    assert cycle


def test_reversible_detector_and_prediction_digest():
    forecast = runpy.run_path(str(ROOT / "challenge.py"))
    table = forecast["F"]["Response"]()
    assert forecast["F"]["T"]["orbit"](table.shifts, table.signature) == [
        0, 3124, 2656, 3124, 3208, 3124, 2656, 3124, 0
    ]
    total = forecast["check"](table)
    assert total["measurements"] == 3840 and total["launch feedback"] == 887
    assert (total["ties", 0], total["ties", 1]) == (127, 114)


def test_energy_counterexamples_and_interior_clock_counts():
    inverse = runpy.run_path(str(ROOT / "inverse.py"))
    table = inverse["F"]["Response"]()
    load = inverse["F"]["OLD"]["load"]
    meter = inverse["RESOLVE"]["Meter"](table)
    expected = {"books": (7680, 143878), "second": (3840, 58393), "turns": (7040, 129718)}
    for name, pair in expected.items():
        data = load(ROOT / f"{name}.json.gz")
        totals = inverse["check"](table, meter, data, name)
        assert (totals["trials"], totals["credits"]) == pair
    counts = runpy.run_path(str(ROOT / "turns.py"))["check"](table, load(ROOT / "turns.json.gz"))
    assert [counts["probe", k] for k in ("short", "half", "three")] == [81, 150, 0]
    assert counts["with preparation", "short"] == 0


def test_clock_gate_and_independent_bounds():
    pilots = ROOT / "pilots"
    local = runpy.run_path(str(pilots / "read.py"))
    counts = local["verify"]()
    assert counts["both", "dark", "dark"] == 42
    assert counts["S", "dark", "return"] == 12
    assert local["gate"]([(False, 19), (True, 45)], 7) == "silent"
    transfer = runpy.run_path(str(pilots / "transfer.py"))
    total = transfer["check"]()
    for level, n in [(1, 492), (2, 3336)]:
        assert total[level, "correct"] == total[level, "forced"] == n


def test_zero_pilot_dates_do_not_certify_the_powered_apparatus():
    pilots = ROOT / "pilots"
    local = runpy.run_path(str(pilots / "read.py"))
    data = local["load"](pilots / "books.json.gz")["1"]
    # M has first priority. Either direct record puts zero marks before M.
    cases = {row[5]: row for row in data["rows"]
             if row[:5] == [0, 19, 45, [7, 19, 45], "direct"]}
    bare, both = cases["bare"], cases["both"]
    assert bare[-1] != both[-1]
    bare[-1], both[-1] = both[-1], bare[-1]
    with pytest.raises(AssertionError):
        local["check"](data)


def test_later_admission_changes_partner_after_the_same_capture():
    path = ROOT.parents[1] / "return_clock/two_products/order_balance/after_capture/read.py"
    pairs = runpy.run_path(str(path))["verify"]()
    assert len({candidate for candidate, partner in pairs}) == 1
    assert len({partner for candidate, partner in pairs}) == 2
    assert sum(pairs.values()) == 8


def test_reference_does_not_assign_a_partner_in_a_mixed_arrival():
    path = ROOT.parents[1] / "return_clock/two_products/order_balance/after_capture/stamps.py"
    readings = runpy.run_path(str(path))
    totals = readings["verify"]()
    assert totals["comparisons"] == 192 and totals["joint"] == 16
    assert [totals["one receipt", k] for k in ("low", "high", "unresolved")] == [4, 8, 4]
