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


def test_stopped_commands_reproduce_the_cell_turns():
    folder = ROOT.parent / "turns"
    reader = runpy.run_path(str(folder / "read.py"))
    frames = runpy.run_path(str(folder / "frames.py"))
    assert len(frames["verify"](reader["main"]())) == 12
    runpy.run_path(str(folder / "selection.py"))["verify"]()


def test_detector_is_blind_to_command_cost_and_checks_both_panels():
    reader = runpy.run_path(str(ROOT.parent / "turns/read.py"))
    data = reader["json"].loads(reader["gzip"].decompress(
        (ROOT.parent / "turns/books.json.gz").read_bytes()
    ))["0"]
    case = data["cases"]["AB"]
    for panel, sites in enumerate(((17, 4), (41, 24))):
        books = {str(u): case["books"][str(u)] for u in sites}
        assert reader["detect"](data, books, panel) == [0, 1, 3]
        books[str(sites[0])] = books[str(sites[0])][2:]
        with pytest.raises(AssertionError):
            reader["detect"](data, books, panel)
    case["costs"][0] -= 1
    with pytest.raises(AssertionError):
        reader["audit"](data, case, "AB")


def test_optical_release_on_all_five_openings():
    for name in ("flight_read.py", "single.py"):
        runpy.run_path(str(ROOT.parent / "turns" / name))["main"]()


def test_order_on_equal_bills_and_central_sign():
    reader = runpy.run_path(str(ROOT.parent / "turns/cover.py"))
    reader["main"]()
    # Independent products for the two opposite lifts on equal budgets.
    assert reader["lift"]("UVVUUVV") == (4, 1, 2, 2)
    assert reader["lift"]("VUUVUVV") == (1, 4, 3, 3)


def test_mark_timing_and_two_observer_frame_recovery():
    turns = ROOT.parent / "turns"
    reader = runpy.run_path(str(turns / "ticket_read.py"))
    blocks = reader["main"]()
    # No relabelling can restore a contrast erased by the shifted pilot.
    for name in ("UVVU", "VUUV"):
        for tag, expected in (("six", {"UVVU": "5", "VUUV": "7"}[name]), ("shift", "1")):
            stream = b"".join(blocks[tag, 1, b] for b in name)
            assert reader["action"](reader["CHARTS"][1], stream)[4] == expected
    frames = runpy.run_path(str(turns / "harmonics.py"))
    frames["main"]()
    mount = reader["GROUP"]["FLIGHT"]["load"](turns / "books.json.gz")["0"]
    books = mount["cases"]["tour"]["books"]
    # Remove a worker receipt in the ambiguous 0 to 1 transition.
    word = bytes.fromhex(books["17"])
    marks = [i for i, t in enumerate(word) if t == 4]
    assert word[marks[6]+1] == 3
    books["17"] = (word[:marks[6]+1] + word[marks[6]+2:]).hex()
    assert frames["recover"](mount, 1)[0] == (frames["LAB"]["TOUR"] + "A") * 5
    with pytest.raises(ValueError):
        frames["recover"](mount, 0)


def test_unmarked_end_receivers_and_equal_work():
    turns = ROOT.parent / "turns"
    reader = runpy.run_path(str(turns / "release_read.py"))
    reader["main"]()
    load = runpy.run_path(str(turns / "flight_read.py"))["load"]
    mount = load(turns / "release.json.gz")["0/3"]
    shot = mount["cases"]["0/VUUVUUV/bare"]
    # On a complete sphere both panels can identify the paid arm from
    # their own positive receipt alone. Erasing a relay breaks the audit.
    for site, pair, expected in ((26, (1, 4), "4"), (1, (2, 5), "5")):
        single = {str(site): shot["books"][str(site)]}
        assert reader["hear"](mount, single, pair, False) == expected
        with pytest.raises(AssertionError):
            reader["hear"](mount, {str(site): single[str(site)]*2}, pair, False)
    del shot["books"]["31"]
    with pytest.raises(KeyError):
        reader["audit"](mount, shot, "02234", "VUUVUUV", "bare")


def test_two_panels_recover_the_lift_after_the_last_turn():
    turns = ROOT.parent / "turns"
    reader = runpy.run_path(str(turns / "three_read.py"))
    frames = reader["main"]()
    runpy.run_path(str(turns / "coincidence.py"))["main"]()
    assert frames[reader["GROUP"]["MINUS"]] == (4, 4, 7)
    load = runpy.run_path(str(turns / "flight_read.py"))["load"]
    mount = load(turns / "three.json.gz")
    # Discard every preparation, controller and worker ticket.
    for side, observers in enumerate(((96, 135, 55, 50, 150, 147), (130, 25, 21, 185, 116, 346))):
        for word, answer in (("ABBABAAB", (4, 1, 4)), ("BAABABBA", (4, 7, 0))):
            case = mount["forward"][word]
            books = {str(i): case["books"][str(i)] for i in observers}
            assert reader["panel"](mount, books, side) == answer
            books[str(observers[0])] = books[str(observers[0])][2:]
            with pytest.raises(AssertionError):
                reader["panel"](mount, books, side)
    with pytest.raises(AssertionError):
        reader["audit"](mount, mount["forward"]["AABAB"], "AABAB", True)


def test_only_one_counter_setting_transfers_to_every_opening():
    turns = ROOT.parent / "turns"
    runpy.run_path(str(turns / "transport.py"))["main"]()
    runpy.run_path(str(turns / "return_read.py"))["main"]()
    runpy.run_path(str(turns / "binary.py"))["main"]()
    reader = runpy.run_path(str(turns / "opposite_read.py"))
    reader["main"]()
    load = runpy.run_path(str(turns / "flight_read.py"))["load"]
    data = load(turns / "opposite.json.gz")
    # The same final reading can mask a different controller setting.
    mount = data["mount"]
    for tag in ("01", "00"):
        shot = data["offsets"][tag]["ABBB"]
        assert reader["LAB"]["panel"](mount, shot["books"], 0) == (0, 7, 3)
    with pytest.raises(AssertionError):
        reader["LAB"]["audit"](mount, data["offsets"]["00"]["ABBB"], "ABBB", False, (0, 1))


def test_fresh_copies_agree_on_the_catcher_credit_even_with_identical_words():
    reader = runpy.run_path(str(ROOT.parent / "free_pair/page_read.py"))
    reader["check"]()
    data = reader["load"]("pages.json.gz")["202"]
    a, b = [data["cases"][f"30/11/{x}/V"][0]["W"][1]["4080859"] for x in "AB"]
    assert a == ["3d38", {"3": [4178739, 1]}]
    assert b == ["3d38", {"3": [4178739, 2]}]
    b[1] = a[1]
    with pytest.raises(AssertionError):
        reader["audit"](202, data, reader["load"]("inlet.json.gz")["202"])


def test_single_grant_order_and_common_continuation():
    runpy.run_path(str(ROOT.parent / "free_pair/order_read.py"))["check"]()


def test_neighbour_block_decoder_and_minimum_block_size():
    reader = runpy.run_path(str(ROOT.parent / "free_pair/three_read.py"))
    reader["check"]()
    # With one resident, a receipt must be paid out before a second arrives.
    with pytest.raises(AssertionError):
        reader["starts"]("0303", 1, 4)


def test_two_stops_generate_all_permutations_and_compare_paired_answers():
    runpy.run_path(str(ROOT.parent / "free_pair/chamber_read.py"))["check"]()


def test_two_payments_through_one_inlet_and_no_second_channel():
    import gzip
    import json

    folder = ROOT.parent / "free_pair"
    reader = runpy.run_path(str(folder / "inlet_read.py"))
    reader["check"]()
    block = json.loads(gzip.decompress((folder / "inlet.json.gz").read_bytes()))["202"]
    a, b = [block["cases"][f"30/11/{mode}/11"][0] for mode in "AB"]
    assert a["3752559"] == b["3752559"] == "05020500"
    assert a["3752742"] != b["3752742"]
    a["3752742"] = b["3752742"]
    with pytest.raises(AssertionError):
        reader["audit"](202, block)


def test_unmarked_pair_loses_the_payer_later_than_the_binary_report():
    import gzip
    import json

    folder = ROOT.parent / "free_pair"
    reader = runpy.run_path(str(folder / "read.py"))
    data = json.loads(gzip.decompress((folder / "books.json.gz").read_bytes()))
    block = data["2"]
    result, detectors = reader["audit"](2, block)
    assert result["comparisons"] == 64
    key = str(detectors[1])
    a, b = [block["cases"][f"TII/{d}/11"][0] for d in ("10", "01")]
    assert a[key] != b[key]
    # Substituting the other book preserves both prefix bits and every count.
    a[key] = b[key]
    with pytest.raises(AssertionError):
        reader["audit"](2, block)


def test_two_panels_recover_the_held_settings_despite_identical_counts():
    folder = ROOT.parent / "free_pair"
    survey = runpy.run_path(str(folder / "fan_read.py"))
    readings = survey["check"]()
    assert readings["001002"] == "001010"
    assert readings["002001"] == "010000"
    assert readings["002002"] == readings["012012"]


def test_central_reversal_alone_misses_the_odd_harmonic():
    folder = ROOT.parent / "free_pair"
    local, joint = runpy.run_path(str(folder / "shared.py"))["check"]()
    assert local != joint and sum(joint) == sum(local) == 0
    runpy.run_path(str(folder / "orientation.py"))["check"]()


def test_fixed_receivers_read_the_intermediate_drive_and_lose_the_full_history():
    folder = ROOT.parent / "free_pair"
    runpy.run_path(str(folder / "cuts.py"))["check"]()


def test_arrival_slots_needed_to_preserve_the_measured_permutations():
    runpy.run_path(str(ROOT.parent / "free_pair/timing.py"))["check"]()


def test_fifth_turn_comparisons_cancel_the_weak_pair_on_every_face():
    runpy.run_path(str(ROOT.parent / "free_pair/colour.py"))["check"]()


def test_isolated_answer_does_not_replace_the_shifted_survey():
    reader = runpy.run_path(str(ROOT.parent / "turns/single.py"))
    data = reader["FLIGHT"]["load"](ROOT.parent / "turns/single.json.gz")
    shots = data["data"]["5/1"]["shots"]
    original = shots["B//catch"]
    passed = shots["B//pass"]
    for j in (0, 1, 2, 5):
        u = str(data["rim"][j])
        assert passed["final"][u] == original["final"][u]
    for pair in ((0, 2), (1, 5)):
        assert reader["resolve"](data, original, pair) == 0
        assert reader["resolve"](data, passed, pair) == 6
        with pytest.raises(KeyError):
            reader["resolve"](data, {**passed, "shifted": {}}, pair)
