"""Travelling changes of order in prepared full-law records."""

import gzip
from pathlib import Path
from runpy import run_path

import pytest


ROOT = Path(__file__).parent / "experiments" / "collective_current" / "phase_transport"
reader = run_path(str(ROOT / "local.py"))
read = reader["read"]
theory = read["theory"]


def test_transfer_of_whole_launch_and_control():
    assert theory["catalogue"]() == {"opposite": 8, "one_bounded": 16, "other": 8}
    for mode, direction in [("A", 1), ("B", -1), ("C", 1)]:
        for sign, value in [("+", 1), ("-", -1)]:
            p = theory["frames"](mode, sign, 10)
            if mode == "C" and sign == "-":
                assert p[3:7] == p[7:11]
                assert p[4] == {(1, -1): -1}
                continue
            shift = read["line"](direction * value)
            for before, after in zip(p, p[4:]):
                assert {read["add"](x, shift): k for x, k in before.items()} == after
    for mode in ("A", "B"):
        for n in (1, 2):
            steps = theory["frames"](mode, f"meet{n}", 12)
            assert all(len(s) == 2 for s in steps[:4 * n + 2])
            assert not any(steps[4 * n + 2:])


def test_native_contacts_and_meeting():
    assert read["audit"]() == {
        "books": 22932, "openings": 252, "matched": 220350,
        "receipts": 201786, "issues": 201498, "meetings": 48, "followed": 36,
    }


def test_local_recognition_and_false_alarms():
    assert reader["inspect"]() == {
        "A recognized": 84, "A short": 60, "B recognized": 120, "B short": 24,
        "C recognized": 24, "C short": 12, "bounded": 12, "same centre": 48,
        "blank": 180, "approach": 48, "changed centre": 48, "return intervals": 1176,
        "passage confirmed": 60, "passage short": 24, "controls": 96, "false +": 36,
        "control different": 30, "control short": 6,
    }


def test_missing_closure_and_corruption():
    change = reader["first_change"]
    word = (0, 3, 5, 1, 2, 4, 5, 0, 1, 3)
    assert change("A", word) is None
    assert change("A", word + (2,)) == ("+", 1)
    assert change("A", word + (4, 2)) == ("-", 1)
    design, records = next(read["trials"]())
    books = read["local_books"](design, records)
    obs = read["cut"](design, records, books)
    obs[0][(0, 0)] = (2,)
    with pytest.raises(AssertionError):
        read["compare"](design, obs)
    records[0][0] = "08"
    with pytest.raises(AssertionError):
        read["local_books"](design, records)


def test_ordinary_local_reading():
    stock = run_path(str(ROOT / "stock.py"))
    raw = gzip.decompress(stock["FILE"].read_bytes())
    assert stock["verify"](raw) == {
        "census": 20199, "escape": 12037, "changed outside": 26, "different payload": 2,
        "checked stop": 13, "checked back": 9, "checked onward": 13, "checked sink": 4,
        "new reader changed": 13, "preset stop": 9, "preset back": 2, "preset onward": 10,
    }
    # The same incomplete group can include one contact and exclude another.
    x = bytes([0, 1, 2, 3, 5, 0, 1, 2])
    assert stock["report"](x, 0) == (1, 2)
    assert stock["report"](x, 1) is None
    assert stock["report"](bytes([0, 1, 2, 0]), 0) is None
    with pytest.raises(AssertionError):
        stock["report"](x[:-1], 0)


def test_sign_from_payment_books():
    lift = run_path(str(ROOT / "lift.py"))
    assert lift["audit"]() == {
        "positive": 120, "negative": 120, "blank": 72, "separate": 72, "cancelled": 24,
        "rejected": 24,
    }
    with pytest.raises(ValueError, match="unreadable"):
        lift["last"]([4, 3])
    with pytest.raises(ValueError, match="tied"):
        lift["reconstruct"]({(0, 0): [1], (1, 2): [2]})


def test_integral_turns_and_obstruction():
    from collections import Counter

    lift = run_path(str(ROOT / "lift.py"))
    # Whole turns of either sign on both sublattices, including overlapping edges.
    for a in range(-2, 3):
        for b in range(-2, 3):
            turns = {(3, 0): a, (3, 1): b, (-1, 1): a - b}
            rhs = Counter()
            for x, k in turns.items():
                rhs[x] -= 3 * k
                for y in lift["neighbours"](x):
                    rhs[y] += k
            assert lift["turns"](lift["reduced"](rhs)) == lift["reduced"](turns)
    # Zero total and dipole are insufficient. The second harmonic moment is nonzero.
    assert lift["turns"]({(0, 0): -2, (1, 2): 1, (-1, -2): 1}) is None


def test_separation_and_hidden_double():
    test = run_path(str(ROOT / "coincidence.py"))
    assert test["classify"]() == {
        2: {0: 464, 2: 40, 3: 8},
        3: {0: 336, 2: 64, 3: 48, 4: 16, 5: 8, 6: 16, 7: 8, 8: 8, 9: 8},
    }
    assert test["audit"]() == {
        "predictions": 10896, "changed": 894, "inside": 108, "hidden double": 24,
        "missed edge": 12, "impossible short count": 18,
    }


def test_recurrent_routes_and_two_probe_miss():
    probe = run_path(str(ROOT / "probe.py"))
    assert probe["routes"]["certify"]() == {(2, False): 128, (4, False): 768, (4, True): 1728}
    assert probe["audit"]() == {
        "books": 3648, "openings": 192, "arrivals": 192, "passed": 156,
        "fixed index misses": 72, ("first", None): 12, ("first", 0): 24, ("first", 1): 12,
    }


def test_one_missing_signature_in_fresh_trains():
    probe = run_path(str(ROOT / "probe.py"))
    assert probe["audit"](True) == {
        "books": 7296, "openings": 384, "arrivals": 768, "passed": 678,
        ("first", 0): 48, ("first", 1): 24, ("first", 2): 12,
        ("first", 3): 6, ("first", None): 6,
    }
    # With all settings present, the joint event happens only before first contact.
    paths = probe["route"](63, 24)
    assert paths[2][2, 1] == 2
    for t in (4, 8, 12, 16, 20):
        assert paths[t + 2][2, 1] == 1
    assert paths[-1] == probe["closed"](63, 23)


def test_six_stripe_joint_orbit_and_two_challenges():
    moving = run_path(str(ROOT / "moving.py"))
    table = moving["TABLE"]
    core, first = moving["routes"]["cycles"](table, 1)
    _, second = moving["routes"]["cycles"](table, 1, core)
    assert first & second == {(18, 0)}
    assert moving["certificate"]()[10] == {(0, 0): 2}
    for launch, meetings in [(1, (1, 1)), (2, (1, 1)), (3, (2, 2)), (7, (1, 1)), (11, (2, 1))]:
        frames = moving["route"](launch, 18)
        assert (frames[10][0, 0], frames[18][3, 0]) == meetings
    assert moving["audit"]() == {
        "books": 9432, "openings": 144, (1, 0): 36, (1, 1): 84, (1, 2): 24,
        (2, 0): 18, (2, 1): 48, (2, 2): 6,
    }


def test_directional_changes_and_ambiguous_returns():
    traffic = run_path(str(ROOT / "traffic.py"))
    stats, ties = traffic["audit"]()
    assert stats == {
        (1, "correct"): 86, (1, "wrong"): 29, (1, "unknown"): 29,
        (2, "correct"): 59, (2, "wrong"): 66, (2, "unknown"): 19,
        "all four": 2, ("double", True): 36, ("other", False): 108,
    }
    assert ties["returns", False] == (8, 76, 12, 12)
    assert ties["returns", True] == (12, 41, 12, 12)
    assert ties["forward", True] == (12, 39, 12, 12)
    assert ties["earlier", False] == (0, 0, 0, 0)
    # A missing closing issue cannot certify the third receipt group.
    assert traffic["detect"]([3, 0, 3, 4, 1, 5], []) is None
    assert traffic["detect"]([3, 0, 3, 4, 1, 5, 2], []) is True


def test_adjacent_changes_after_detector_selection():
    traffic = run_path(str(ROOT / "traffic.py"))
    stats, ties = traffic["audit"](True)
    assert stats == {
        (1, "correct"): 117, (1, "wrong"): 43, (1, "unknown"): 128,
        (2, "correct"): 91, (2, "wrong"): 129, (2, "unknown"): 68,
        "all four": 0, ("double", True): 71, ("double", None): 1,
        ("other", False): 208, ("other", True): 6, ("other", None): 2,
    }
    assert ties["returns", False] == (18, 136, 27, 27)
    assert ties["returns", True] == (26, 89, 26, 26)
    assert ties["forward", True] == (25, 82, 25, 25)
    assert ties["earlier", False] == (0, 0, 0, 0)

    # Check the contacts with the chart addresses, independently of chart steps.
    lab = traffic["run"]["moving"]["lab"]
    _, xy, _ = lab["chart"](202, 0)
    panel = traffic["run"]["probe"]["rim"](202, 0)
    adjacent = {(x, xy[h]) for x, u in panel.items() if not u % 2 and x != (0, 0)
                for h in lab["discs"]["near"](u // 2) if xy[h] in panel}
    assert {edge for edge, _, _ in traffic["run"]["trials"](True)} == adjacent


def test_finite_support_under_deformation():
    from collections import Counter

    test = run_path(str(ROOT / "enclosure.py"))
    project, witness = test["project"], test["witness"]
    lift = test["lift"]
    assert test["audit"]() == {"zero": 408, "enclosed": 24}
    # One sample can vanish even on a nonzero class.
    assert witness(project({(0, 0): 5, (1, -1): 2})) == 4
    # A nonzero raw residual can project to zero.
    assert project({(1, 0): -3, (0, 0): 1, (1, -1): 1, (2, 1): 1}) == {}
    # Add arbitrary full turns on both lanes, with and without a dipole.
    for a in range(-2, 3):
        for b in range(-2, 3):
            turns = {(1, 0): a, (-1, 1): b, (0, -2): a - b}
            rhs = Counter()
            for x, k in turns.items():
                rhs[x] -= 3 * k
                for y in lift["neighbours"](x):
                    rhs[y] += k
            assert witness(project(rhs)) is None
            rhs.update({(0, 0): 1, (-2, -1): -1})
            h = project(rhs)
            assert test["evaluate"](h, 3) == 21
            assert lift["turns"](lift["reduced"](rhs)) is None
            assert all(lo <= left and hi >= right for (lo, hi), (left, right)
                       in zip(test["bounds"](h), [(0, 0), (-1, 0), (-1, 0)], strict=True))


def test_matched_levels_and_receipt_priority():
    levels = run_path(str(ROOT / "levels.py"))
    assert levels["check_region"]() == 527085
    assert levels["comparison"]() == {
        "ordered": 1296, "reordered": 2016, "control": 1656, "different": 504,
    }


def test_paid_reversals_and_matching_tickets():
    rings = run_path(str(ROOT / "rings.py"))
    assert rings["audit"]() == {
        "books": 32976, "openings": 288, "equal books": 1260,
        (1, "blank"): 48, (1, "single"): 96, (1, "late"): 48,
        (1, "together"): 24, (1, "separated"): 72,
        (2, "blank"): 24, (2, "single"): 48, (2, "late"): 24,
        (2, "together"): 6, (2, "separated"): 42,
        ("date offset", -1): 57, ("date offset", 0): 57,
    }
    # Reversals before and after the first encounter, including an untouched guide.
    from itertools import product

    for bits in product((False, True), repeat=6):
        frames = list(rings["positions"](3, bits, 57))
        rings["verify_route"](frames, rings["doors"](bits))
        delayed = list(rings["positions"](5, bits, 57))
        for j in range(1, 7):
            assert (frames[8 * j + 2] == delayed[8 * j + 2]) == any(bits[:j - 1])
            assert (len(frames[8 * j + 2]) == 1) == (not any(bits[:j]))


def test_recover_launch_from_an_earlier_writers_credit():
    pages = run_path(str(ROOT / "pages.py"))
    assert pages["audit"]() == {
        "replayed pages": 864, "identified": 144, "local copies": 72,
        ("equal tapes", 1): 36, ("equal tapes", 3): 36,
        "available sites": 545, "common sites": 14,
    }
    identify = pages["identify"]
    assert identify("separated", (65277, 12), 65277) == 3
    assert identify("separated", (65277, 13), 65277) == 5
    assert identify("separated", (65183, 12), 65277) is None
    assert identify("single", None, 65277) is None


def test_detector_transfers_to_the_complete_sphere():
    test = run_path(str(ROOT / "reach.py"))
    stats = test["audit"]()
    for key in ((5, 15), (202, 15), (202, 26)):
        assert stats[key + ("first", "right")] == stats[key + ("second", "right")] == 72
        assert stats[key + ("equal tails",)] == 48
        assert stats[key + ("gap", 1)] == stats[key + ("gap", 2)] == 36
        # The apparent factor of two reverses with the order of the first receipts.
        increasing = 2 if key[0] == 5 else 1
        assert stats[key + ("priority", False, increasing)] == 36
        assert stats[key + ("priority", True, 3 - increasing)] == 36
    with pytest.raises(ValueError, match="no local pair"):
        test["date"](bytes([11, 8, 3]))
    with pytest.raises(AssertionError):
        test["date"](bytes([11, 0, 27]))


def test_response_on_both_panels():
    storage = run_path(str(ROOT / "storage.py"))
    storage["certification"]()
    for panel in storage["PANEL"]:
        keys = storage["calibration"](panel)
        assert len(keys) == 12
        assert storage["predict"](panel, keys, dict.fromkeys(panel, ())) == "missing"
        # A complete but foreign local cycle must not default to the nearest reading.
        foreign = (3, 0, 4, 1, 5, 2) * 5
        assert storage["predict"](panel, keys, dict.fromkeys(panel, foreign)) == "unknown"
    assert storage["setting"](3, 1, 1, 2) == (3, 1, False)
    assert storage["setting"](4, 0, 1, 2) == (3, 1, False)
    assert storage["setting"](4, 1, 1, 2) == (3, 1, True)


def test_opening_from_independent_tables():
    native = run_path(str(ROOT / "storage_run.py"))
    proof = native["proof"]
    for j in range(5):
        for bit in (0, 1):
            supply = native["initial"](3, j, bit)
            rows = proof["challenge"](j, bit, 0, 0)
            for x in set(supply).union(proof["PATCH"], *rows[:4]):
                u = proof["lane"](x)
                actual = supply.get(x, proof["moving"]["TABLE"][u][x[1] % 6])
                assert proof["departure"](rows, x, u) == actual
            assert sum(rows[0].values()) == sum(rows[1].values()) == j + bit


def test_paid_storage_on_both_levels():
    storage = run_path(str(ROOT / "storage.py"))
    stats = storage["audit"]()
    for level in (5, 202):
        assert stats[level, "early"] == 540
        assert stats[level, "prefixes"] == 7020
        assert stats[level, "escape"] == 36
        assert stats[level, 2, "right"] == 540
        for mode in range(3):
            assert not stats[level, "removed", mode, "both"]
    for k in (0, 1, 3):
        assert stats[202, k, "right"] == 540
    assert (stats[5, "agree"], stats[202, "agree"]) == (0, 540)
    assert stats[5, 0, "unknown"] == stats[5, 3, "unknown"] == 540
    assert (stats[5, 1, "wrong"], stats[5, 1, "right"], stats[5, 1, "unknown"]) == (66, 42, 432)


def test_extent_and_matched_ticket():
    storage = run_path(str(ROOT / "storage.py"))
    stats = storage["study"]()
    assert stats["same books"] == 2520
    assert stats["short"] == 8
    for level, size, expected in ((5, 15, 0), (202, 15, 0), (202, 21, 172),
                                  (202, 24, 180), (202, 25, 180)):
        assert stats[level, size, "both"] == expected
        assert stats[level, size, "exit", 0] == 180
        assert stats[level, size, "exit", 1] == (0 if size == 15 else 180)
        assert stats[level, size, "sender"] == stats[level, size, "prior"] == 180
        assert stats[level, size, "ticket", 10, 9] == stats[level, size, "ticket", 10, 10] == 6


def test_earlier_reports_and_joint_late_ties():
    storage = run_path(str(ROOT / "storage.py"))
    tables = storage["advance_tables"]()
    assert tuple(map(len, tables)) == (32, 40)
    empty = {x: () for panel in storage["PANEL"] for x in panel}
    assert storage["forecast"](tables, empty) == (None, None)
    stats, groups = storage["retrospective"]()
    assert stats[5, 15, "both"] == stats[202, 26, "both"] == 540
    for radius in (15, 21, 24, 25):
        assert stats[202, radius, "both"] == 180
    for mode in range(3):
        singles = 36 if mode == 2 else 0
        assert stats["control", mode, True, False] == singles
        assert stats["control", mode, False, False] == 108 - singles
        assert not stats["control", mode, True, True]
        assert not stats["control", mode, False, True]
    assert len(groups) == 8
    for cases in groups.values():
        assert len(cases) == 24
        assert sum(sum(c.values()) for c in cases.values()) == 90
        mixed = [c for c in cases.values() if len(c) > 1]
        assert len(mixed) == 2
        for bit in (0, 1):
            assert {(0, bit): 7, (-1, bit): 2} in mixed
        assert sum(sum(c.values()) - max(c.values()) for c in cases.values()) == 4


def test_forecast_on_new_radii():
    stats = run_path(str(ROOT / "storage.py"))["timing"]()
    for level, size in ((202, 16), (202, 18), (202, 14), (5, 14)):
        assert stats[level, size, "both"] == stats[level, size, "exit agreement"] == 180
        for name in ("five", "six", "exit"):
            assert stats[level, size, name, "right"] == 180
            assert not stats[level, size, name, "wrong"]
            assert not stats[level, size, name, "unknown"]


def test_work_rates_require_every_later_receipt():
    lab = run_path(str(ROOT / "half_rate/independent_time/loan.py"))
    pages = {"65180": ["0001", "", "040302"]}
    lab["same_future"](pages, {"65180": ["", "03", "040302"]})
    for damaged in ({"65180": ["", "03", "0403"]}, {}):
        with pytest.raises(AssertionError):
            lab["same_future"](pages, damaged)


def test_exterior_scale_uses_only_complete_outside_records():
    lab = run_path(str(ROOT / "half_rate/independent_time/rim.py"))
    _, _, rings, chart, _ = lab["LAYOUT"](5)
    ring = rings[1]
    _, _, pages, shots, _ = lab["load"]("aliases")[0]
    outside = {int(u): bytes.fromhex(w) for u, w in pages.items() if int(u) not in ring}
    read = lab["INV"]["crossings"]
    assert len(read(chart, ring, outside, 10)) == 10
    with pytest.raises(AssertionError):
        read(chart, ring, outside | {2034: b""}, 10)
    with pytest.raises(AssertionError):
        read(chart, ring, {u: w for u, w in outside.items() if u != 1941}, 10)
    # A reply requires a subsequent local issue. A controller cut cannot replace it.
    with pytest.raises(AssertionError):
        lab["bit"](bytes([3, 0, 4]), 1, 2)
    shots[0][0][1][3] ^= 8
    with pytest.raises(AssertionError):
        lab["shot"](chart, ring, lab["LAYOUT"](5)[1][1], 3, 0, 2, shots[0])


def test_exterior_phase_uses_three_books_from_the_same_shot():
    lab = run_path(str(ROOT / "half_rate/independent_time/one.py"))
    _, _, rings, chart, _ = lab["LAB"]["LAYOUT"](5)
    _, _, ordinary, shots, _ = lab["LAB"]["load"]("aliases")[0]
    panel = {u: bytes.fromhex(shots[2][1][str(u)][1]) for u in (1937, 1576, 1616)}
    read = lab["signature"]
    assert len(read(chart, rings[1], panel)) == 4
    with pytest.raises(AssertionError):
        read(chart, rings[1], panel | {2034: bytes.fromhex(ordinary["2034"])})
    with pytest.raises(AssertionError):
        read(chart, rings[1], panel | {1937: panel[1937][:5]})


def test_passive_prediction_survives_cut_but_rejects_borrowed_or_damaged_mark():
    lab = run_path(str(ROOT / "half_rate/independent_time/passive.py"))
    chart, at = lab["layout"](5, False)
    books = next(lab["trials"](lab["load"]()["5/0/0"]))
    panel = {u: books[u] for u in lab["READERS"]}
    read = lab["decide"]
    labels, cuts = read(chart, at, panel)
    prefixes = {u: books[u][:j+1] for u, j in cuts}
    assert read(chart, at, prefixes) == (labels, cuts)
    with pytest.raises(AssertionError):
        read(chart, at, panel | {2034: books[2034]})
    with pytest.raises(AssertionError):
        read(chart, at, prefixes | {2045: prefixes[2045][:-1]})
    # Flip a payload bit at A. The payer's matching issue has not changed.
    word = bytearray(books[2034])
    k = next(i for i, op in enumerate(word) if op % 8 >= 3)
    word[k] ^= 8
    with pytest.raises(AssertionError):
        lab["spend"](chart, at, books | {2034: bytes(word)})


@pytest.mark.parametrize("file", ["read.py", "transfer.py", "loan.py", "rim.py", "one.py", "passive.py"])
def test_work_rates_on_settled_books(file):
    run_path(str(ROOT / "half_rate/independent_time" / file))["check"]()


def test_exterior_timing_withholds_the_three_detectors():
    lab = run_path(str(ROOT / "half_rate/independent_time/read.py"))
    paths, readers, circuits, chart, _ = lab["LAB"]["layout"](202)
    row = lab["load"]()["202/0"]["ofo"]
    books, offers = lab["validate_release"](chart, circuits, "ofo", row)
    exterior = {u: books[u] for path in paths for u, _, _ in path}
    assert set(exterior).isdisjoint(set().union(*circuits))
    assert len(exterior) == 13
    check = lab["CLOCK"]["compare"]
    check(paths, circuits, chart, exterior, 6)
    u = readers[1][0]
    with pytest.raises(AssertionError):
        check(paths, circuits, chart, exterior | {u: books[u]}, 6)
    # Keep every door intact and change the payload of the first receipt.
    word = bytearray(exterior[64135])
    i = next(i for i, op in enumerate(word) if op % 8 == 3+chart[64135][1].index(64130))
    word[i] ^= 8
    with pytest.raises(AssertionError):
        check(paths, circuits, chart, exterior | {64135: bytes(word)}, 6)
    _, offer, _ = offers[str(u)][0]
    payee = str(chart[u][0][0])
    offer[1][payee] = offer[1][payee][2:]
    with pytest.raises(AssertionError):
        lab["bill"](u, chart, offer)


def test_elapsed_time_requires_strict_causal_extension():
    calendar = run_path(str(ROOT / "half_rate/independent_time/calendars.py"))
    # 1 pays 2. Only after hearing that payment can 2 reply.
    books = {1: bytes([0, 3]), 2: bytes([3, 0])}
    chart = {1: ([2], [2]), 2: ([1], [1])}
    stamps = {(1, 2, 1): 3, (2, 1, 1): 4}
    calendar["compare_books"](chart, books, [stamps])
    with pytest.raises(AssertionError):
        calendar["compare_books"](chart, books, [stamps | {(1, 2, 1): 4}])
