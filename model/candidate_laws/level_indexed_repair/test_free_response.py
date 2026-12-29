"""Reproduce the receipt-only comparison, including the indistinguishable controls."""

from ast import literal_eval
from pathlib import Path
import subprocess
import sys


HERE = Path(__file__).parent / "experiments/free_response"


def isolated(reader):
    return subprocess.check_output(
        [sys.executable, "-IBS", str(HERE / reader)], text=True
    ).splitlines()


def test_books_collisions_and_clock():
    clean, collisions, races = map(literal_eval, isolated("read.py"))
    assert clean == dict(full=1248, repurchase=624, vacant=48, late=72,
                         source=1872, station=1872)
    assert collisions == {(0, 1): 62, (0, 2): 12, (1, 1): 74}
    assert races == dict(identical=36, shifted=15)


def test_minimum_and_counterexamples():
    assert isolated("limits.py") == ["Successful five-mark placements: 81"]


def test_pair_response_and_split():
    rows = [tuple(map(int, row.split())) for row in isolated("pair_read.py")]
    assert rows == [(2, 11, 28, 446, 390), (3, 12, 29, 468, 410),
                    (4, 12, 28, 456, 400), (202, 11, 30, 470, 410)]


def test_opposite_lane_reach():
    lines = subprocess.check_output(
        [sys.executable, "-IB", str(HERE / "reach.py")], text=True
    ).splitlines()
    assert lines[:4] == ["2 320 1 0", "3 1280 2 0", "4 5120 5 240", "5 20480 10 1200"]
    assert lines[4] == f"202 2919456000 of {20 * 4**202}"


def test_joint_signed_transfer():
    assert isolated("composite/verify.py") == ["12 paired transfers and their controls verified"]
    assert isolated("composite/sources.py") == ["660 [((3, 15), 6), ((16, 15), 6)]"]
    assert isolated("composite/continuation.py") == ["12 checks of the fourfold relation"]


def test_two_task_bound():
    limits, controls = isolated("composite/bound.py")
    assert literal_eval(limits) == [(0, 3), (6, 6), (12, 9), (18, 6), (24, 9), (30, 3)]
    assert controls == "12 two-register controls"


def test_whole_sphere_price_freedom():
    lines = isolated("composite/levels.py")
    assert [row for row in lines if not row.startswith(" ")] == [
        "0 4 0 []",
        "1 4 0 [('choice', 1, 33), ('choice', 3, 3), ('excluded', 0, 66)]",
        "2 4 5 [('choice', 1, 325), ('choice', 3, 153), ('choice', 9, 4), ('excluded', 0, 311)]",
        "3 10 0 [('choice', 729, 3441), ('excluded', 0, 13)]",
        "4 1 4642 [('excluded', 0, 9190), ('forced', 1, 332)]",
    ]
    assert any("forced fit 12 540 " in row for row in lines)


def test_paid_questions():
    page = (HERE / "composite/ANSWERS.md").read_text(encoding="utf-8")
    rows = [" ".join(row.replace("|", " ").split())
            for row in page.splitlines() if row.startswith("| 3")]
    assert len(rows) == 6
    assert isolated("composite/listen.py") == [row for row in rows for _ in range(2)]


def test_distant_arms_and_ink_bound():
    counts, = isolated("composite/receive.py")
    assert literal_eval(counts) == dict(pair=2200, blank=2200, serial=4000, misses=440)
    assert isolated("composite/inks.py") == ["0 1", "1 10", "2 45", "3 120", "4 210", "5 252"]


def test_unknown_launch_gap():
    excluded, counts = isolated("composite/gaps.py")
    assert literal_eval(excluded) == {"no first arm": 11, "ambiguous": 10}
    assert literal_eval(counts) == (36000, 37, 739, 39)


def test_common_reference_includes_the_changed_hand():
    counts, = isolated("composite/donors.py")
    assert literal_eval(counts) == {
        "prepared": 160, ("V", False): 638, ("Z", False): 382, ("Z", True): 256,
    }


def test_five_contact_upper_bound():
    exclusions, = isolated("composite/maximum.py")
    bounds, pairs, centres = literal_eval(exclusions)
    assert bounds == [(0, 297), (6, 552), (12, 762), (18, 510), (24, 726), (30, 225)]
    assert pairs == [(2, 24), (3, 24), (4, 3), (5, 12)]
    assert centres == 45


def test_five_contact_reunion():
    rows = [tuple(map(int, row.split())) for row in isolated("composite/reunion.py")]
    assert rows == [
        (32674362, 32676953, 32676930, 32676940, 32676958, 1),
        (32674394, 32674425, 32674412, 32674430, 32674402, 2),
        (32676894, 32670721, 32670726, 32676864, 33358336, 1),
        (32676938, 32676887, 32676884, 32676880, 32676882, 2),
        (33360896, 32674323, 33360908, 32674332, 32674326, 2),
        (33360904, 32674381, 33360946, 32674382, 32674392, 1),
    ] * 2
    assert isolated("composite/spheres.py") == [
        "1 0 0 0 0", "2 4 556 32 0", "3 0 31 3044 0", "4 4300 8739 0 28",
    ]


def test_two_signs_at_one_aperture():
    counts, = isolated("composite/together.py")
    assert literal_eval(counts) == [
        ((False, False), 3), ((False, True), 3), ((True, False), 3), ((True, True), 3)
    ]


def test_positive_alternative_to_waiting_for_silence():
    counts, = isolated("composite/reply.py")
    assert dict(literal_eval(counts)) == {
        ("ask", False): 48, ("ask", True): 24, ("early", True): 72,
        ("late", False): 48, ("late", True): 24,
    }


def test_two_live_jobs_cannot_clear_the_aperture():
    counts, = isolated("composite/residue.py")
    assert literal_eval(counts) == {
        ("SPLIT", 3): 6, ("DOUBLE", 4): 6, ("DOUBLE", 6): 6, "controls": 78,
    }


def test_two_delivered_credits_identify_a_joint_catch():
    counts, = isolated("composite/clocks.py")
    together, delayed = literal_eval(counts)
    assert together == {(True, False): 2400, (False, False): 2136, (True, True): 24}
    assert delayed == {(True, False): 5152, (False, False): 9550, (True, True): 4}


def test_opposite_launch_signs_on_identical_local_clock_books():
    counts, = isolated("composite/exchange.py")
    assert literal_eval(counts) == {
        (32674360, 32674364, 32674367): 2,
        (32676866, 32676876, 32676889): 2,
        (33360944, 33360993, 33360998): 2,
    }
    assert isolated("composite/neighbours.py") == ["126"]


def test_timed_grants_and_two_unit_clock_probe():
    counts, = isolated("composite/echo_check.py")
    assert literal_eval(counts) == {
        ("after", 1): 18, ("local", 1): 18, ("after", 2): 6, ("local", 2): 6,
        "one": 1260, "same": 18, "miss": 6,
    }


def test_three_launch_signs_on_two_door_settings():
    counts, = isolated("composite/cross_check.py")
    assert literal_eval(counts) == {"none": 36, "local": 36, "after": 36}


def test_donor_credit_with_and_without_a_known_second_arm():
    fixed, all_pairs, design, staggered, predicted = map(
        literal_eval, isolated("composite/relay_check.py")
    )
    assert fixed == {"trials": 748, "reference": 36, "accepted": 48}
    assert all_pairs == {
        "trials": 23692, (0, 0): 470, (0, 2): 54, (2, 2): 12,
        (1, 1): 12, (0, 1): 32, "confirmed": 48,
    }
    assert design == {(0, 0): 470, (2, 2): 66, (1, 1): 44}
    assert staggered == {
        "trials": 46636, (0, 0): 908, (0, 1): 134, (1, 2): 6, (0, 2): 98,
    }
    assert predicted == {
        (0, 0): 908, (1, 1): 110, (1, 2): 18, (2, 2): 86, (0, 1): 24,
    }


def test_remaining_launch_gaps_and_seven_contact_obstruction():
    counts, = isolated("composite/timing.py")
    assert literal_eval(counts) == {
        "trials": 446180, (0, 0): 6134, (1, 1): 1364, (2, 2): 1586,
        (1, 0): 408, (2, 1): 72, (0, 2): 240, (2, 0): 432,
        (0, 1): 240, (1, 2): 72, "opposite": 12,
    }
