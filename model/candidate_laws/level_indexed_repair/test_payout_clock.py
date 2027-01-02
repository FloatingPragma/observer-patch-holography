"""Local clock and passive reader tests for payouts and single pulses."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

import pytest


HERE = Path(__file__).parent / "experiments" / "payout_clock"


def test_signed_prices_and_last_replies():
    clocks = run_path(str(HERE / "conversion.py"))
    assert clocks["check"]() == [
        (Q(1467, 1579), Q(76212, 80003), Q(23, 39)),
        (Q(231183, 240007), Q(52002, 53335), Q(116, 195)),
        (Q(1523, 1579), Q(1536, 1579), Q(77, 117)),
        (Q(235595, 240007), Q(236544, 240007), Q(155, 234)),
    ]


def test_occupied_energies_and_leakage():
    spec = run_path(str(HERE / "spectrum.py"))
    assert spec["prices"](257)[0] == (1027, 5, 2)
    spec["check"]()


def test_mark_clock_cannot_hide_a_changed_size():
    relay = run_path(str(HERE / "relay.py"))
    assert set(relay["check"]()) == {54, 72}
    source = relay["SOURCE"]
    key, opening, *cases = source["read"]()[0]
    trials = []
    for grants, words, raw in (cases[2], cases[3], cases[-1]):
        row, _ = source["measured"](words, key[0])
        marks = relay["marks_at_launch"](opening, key[0], grants, words, raw)
        trials.append((row, marks))
    # Forcing the very same initial ray on all preparations creates a
    # conflict at identical nominal dates.
    with pytest.raises(AssertionError):
        relay["compare"](trials, 20, 19, 54, 3, (0, 0, 0))


def test_identical_books_force_distinct_clock_ratios():
    twins = run_path(str(HERE / "twins.py"))
    assert twins["check"]() == [(30, 145), (150, 723), (210, 1013), (330, 1592)]


def test_small_tags_and_false_wraps():
    memory = run_path(str(HERE / "memory.py"))
    assert memory["check"]() == {4: 50, 8: 4, 16: 0, 32: 0}
    advance = memory["advance"]
    for local in range(32):
        for d in range(-15, 16):
            assert advance(10, 3, local, (local + d) % 32, 32) == max(0, d)
        for d in range(31):
            assert advance(40, 23, local, (local + d) % 32, 32) == d


def test_two_prices_and_three_station_assignments():
    rates = run_path(str(HERE / "rates.py"))
    rows = rates["check"]()
    assert rows == (
        [(10, 7, 7, 5), (2338, 2335, 2335, 2333), (8538, 3148, 3148, 8531)],
        [(5, 1, 7, 5), (2333, 2329, 2335, 2333), (8450, 3136, 3138, 8450)],
    )
    assert rates["bounds"](rows, Q(19, 20)) == (Q(45396, 45503), Q(132283, 137459))
    assert rates["bounds"](rows, Q(77, 79)) == (Q(363168, 364025), Q(534446, 544525))
    rates["transfer"]()


def test_relay_at_four_comparable_paths():
    paths = run_path(str(HERE / "paths.py"))
    assert paths["check"]() == [5, 2, 5, 2]


def test_reversed_intervals_on_identical_endpoint_books():
    cross = run_path(str(HERE / "cross.py"))
    assert cross["check"]() == [
        (Q(10, 31), Q(8, 21)),
        (Q(23, 61), Q(10, 31)),
    ]


def test_complete_local_books_on_one_pulse():
    local = run_path(str(HERE / "local.py"))
    assert local["check"]() == [(40, 208), (16, 94), (4, 22)]


def test_native_label_at_the_first_receipt():
    labels = run_path(str(HERE / "labels.py"))
    assert labels["check"]() == {
        (True, True): 51, (True, False): 13, (False, True): 56, (False, False): 35,
    }


def test_added_payment_and_balance_windows():
    fork = run_path(str(HERE / "fork.py"))
    assert fork["check"]() == {(5357, 5368): 155, (5521, 5160): 100, (5521, 5526): 55}
    balance = run_path(str(HERE / "balance.py"))
    assert balance["check"]() == {-1: 10, 0: 2, 1: 18}


def test_two_receivers_on_the_same_trips():
    nested = run_path(str(HERE / "nested.py"))
    assert nested["check"]() == {
        (4452, -1): 3, (4452, 1): 2, (4468, -1): 18, (4468, 0): 3, (4468, 1): 18,
    }
    read = nested["read_four"]
    priority = [4363, 4455, 4477]
    assert read([0, 1, 3, 4], (4363, 4455), priority) == 0
    assert read([0, 1, 3, 2], (4363, 4455), priority) == -1
    with pytest.raises(AssertionError):
        read([0, 1, 4, 3], (4363, 4455), priority)


def test_same_balance_with_opposite_inner_comparisons():
    mark = run_path(str(HERE / "mark.py"))
    assert mark["check"]() == {
        (True, True): 6, (True, False): 9, (False, True): 21, (False, False): 9,
    }


def test_unknown_balance_widths():
    seven = run_path(str(HERE / "seven.py"))
    assert seven["check"]() == {
        (4452, -1): 21, (4452, 0): 7, (4452, 1): 21,
        (4468, -1): 294, (4468, 0): 49, (4468, 1): 294,
    }


def test_relay_limits_the_advance():
    midway = run_path(str(HERE / "midway.py"))
    assert midway["check"]() == (18, 6, 90, 75)


def test_gaps_on_activated_clocks():
    gaps = run_path(str(HERE / "gaps.py"))
    assert gaps["check"]() == ({-1: 69, 0: 28, 1: 50}, {1: 9, 2: 10})


def test_common_clock_limits_beyond_trees():
    loops = run_path(str(HERE / "loops.py"))
    assert loops["check"]() == (520, Q(-1, 49), Q(1, 47))


def test_six_repeated_routes_constrain_visit_prices():
    prices = run_path(str(HERE / "prices.py"))
    assert prices["check"]() == (43, Q(11, 7), Q(28, 43), Q(21, 29))


def test_one_switch_with_an_unknown_delay():
    ring = run_path(str(HERE / "ring.py"))
    assert ring["check"]() == ((Q(277, 19916), Q(53, 4979)), Q(1, 383), Q(4, 761))


def test_three_observers_share_the_middle_of_their_trips():
    turns = run_path(str(HERE / "turns.py"))
    assert turns["check"]() == (43, 9, Q(1, 82))
    # At worker 1 the last departure uses neither its payer nor its first door.
    assert turns["flags"]([1, 2, 1, 3, 1, 4]) == [0, 0, 0, 0, 1]


def test_four_ratios_identify_five_step_prices_up_to_scale():
    calibration = run_path(str(HERE / "calibration.py"))
    assert calibration["check"]() == (5985, 4167, (Q(1053, 190), (3142, 3321, 3508, 4093)))
