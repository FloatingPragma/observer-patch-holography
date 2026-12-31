"""What can two local rhythms and the causal order establish about time?"""

from fractions import Fraction
from itertools import product
from math import gcd
from pathlib import Path
from runpy import run_path

ECHOES = (Path(__file__).parent / "experiments" / "source_cone_geometry" / "arrivals"
          / "reciprocity" / "replies" / "pulses" / "echoes")


def test_sharp_local_agreement_and_repeat_limit():
    c = run_path(str(ECHOES / "read.py"))
    for p, q in (*product(range(1, 13), repeat=2), (8, 21), (3, 55)):
        d = gcd(p, q)
        assert c["connections"](p, q, p+q-d) == d
        assert c["connections"](p, q, p+q-d-1) == d+1
        templates = {0: (1,)+(0,)*(p-1), 1: (1,)+(0,)*(q-1)}
        positions = c["table"](templates)
        period = p*q//d
        assert len(positions) == period
        origin = p*q
        streams = {v: w*(2*origin+2) for v, w in templates.items()}
        for k in range(period+1):
            assert c["read"](streams, templates, origin-1+k, positions) == k % period


def test_two_books_and_two_kinds_of_supply_failure():
    c = run_path(str(ECHOES / "read.py"))
    assert c["check"]() == {
        ("full", (8, 21), True): 24, ("traffic", (8, 21), True): 24,
        ("loss", (0, 21), False): 4,
        (197, None, (8, 21), True): 24, (774, None, (3, 55), True): 24,
        (197, 32, (8, 21), True): 8, (774, 32, (3, 55), True): 8,
        (197, 214, (8, 0), False): 4, (774, 214, (3, 55), True): 4,
    }


def test_direct_and_detoured_returns_and_shifted_reconstruction():
    scores = run_path(str(ECHOES / "route.py"))["check"]()
    assert scores["shared_arrivals"] == 72
    for name, count, away, home, waits, length, shifted, late in [
        ("full_direct", 4800, 0, 0, 0, 0, 0, 0),
        ("full_detour", 14400, 0, 0, 0, 5812, 0, 0),
        ("cut_direct", 1600, 72, 140, 140, 140, 280, 280),
        ("cut_detour", 4800, 196, 356, 432, 2218, 856, 688),
    ]:
        assert scores[name] == count
        assert scores[name+"_away_miss"] == away
        assert scores[name+"_return_miss"] == home
        assert scores[name+"_wait_miss"] == waits
        assert scores[name+"_length_miss"] == length
        assert scores[name+"_shift_miss"] == shifted
        assert scores[name+"_shift_return_miss"] == late
    assert scores["full_direct_times", 7] == 4800
    assert scores["cut_direct_times", 8] == 140
    assert scores["cut_detour_times", 15] == 2


def test_exact_order_bounds_and_change_of_units():
    b = run_path(str(ECHOES / "bounds.py"))
    regular = Fraction(29, 30), Fraction(30, 29)
    late = Fraction(202, 209), Fraction(30, 29)
    assert b["check"]() == {
        (None, regular, (-4, 3)): 24, (32, regular, (-4, 3)): 4,
        (32, late, (-4, 3)): 4,
    }
    # Exchanging observers must reciprocate the period ratio.
    lower = [(0, 4), (206, 210)]
    upper = [(4, 1), (210, 207)]
    assert b["interval"](lower, upper) == late
    assert b["interval"]([(j, i) for i, j in upper], [(j, i) for i, j in lower]) == (
        1/late[1], 1/late[0])
