"""Local clock and passive reader tests for command one."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

import pytest


HERE = Path(__file__).parent / "experiments" / "payout_clock"


def test_signed_prices_and_last_replies():
    clocks = run_path(str(HERE / "conversion.py"))
    assert clocks["check"]() == [
        (Q(1467, 1579), Q(76212, 80003)),
        (Q(231183, 240007), Q(52002, 53335)),
        (Q(1523, 1579), Q(1536, 1579)),
        (Q(235595, 240007), Q(236544, 240007)),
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
