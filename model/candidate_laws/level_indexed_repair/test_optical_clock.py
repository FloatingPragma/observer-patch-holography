"""Verify the optical clock comparisons without invoking the simulator."""

from fractions import Fraction
from pathlib import Path
import runpy

import pytest

HERE = Path(__file__).parent / "experiments" / "return_comparison" / "optical"
REPORTS = runpy.run_path(str(HERE / "reports.py"))
JOINT = REPORTS["joint"]
R = JOINT["R"]
RES = runpy.run_path(str(HERE / "resolution.py"))


def test_before_return():
    panels = R["load"]()
    tally = R["check"](panels)
    assert sum(tally.values()) == 366
    assert tally["return", "tie"] == 40
    assert tally["replacement", "tie"] == 10
    assert tally["direct", "tie"] == 14
    assert tally["miss", "single"] == 50
    for error, separated in [(9, True), (10, False)]:
        lo, hi = R["ratio_bounds"](Fraction(error, 100))
        assert lo * hi == 1
        assert (hi**2 < Fraction(15, 7)) == separated
    with pytest.raises(ValueError):
        R["ratio_bounds"](Fraction(1, 2))

    # A missing receipt invalidates the comparison even if T still reads a tie.
    records = panels[0]["trials"]["return/0/0/0"][0][1]
    records[str(R["X"])] = records[str(R["X"])][2:]
    with pytest.raises(AssertionError):
        R["verdict"](panels[0], ("return", 0, 0, 0))


def test_turnaround():
    panels = JOINT["load"]()
    counts = JOINT["check"](panels)
    assert sum(counts.values()) == 54
    assert counts[None, None] == counts[None, JOINT["M"]] == counts[None, JOINT["H"]] == 4
    reports = REPORTS["load"]()
    assert REPORTS["check"](panels, reports) == [(2, 3, 3), (3, 2, 3), (4, 4, 6), (4, 5, 6)]
    # A changed last report leaves the first-receipt predictions intact.
    reports[1]["2/1/10/both"][3][1][0][-1] += 1
    with pytest.raises(AssertionError):
        REPORTS["check"](panels, reports)


def test_extended_instrument():
    panels = RES["load"]()
    tally = RES["check"](panels)
    for i in range(2):
        diff, changed = RES["check_pair"](panels[i], panels[i+2])
        assert len(diff) == 13
        assert changed == {
            "32670773": 146, "32670805": 686, "32670841": 164, "32677063": 796,
            "32677083": 722, "32677086": 722, "32671009": 814,
        }
    assert tally["miss"] == 6
    assert tally["ladder", "tie"] == 150
    assert tally["ladder", "science"] == tally["ladder", "reference"] == 144
    assert tally["switch", "tie"] == 384
    assert tally["switch", "science"] == 48
    assert tally["switch", "reference"] == 96
    for arm in ("before", "after", "return"):
        assert tally["distinct", arm] == 318
    # Reusing a local slot number on the wrong chart changes the inferred payer.
    station = "32677083"
    key = "before/24/24"
    panels[2]["trials"][key][0][1][station] = panels[0]["trials"][key][0][1][station]
    with pytest.raises(AssertionError):
        RES["check_pair"](panels[0], panels[2])


def test_costs_and_mass_sensitivity():
    ladder = RES["windows"](12)
    fixed = RES["windows"](12, common=True)
    leaves = RES["switch_bounds"](7)
    for (lo, hi), square, target in [
        (ladder, Fraction(6, 175), Fraction(6, 7)),
        (fixed, Fraction(13, 405), Fraction(13, 15)),
        (leaves, Fraction(3, 52), Fraction(3, 4)),
    ]:
        assert lo * hi == 1 and hi**2 < Fraction(15, 7)
        assert (hi**2-1)/(9*hi**2-1) == square
        assert (hi+1)/(3*hi-1) == target
    assert RES["windows"](5)[1]**2 > Fraction(15, 7)
    assert RES["switch_bounds"](6)[1]**2 > Fraction(15, 7)
    assert RES["crossed_bounds"](12)[1] == Fraction(169, 144)
    for k in (2, 6, 12, 31):
        for shared, bound in ((False, RES["crossed_bounds"](k)[1]),
                              (True, RES["windows"](k, True)[1])):
            near = RES["limiting_example"](k, Fraction(1, 10**8), shared)
            assert 0 < bound-near < Fraction(1, 10**6)
    with pytest.raises(ValueError):
        RES["windows"](1)
    with pytest.raises(ValueError):
        RES["switch_bounds"](2)
    with pytest.raises(ValueError):
        RES["crossed_bounds"](1)
    for i in range(7):
        a = 1 << i
        off = set(RES["selected"]("mask0"))
        full = set(RES["selected"]("mask127"))
        single = set(RES["selected"](f"mask{a}"))
        omit = set(RES["selected"](f"mask{127-a}"))
        assert len(single - off) == 1 and single - off == full - omit
        assert single & omit == off and single | omit == full
    for factor in (Fraction(3, 2), 5, 1000):
        for setting, n in RES["settings"]():
            m = len(RES["selected"](setting))
            assert RES["alternative"](m, n, True, factor) == (
                "tie" if m == n else "science" if m < n else "reference"
            )
