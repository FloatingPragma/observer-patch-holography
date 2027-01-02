"""Audit scalar inversion, the two timing instruments and the spatial control."""

from itertools import product
from pathlib import Path
from runpy import run_path

import pytest


HERE = Path(__file__).resolve().parent / "experiments" / "clock_crossing" / "common_source"
SURVEY = run_path(str(HERE / "survey" / "verify.py"))
I, P = SURVEY["I"], SURVEY["P"]


def test_native_survey():
    SURVEY["check"]()


def test_payment_balance_at_the_phase_changes():
    totals = [0, 0]
    for name in ("signals", "pressure", "pairs", "ring"):
        runs = SURVEY["read"](name)
        if name == "pressure":
            runs = [r for pair in runs for r in pair]
        if name in ("pairs", "ring"):
            runs = [r["run"] for r in runs]
        for run in runs:
            for pulse in run["pulses"]:
                for w in SURVEY["A"]["tape"](pulse):
                    counts = SURVEY["D"]["balance"](w)
                    totals = [a+b for a, b in zip(totals, counts, strict=True)]
    assert totals == [59658, 17986]


def test_no_hidden_addresses():
    c = SURVEY["read"]("calibration")[0]
    turns = SURVEY["turns"](SURVEY["A"]["tape"](c["purchase"]))
    order = [(17*u+13) % 38 for u in range(38)]
    deposits = [6480*int(u in (21, 32, 22)) for u in order]
    counts = [turns[u] for u in order]
    _, graph = I["identify"](counts, deposits)
    target = SURVEY["read"]("forecast")["graph"]
    assert all(sorted(order[v] for v in row) == target[order[u]] for u, row in enumerate(graph))
    for u, step in product(range(38), (-1, 1)):
        corrupted = counts.copy()
        corrupted[u] += step
        with pytest.raises(ValueError):
            I["identify"](corrupted, deposits)


def test_two_design_columns_allow_a_different_labelled_map():
    old = run_path(str(HERE / "returns" / "books.py"))
    d = old["load"]()[0]
    variants = []
    for order in (list(range(38)), [0, 1, 4, 3, 2, *range(5, 38)]):
        graph = [sorted(order[v] for v in d["graph"][order[u]] if v < 38) for u in range(38)]
        variants.append(graph)
        for t in d["trials"][:2]:
            assert t["source"] in (21, 32)
            values = SURVEY["turns"](old["A"]["tape"](t))
            assert all(3*values[u]-sum(values[v] for v in row) == 6480*int(u == t["source"])
                       for u, row in enumerate(graph))
    assert variants[0] != variants[1]


def test_two_registers_without_the_contact_chart():
    original = SURVEY["read"]("pairs")[0]["run"]
    words = SURVEY["A"]["tape"](original["pulses"][0])
    entry = original["readers"][0]
    assert entry["pair"] == [6, 3]
    record = entry["reports"][0]
    own, peer = record["columns"]
    cut, start = record["cuts"]
    first = P["trip"](words[6], 3, own, peer, cut, start)
    assert first[2:] == (3, 1)
    # A fictitious report of the mark in the first position of both
    # books must change at least one of the tested readings.
    assert first != P["trip"](words[6], 3, [start+1]*len(own), [cut+3]*len(peer), cut, start)


def test_undercounted_return_and_unknown_laps():
    states = [(18, 12), (21, 14), (23, 16)]
    detector = SURVEY["D"]["obstructed"]
    assert detector(states) == 0
    assert detector(states[:2]+[(24, 16)]) is None
    for extra in product(range(-2, 3), repeat=4):
        a, b, c, d = (x+3*y for x, y in zip([3, 2, 2, 2], extra, strict=True))
        assert a*d != b*c


def test_start_side_does_not_enter_the_inverse():
    data = SURVEY["read"]("forecast")
    guaranteed, closes = SURVEY["H"]["certify"](data)
    assert len(guaranteed) == 1560 and len(closes) == 912 and closes <= guaranteed
    assert all(u != v and mark in (1, 2, 3) for u, v, mark in guaranteed)



def test_ten_reader_control():
    ring = SURVEY["G"]
    assert 0.54 < ring["controls"]() < 0.55
    # At 0.6 groups of allowed error the strict obstruction goes away.
    assert ring["margin"](16, 36, 44) < 0
    raw = SURVEY["read"]("ring")[0]["run"]
    words = SURVEY["A"]["tape"](raw["pulses"][0])
    measured = ring["read"](words, raw["readers"])
    # Displacing a single receipt while preserving the two group counters
    # breaks the finer, post hoc claim.
    a, reply, issues, groups = measured[2, 3, 1]
    measured[2, 3, 1] = a, reply+1, issues, groups
    with pytest.raises(AssertionError):
        ring["credit_check"](measured, 1)
