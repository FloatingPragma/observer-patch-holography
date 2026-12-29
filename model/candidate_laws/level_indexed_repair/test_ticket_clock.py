"""Cross-check observer contact timing and lower bounds on dial size."""

from fractions import Fraction
from math import ceil
from pathlib import Path
from runpy import run_path

import pytest


HERE = Path(__file__).parent / "experiments/collective_current/two_remaining"
search = run_path(str(HERE / "ticket_search.py"))
reader = search["reader"]
books = search["books"]
dial = run_path(str(HERE / "dial.py"))


@pytest.fixture(scope="module")
def calibrated():
    data = books["read"]()
    books["original"](data)
    return data, reader["calibrate"](data, books["TRAIN"])


def test_return_with_unknown_delays(calibrated):
    data, trained = calibrated
    single = reader["calibrate"](data, [2942], widths=True)
    by_width = reader["example"](data, single, widths=True)
    by_name = reader["example"](data, trained)
    assert len(trained) == 12220
    assert by_width[67, 239][0] == 82 and by_name[67, 239][0] == "payers"
    for results in (by_width, by_name):
        assert results[67, 1][0] == 1
        assert [results[k][0] for k in [(70, 250), (76, 257), (106, 245)]] == [82] * 3
        assert results[76, 179][0] == 3
        assert results[76, 179][1] == results[76, 257][1] == bytes.fromhex("fdf9fcfafbf8fd")
    assert by_name[76, 260] == (171, by_name[76, 257][1])
    # Equal contact gaps from equal sectors can also end at different sectors.
    sites = books["unpack"](data, 2942)
    times, nodes, _ = reader["comparison"](sites, trained)
    for i, j, s, t in [(150, 153, 384, 388), (179, 182, 426, 429)]:
        a, b = (76, i), (76, j)
        assert nodes[a] == (s, (67,)) and nodes[b] == (t, (67,))
        assert reader["compare"](times, nodes, a, b) == 3


def test_disjoint_reports_and_grade_control(calibrated):
    data, trained = calibrated
    totals, pairs, examples = search["score"](data, trained)
    assert totals == dict(queries=2781, hit=1625, multiple=1625, linked=1625,
                          first_payers=607, second_payers=548, second_path=1,
                          credit_wrong=112, credit_miss=631)
    assert pairs == {(70, 76): 619, (70, 106): 526, (76, 106): 480}
    assert examples["wrong"][:8] == (2986, 70, 76, 33, 33, 68, 69, 70)
    assert search["grade_control"](data) == dict(
        queries=2781, unique=2755, equal_ordinal=2171, equal_offset=2241)


def test_delay_equations_leave_unseen_contacts_free():
    # A two-contact clock. An extra directed type goes to an isolated event.
    outward, inward = (0, 1), (1, 0)
    labels = {outward: [(0, 1), (2, 3)], inward: [(1, 2)],
              (1, 2): [(1, 4)], (2, 1): [(4, 5)]}
    keys, residuals = reader["close"](labels, 6, outward, inward)
    assert (2, 1) not in keys
    assert residuals.root(0) == residuals.root(4) != residuals.root(5)


def test_all_clock_bounds():
    results = {}
    for case, sites in dial["samples"]():
        row = []
        for model in ("payers", "widths", "station"):
            groups = dial["groups"](sites, model)
            witnesses = dial["differences"](groups)
            start, end, lower = dial["longest"](witnesses)
            # Independent lag set using shifts of the three sector bit masks.
            found = 0
            for group in groups:
                bits = [0, 0, 0]
                origin = min(h for _, h, _ in group)
                for _, h, k in group:
                    bits[k % 3] |= 1 << ((h - origin) // 2)
                for _, h, k in group:
                    other = bits[(k + 1) % 3] | bits[(k + 2) % 3]
                    found |= other >> ((h - origin) // 2)
            assert found == sum(1 << d for d in witnesses)
            assert lower - 1 == max(map(len, bin(found)[2:].split("0")))
            if model == "payers" and case[0] == 202:
                assert start == 2 and end == lower
                m = end // 2 + 1
                error = Fraction(1, 100)
                assert ceil(m / (1 + 4 * (m - 1) * error * (1 - error))) == 24
            row.append(lower)
        results[case] = row
    assert results == {
        (0, 7481): [1, 1, 66], (1, 7481): [126, 127, 276],
        (2, 7481): [860, 910, 1284], (202, 7481): [537, 546, 952],
        (202, 7482): [773, 774, 890], (202, 7483): [765, 805, 896],
    }


def test_three_observer_certificate():
    three = run_path(str(HERE / "three.py"))["three"]
    cases = dict(dial["samples"]())
    for seed, k in [(7482, 262), (7483, 242)]:
        for relay in (8, 10):
            panel = {h: cases[202, seed][h] for h in (0, 3, relay)}
            assert three(panel, relay) == (k, 27, (2, k - 26), k - 26)
            near, priority, raw = panel[3]
            tape = bytearray.fromhex(raw)
            i = next(i for i, x in enumerate(tape) if x & 7 == near.index(relay))
            tape[i] ^= 8
            panel[3] = near, priority, tape.hex()
            with pytest.raises(AssertionError):
                three(panel, relay)
