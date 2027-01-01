"""Two line records and the missing-payment controls on Level-Indexed Repair v0.1."""

from collections import Counter
from pathlib import Path
from runpy import run_path

import pytest


HERE = Path(__file__).parent / "experiments" / "clock_crossing" / "two_lines"
LABELS = run_path(str(HERE / "labels.py"))
D = LABELS["D"]
P = D["P"]
R = P["R"]


@pytest.mark.parametrize("key", list(R["DIGESTS"]))
def test_line_clocks(key):
    data = R["load"](key)
    rows, local = R["observe"](data)
    stats = R["scores"](rows, local)
    assert stats["intervals"] == 92 and stats["pairs"] == 2116
    strip = Counter()
    for arm, line in enumerate(data["lines"]):
        inside = {u: data["books"][str(u)] for u in line[1:-1]}
        size = P["STRIP"]["counter"](inside)
        for (index, i, n, x), (count, _, right) in rows.items():
            if index != arm:
                continue
            cut = size((line[7], i), (line[7+2*x], i+n))
            strip["same"] += cut == count
            strip["line"] += cut == n*n-x*x
            guess = R["predict"](cut, right[0]) if right else None
            if guess is not None:
                strip["answers"] += 1
                strip["correct"] += guess == right[1]
                strip["fractional"] += guess == "inconsistent"
    if key == "thin":
        assert stats == dict(intervals=92, pairs=2116, no_path=3, line=23, left=24,
                             right=19, complete=5, answers=75, correct=4, scored=1980,
                             product=272, positive=1521, same=20)
        assert strip == dict(same=70, line=20, answers=75, correct=4, fractional=59)
    else:
        assert stats == dict(intervals=92, pairs=2116, no_path=0, line=92, left=92,
                             right=92, complete=92, answers=76, correct=76, scored=2116,
                             product=2116, positive=1444, same=50)
        assert strip == dict(same=92, line=92, answers=76, correct=76, fractional=0)
        assert rows[0, 5, 5, 1] == (24, (4, 6), (6, 4))
        for i in (5, 6):
            assert R["same_station"](local[i, 1], local[i, 4]) == 4
            assert R["same_station"](local[i, 2], local[i, 2]) == 7


def test_quadratic_certificate():
    exact = run_path(str(HERE / "quadratic.py"))
    assert exact["check"]() == 361
    assert exact["check"](equal=True) == 85


@pytest.mark.parametrize("key", ["whole", "patch"])
def test_marks_and_unchanged_interior(key):
    assert P["series"](key) == dict(count=506, direct=506, direct_answers=418,
                                    direct_correct=418, grouped=302, grouped_answers=412,
                                    grouped_correct=232)
    late = 6 if key == "patch" else 0
    assert D["check"](key) == dict(dates=270, measured=270, ack=270, clock_and_echo=270,
                                   carrier=270, returned_late=late, tip_late=late,
                                   skipped=late, group_matches=81-late)


@pytest.mark.parametrize("key", ["whole", "patch"])
def test_persistent_source(key):
    counts, misses = LABELS["check"](key)
    assert misses == ([] if key == "whole" else
                      [(2106, 2414, 7, 5, 8)]*2 + [(2124, 2418, 7, 5, 8)]*2)
    assert counts["read"] == counts["agree"] == 450
    assert counts["date"] == counts["echo"] == 450-len(misses)
    assert counts["credit_change"] == 137 and counts["date_change"] == 0
    assert counts["delayed"] == 6+len(misses)
    results, errors, _ = LABELS["verify_routes"](key)
    assert errors == ([(5, 5, 1450, 1440, 3, 4)] if key == "whole" else [])
    assert results["date"] == results["echo"] == results["doors"] == 120-len(errors)
    assert results["read"] == results["timed"] == 120


def test_change_payload_before_any_local_payment_is_missing():
    results, errors, late = LABELS["verify_routes"]("follow")
    assert not errors
    assert results == dict(read=50, date=50, echo=50, doors=50, timed=50,
                           same=5, late=11, mixed=4)
    assert late == [(d, u, 1452) for d, group in (
        (3, [1442]), (5, [1440]), (7, [2112]), (9, [2116, 2208, 2438]),
        (11, [2130, 2210, 2212, 2456, 2460])) for u in group]


def test_receiver_detects_a_changed_packet():
    base = R["load"]("whole")
    row = LABELS["load"]("follow", "route")[0]
    raw = bytearray.fromhex(row["books"]["1455"])
    raw[0] ^= 8
    row["books"]["1455"] = raw.hex()
    with pytest.raises(AssertionError):
        LABELS["audit"](row, base, 1455, row["sources"])


def test_clock_comparison_survives_the_remote_switch():
    full = [(3223, 792), (1560, 780)]
    gap = [(3615, 597), (1176, 589)]
    assert LABELS["switch_test"]() == [
        (0, False, full), (0, True, full), (11, False, gap), (11, True, gap),
    ]
