"""Exercise clock transfer, record matching and the finite volume bound."""

from pathlib import Path
import runpy

import pytest

HERE = Path(__file__).parent / "experiments" / "interval_clock"
SURVEY = runpy.run_path(str(HERE / "survey.py"))
METRIC = runpy.run_path(str(HERE / "metric.py"))
COVER = runpy.run_path(str(HERE / "cover.py"))


@pytest.mark.parametrize("key, expected", [
    ("2", (3818, 331, 627)),
    ("3", (3084, 238, 502)),
    ("reverse", (3192, 238, 532)),
    ("4", (3133, 235, 505)),
    ("202", (3146, 235, 563)),
])
def test_interval_and_receipt_cover(key, expected):
    scores, _, _ = SURVEY["check"](key)
    assert scores["intervals"] == 45
    assert COVER["check"](key) == expected


def test_reciprocity_paths_and_uneven_clock_errors():
    ranks, (minimum, maximum) = METRIC["check"]()
    assert len(ranks) == 5 and set(ranks.values()) == {17}
    assert minimum > maximum


def test_sparse_traffic():
    totals, outcomes, _ = SURVEY["check"]("thin")
    assert totals["matched"] == 40
    assert outcomes[1, 3] == 1


def test_certificates_reject_changed_readings_and_an_endpoint():
    data = SURVEY["BOOKS"]["load"]("3")
    book = SURVEY["BOOKS"]["Books"](data)
    data["echoes"][0][2][2] += 1
    with pytest.raises(AssertionError):
        SURVEY["echoes"](data, book)
    origin = data["mounting"]["origin"]
    events = {(origin, 3)}
    with pytest.raises(AssertionError):
        COVER["verify"](book, events, {(origin, 1): events})


def test_reference_and_hand_orders():
    reader = runpy.run_path(str(HERE / "reference/read.py"))
    assert reader["check"]()["accepted"] == 2106
    data = reader["load"]()
    # Delete one side of the first payment.
    frame = data["shots"]["0"][0][0][0]
    for pair in frame:
        if pair[0] == 0:
            pair[1] = pair[1][2:]
    with pytest.raises(AssertionError):
        reader["read"](data)


def test_controlled_turns_and_reference_limit():
    from fractions import Fraction

    tally, payments = runpy.run_path(str(HERE / "reference/turns.py"))["check"]()
    assert tally == {0: 36, 1: 108, 2: 324, 3: 252}
    assert payments == 12672
    cases, sharp = runpy.run_path(str(HERE / "reference/bound.py"))["check"]()
    assert cases == 729 and sharp == Fraction(3, 13)
