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


@pytest.mark.parametrize("key, expected", [
    ("3", (3082, 440, 440)),
    ("reverse", (3190, 494, 494)),
    ("2", (3816, 457, 457)),
    ("4", (3131, 464, 464)),
    ("202", (3144, 470, 470)),
    ("thin", (5837, 777, 569)),
])
def test_splitting_a_single_clock_interval(key, expected):
    from fractions import Fraction

    split = runpy.run_path(str(HERE / "split.py"))
    readings, errors = split["check"](key)
    assert readings == expected
    for (lo, hi), threshold in zip(errors, (29, 59, 90), strict=True):
        assert 100*lo > threshold and hi < 1
    whole, left, right = readings
    if left == right:
        exact = Fraction(16*left-whole, 16*left+whole)
        assert errors[0][0] <= exact <= errors[0][1]
    # A true fourth-power clock must fit the same partition test.
    known = {(a, b): (b-a)**4 for b in range(2, 14) for a in range(1, b)}
    assert split["error_bound"](known, 1, 0, False) == 0


def test_pulse_forecasts_and_single_page():
    read = runpy.run_path(str(HERE / "pulses/read.py"))
    assert read["check"]() == {"forecast": 24, "causal": 18, "recovered": 6}


def test_unknown_train_and_changed_report():
    comparison = runpy.run_path(str(HERE / "pulses/completion.py"))
    assert comparison["check"]() == (660, {"unchanged": 6, "changed": 6})
    load = comparison["R"]["BASE"]["OLD"]["load"]
    row = load(HERE / "pulses/timed.json.gz")[0][2]
    row[1][-1] += 1
    with pytest.raises(AssertionError):
        comparison["verify"](row)


def test_single_and_mixed_reference_delays():
    transfer = runpy.run_path(str(HERE / "pulses/transfer.py"))
    results = transfer["check"]()
    assert [r[1] for r in results] == [297, 660, 444, 472]
    assert results[1][2] == {0: 660}
    assert [r[2].get(3, 0) for r in results] == [192, 0, 48, 48]
    with pytest.raises(AssertionError):
        transfer["timing"]("HTh"*12)
    with pytest.raises(AssertionError):
        transfer["correct"](None, (0, 0, 0), {1})
