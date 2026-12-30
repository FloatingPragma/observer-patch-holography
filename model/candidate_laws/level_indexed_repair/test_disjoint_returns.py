"""Exact interval checks for the two disjoint Level 202 groups."""

from pathlib import Path
from runpy import run_path

import pytest

HERE = (Path(__file__).parent / "experiments/collective_current/phase_transport"
        / "radiated_phase/crest_clocks/third/on_ticket/outside/arms")
PREDICT = run_path(str(HERE / "predict.py"))
LAB = PREDICT["LAB"]


def test_transfer_and_unchanged_word():
    run_path(str(HERE / "read.py"))["check"]()


def test_price_limit_and_each_one_direction_control():
    run_path(str(HERE / "price.py"))["check"]()


def test_price_assignment_and_exact_optical_limit():
    witness = run_path(str(HERE / "conversion.py"))
    witness["totals"]()
    witness["trains"]()


def test_prediction_without_second_group():
    row = PREDICT["load"]()["62/1"]
    # Remove the other books, even the membership list. P only gets F's
    # release ordinals. Check another elimination order on reversed books.
    marks = PREDICT["release"](row)
    keep = list(reversed(row["arms"][0]))
    alone = {"arms": [keep], "books": {str(u): row["books"][str(u)] for u in keep}}
    values = PREDICT["reader"](alone, 0, marks)
    j = marks.index((193, 193))
    assert marks[j+1] == (194, 194)
    assert values[0, 1] == (4, True) and values[j, j+1] == (8, True)


def test_ratio_needs_circuit_closure():
    span = LAB["Circuits"]([{1: 2, 2: -1, 3: -1}, {2: 3, 3: -3}])
    # The first row alone cannot decide the individual differences.
    assert not span.reduce({1: 1, 3: -1})
    assert span.reduce({1: 1, 4: -1})
    assert LAB["Circuits"]([{1: 2, 2: -1, 3: -1}]).reduce({1: 1, 3: -1})


def test_signed_steps_need_consistent_paths():
    # A direct passage and a two-step route to the same ticket disagree.
    graph = {1: [(2, "a", 1), (3, "b", 1)],
             2: [(1, "a", -1), (3, "c", 1)],
             3: [(1, "b", -1), (2, "c", -1)]}
    with pytest.raises(AssertionError):
        LAB["paths"](graph)
