"""Detector controls for winding and for the interval on direct paths."""

import pytest
from .route import bends
from .reunion import read_track
from .scale import analyze


def test_three_cycles_when_the_longest_excursion_wraps():
    homes = [0]
    for a, b in [(1, 4), (2, 2), (4, 1)]:
        for i in [1] * a + [-1] * b:
            homes.append((homes[-1] + i) % 3)
    assert bends(homes) == [(1, 4), (2, 2), (4, 1)]
    with pytest.raises(ArithmeticError):
        bends(homes[:4])


def test_blinded_predictor_keeps_the_failed_shortcut():
    record = dict(
        impact=[(1, 4), (0, 0)],
        terminal=(56, 15),
        m2=3360,
        durations=[(74, 6, 60), (71, 1, 56), (71, 1, 56)],
        clock=False,
        rest=False,
        reading=None,
    )
    score, miss = analyze(record)
    assert miss == ["speed0", "time"] and score["forecast"] == 0
    record["durations"] = [(74, 46, 60), (71, 41, 56), (71, 41, 56)]
    score, miss = analyze(record)
    assert not miss and score["right_first"] == score["time_prediction"] == 1


def test_home_clock_with_stop_and_relaunch():
    record = dict(
        start=(150, 142),
        ends=[275, 275, 142],
        impact=[(1, 2), (2, 1)],
        m2=16,
        durations=[(5, 3, 1), (4, 0, 2), (5, 3, 4)],
        clock=True,
    )
    counts, result = read_track(record)
    assert counts["both"] == counts["strict"] == 1
    assert result[1:] == (142, 0, 3, 3, 14, 16, 16)
    record["durations"][-1] = (6, 3, 4)
    with pytest.raises(ArithmeticError):
        read_track(record)
