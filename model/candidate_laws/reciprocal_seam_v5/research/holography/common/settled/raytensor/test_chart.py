"""Independent comparisons for the two 31-home order extensions."""

from math import comb, expm1

import pytest

from ...join import placement
from . import chart


def test_complete_old_panel_and_new_keys():
    old, stops, tables = chart.inputs()
    previous = placement.verify(tables[:19], stops)
    assert previous["events"] == old["events"] == 86538
    assert list(previous["keys"]) == old["keys"]
    assert list(map(list, previous["coordinates"])) == old["coordinates"]
    assert not set(previous["keys"]).intersection(chart.FORK)
    assert sum(n + 1 for n in stops) + 24 == 86550
    for row in chart.run().values():
        assert row["events"] == 86550 and row["cells"] == 31**2
        assert row["comparable"] == 2912325353
        assert row["incomparable"] == comb(86550, 2) - row["comparable"]
        assert row["windows"] == previous["oriented_windows"] + 84


def test_expanding_windows_and_displacement():
    old, stops, tables = chart.inputs()
    first, second = [chart.extend(old, tables, z) for z in [0, 20]]
    assert first[:19] == second[:19] and first[20:] == second[20:]
    assert placement.d2(first[19], first[20]) * 25 < placement.d2(
        second[19], second[20]
    )

    def eta(t):
        return -placement.HORIZON * expm1(-t / placement.HORIZON)

    for rows in [first, second]:
        for x, times in zip(rows[19:], tables[19:], strict=True):
            for y, t in zip(rows[:7], times, strict=True):
                distance = placement.d2(x, y) ** 0.5 / placement.UNIT
                arrival = eta(x[3] / placement.UNIT) + distance
                assert (
                    eta(y[3] / placement.UNIT + t - 1)
                    < arrival
                    < eta(y[3] / placement.UNIT + t)
                )
        altered = [r.copy() for r in tables]
        altered[19][-1] += 1
        with pytest.raises(ValueError):
            chart.check(rows, altered, stops)


def test_same_tripod_directly_in_two_journals():
    _, _, tables = chart.inputs()
    pairs = [(row[0], row[4]) for row in tables[19:]]
    assert [pairs[chart.NAMES.index(k)] for k in "CAXU"] == [
        (3774, 1020),
        (3775, 1021),
        (3773, 1021),
        (3773, 1019),
    ]
