"""Consistency checks for the turning sign pair, energy and clock limits."""

from fractions import Fraction
from pathlib import Path
from runpy import run_path

HERE = (
    Path(__file__).parent
    / "experiments/collective_current/phase_transport/paired_clock"
)
READER = run_path(str(HERE / "return_phase/read.py"))


def test_two_readings_and_controls():
    for held, size in ((False, 4), (True, 8)):
        trials = READER["compare"](held)
        assert len(trials) == size
        for (level, rot, desc, standing), n in trials.items():
            assert (rot, desc) in (((0, True), (2, False)) if held else ((1, True),))
            patch = level == 202
            assert n["initial late"] == 0
            assert (n["hit"], n["main"]) == (28 if patch else 17, 28)
            assert (n["right"], n["all"]) == (112 if patch else 46, 112)
            assert n["controls fail"] == 4
            assert n["fringe"] == (9 if patch else 5)
            assert n["ticks"] == (36 if standing else 0)
            assert n["missing"] == (4 if patch else 6)
            assert n["blank same"] == (10 if patch else 8)
            assert n["correct" if standing else "wrong"] == n["blank same"]
            if patch:
                assert n["gate"] == 36 and n["one of four"] == 4


def test_parity_from_a_loop_and_a_stamp():
    loops = run_path(str(HERE / "loop_test/check.py"))
    loops["controls"]()
    records = {
        (rot, desc, mask): (a, b)
        for (level, rot, desc, fixed), mask, (a, b, _) in READER["books"](True)
        if level == 202 and fixed
    }
    for (rot, desc), panel in loops["held"]().items():
        results = loops["compare"](panel)
        for mask in READER["MASKS"]:
            a, b = records[rot, desc, mask]
            parity = []
            for t, (f, g) in zip(range(6, 25, 3), results[mask + 16, 2], strict=True):
                x, y, d = READER["actual"](a, b, t)
                assert f - d == int(x == y)
                assert g == 1 - x
                parity.append(f - d)
            assert all(p + q == 1 for p, q in zip(parity, parity[1:]))


def test_energy_without_a_dimension_bound():
    test = run_path(str(HERE / "return_phase/energy_intervals.py"))
    assert test["witnessed_lags"]() == 24
    assert test["certificate"]() >= 24


def test_quantum_predictor():
    test = run_path(str(HERE / "return_phase/energy.py"))
    panels, witnesses = test["orbit"]()
    assert panels == 24 and len(witnesses) == 11
    low, high = test["alias"]()
    assert round(low, 6) == 0.407608 and round(high, 6) == 0.353945


def test_shared_twelve_intervals():
    bounds = run_path(str(HERE / "period_bounds/check.py"))["check"]()
    assert bounds["joint"] == (Fraction(5, 6), Fraction(11, 9))
    assert bounds[19] == bounds[25] == (Fraction(3, 4), Fraction(4, 3))
    assert bounds[22] == (Fraction(5, 7), Fraction(4, 3))
    assert bounds[28] == (Fraction(3, 4), Fraction(7, 5))


def test_local_spacing():
    test = run_path(str(HERE / "return_phase/spacing.py"))
    assert test["local"]() == 24
    test["controls"]()


def test_midpoint():
    details = run_path(str(HERE / "midpoint/check.py"))["verify"]()
    assert details["fractions"] == (Fraction(3, 100), Fraction(51, 100))
    assert details["matched flight"] == Fraction(816, 10000)
    for q in (19, 22, 25, 28):
        assert details[q] == (4845, 2109)


def test_clock_with_hidden_positions():
    extra = run_path(str(HERE / "return_phase/extra_memory.py"))
    assert extra["local"]() == 24
    assert extra["shared"]() == 6


def test_stationary_windows():
    windows = run_path(str(HERE / "whole_windows/check.py"))
    windows["controls"]()
    hits = {5: 0, 202: 0}
    seen = 0
    for held in (True, False):
        for (level, _, _), stats in windows["audit"](held).items():
            hits[level] += stats["match"]
            seen += stats["source readings"]
    assert hits == {5: 80, 202: 640}
    assert seen == 1152


def test_four_operation_bound():
    bound = run_path(str(HERE / "midpoint/energy/check.py"))
    assert bound["evidence"]() == [5, 2, 0, 1, 5]
    grid, error, _ = bound["certify"]()
    assert grid - error > Fraction(1017, 1000)


def test_unrestricted_energy_floor():
    bound = run_path(str(HERE / "return_phase/energy_dual.py"))
    assert bound["verify"]() == 922


def test_six_priority_predictions():
    check = run_path(str(HERE / "three_axes/priority.py"))
    rows = check["forecast"]()
    assert len(rows) == 6
    assert len({row[2] for row in rows.values()}) == 1
    assert {row[1][24] for row in rows.values()} == {24, 27}
