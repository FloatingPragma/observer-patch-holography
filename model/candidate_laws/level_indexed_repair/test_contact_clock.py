"""Cross-check the contact timing test on original and rotated preparations."""

from fractions import Fraction
from pathlib import Path
from runpy import run_path


HERE = (
    Path(__file__).resolve().parent
    / "experiments/collective_current/phase_transport/paired_clock/three_axes/contacts"
)


def test_arbitrary_spacing_certificate():
    proof = run_path(str(HERE / "speed.py"))
    proof["unequal_three"]()
    proof["middle_gap"]()
    proof["imperfect_five"]()


def test_four_payments_and_timing_alternatives():
    timing = run_path(str(HERE / "timing.py"))
    counts = timing["LAB"]["verify"]()
    for level in counts:
        gaps = [1+(5-c)+(6-s)+(9-r)
                for panel, c, s, r in timing["LAB"]["RUN"]["settings"]()
                if panel == level]
        assert (len(gaps), min(gaps), max(gaps)) == (18, 8, 13)
    assert set(counts) == {5, 202}
    for panel in counts.values():
        assert sum(panel.values()) == 18
        assert min(panel) == Fraction(65, 24)
        assert max(panel) == Fraction(607, 120)
    assert timing["dates"]() == {
        (mask, n): bounds
        for mask in (15, 31)
        for n, bounds in (
            (12, (Fraction(24, 5), Fraction(11, 2))),
            (16, (Fraction(32, 5), Fraction(15, 2))),
        )
    }


def test_receipt_gap_bound_and_order_witness():
    reader = run_path(str(HERE / "receipts.py"))
    assert reader["bound"]() == (171, 602, 149, 290, 306)
    assert [(level, reader["fit"](books, edges))
            for level, books, edges in reader["sample"]()] == [(5, 4724), (202, 4845)]


def test_receipt_priorities():
    reader = run_path(str(HERE / "receipts.py"))
    orders = reader["orders"]()
    for level in (5, 202):
        panel = {(c, s, r): value for (h, c, s, r), value in orders.items() if h == level}
        original = (2, 4, 6) if level == 5 else (1, 3, 4)
        assert [setting for setting, (_, same) in panel.items() if same] == [original]
        assert len(panel) == 18
        for (c, s, r), (bound, _) in panel.items():
            if (c, s, r) == (1, 3, 4):
                assert bound == "special"
            elif c+s < 5 or r == 4:
                assert bound == 2
            elif c+s > 5 and r == 6:
                assert bound == "steady"
            else:
                assert bound == 1


def test_free_drift_limits():
    checked = run_path(str(HERE / "drift.py"))["check"]()
    for level in (5, 202):
        assert checked[level, 1, 3, 4] == "CR"
        assert {k[1:] for k, v in checked.items() if k[0] == level and v == "C"} == {
            (1, 3, 5), (1, 3, 6)
        }
        assert {k[1:] for k, v in checked.items() if k[0] == level and v == "R"} == {
            (1, 4, 4), (2, 3, 4), (2, 4, 4), (3, 3, 4), (3, 4, 4)
        }


def test_three_reports_and_held_payers():
    reader = run_path(str(HERE / "cross.py"))
    marks = reader["compare"]()
    for level in (5, 202):
        assert marks[level, "scored"] == marks[level, "right"] == 1296
    for transfer in (False, True):
        data, first_error = reader["audit"](transfer)
        assert first_error == (28 if transfer else None)

        def score(level, late):
            return tuple(data[(level, late), rule] for rule in ("total", "unit", "period", "contact"))

        for level in (5, 202):
            expected = 288 if transfer else 1296
            assert score(level, False) == (expected, expected//3, expected, expected)
        if transfer:
            assert score(5, True) == (332, 99, 158, 236)
            assert score(202, True) == (68, 20, 68, 68)
        else:
            assert score(5, True) == (252, 72, 228, 252)
            assert score(202, True) == (306, 90, 306, 306)
