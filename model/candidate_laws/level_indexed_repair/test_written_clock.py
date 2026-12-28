"""Verify the written clock's rate, sampling controls and single-settlement checks."""

from fractions import Fraction
from itertools import combinations, product
from pathlib import Path
import runpy

HERE = Path(__file__).parent / "experiments/source_clock_gravity/renewal"


def test_rates_and_finite_memory():
    check = runpy.run_path(str(HERE / "memory.py"))["check"]
    assert check() == (
        (Fraction(8, 27), Fraction(1, 2), Fraction(8, 729)),
        (Fraction(10, 27), Fraction(8, 25), Fraction(8, 729)),
    )


def test_recorded_windows():
    data = runpy.run_path(str(HERE / "read.py"))["audit"]()
    for dose in (2, 3, 4):
        assert data[3, dose, "single"] == (4929, 2452, 1750, 1770, 1758)

    def exposed(question):
        return [tuple(map(sum, zip(*(data[h, dose, question] for h in (1, 7, 13)))))
                for dose in (2, 3, 4)]

    assert exposed("single") == [
        (14481, 7297, 5071, 5120, 5098), (18350, 14720, 5125, 5370, 5114),
        (21985, 21985, 158, 3659, 257),
    ]
    assert exposed("either") == [
        (32921, 18233, 11432, 11559, 11618), (32921, 25656, 9645, 9978, 9655),
        (32921, 32921, 240, 5501, 181),
    ]
    assert exposed("matched") == [
        (18440, 3752, 5292, 5520, 5312), (14571, 7306, 5176, 5223, 5202),
        (10936, 10936, 119, 1797, 145),
    ]


def test_chords_against_all_triples():
    discrepancy = runpy.run_path(str(HERE / "within.py"))["discrepancy"]
    for row in product(range(3), repeat=5):
        points = list(zip((0, 1, 3, 4, 8), row))
        actual = max(abs(y - a - Fraction((b-a)*(x-u), v-u))
                     for (u, a), (x, y), (v, b) in combinations(points, 3))
        assert discrepancy(points)[0] == actual


def test_private_return_groups():
    counts, worst = runpy.run_path(str(HERE / "within.py"))["audit"]()
    assert counts == {
        "retained": 8424, "predicted": 8314, "groups": 4182, "compared": 1450,
        "single": 294, "either": 338,
    }
    assert worst["single"] == (Fraction(64, 25), (
        (31021, 6, False), (11, 5), 5, [
            ((0, 0), (6, 6, 2, 2)), ((32, 0), (101, 101, 34, 34)),
            ((50, 4), (144, 144, 51, 51)),
        ],
    ))
    assert worst["either"][0] == 3
