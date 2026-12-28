"""Verify reciprocal timing and the three-observer order test."""

from fractions import Fraction
from pathlib import Path
import runpy

HERE = Path(__file__).parent / "experiments/source_cone_geometry/arrivals/reciprocity"
compare = runpy.run_path(str(HERE / "compare.py"))


def test_transfer_with_different_rates_and_origins():
    fit = compare["fit"]
    assert fit((3, 3, 5, 7), (1, 1, 4, 7)) == (Fraction(3, 2), Fraction(-7, 2))
    assert fit((1, 1, 1, 1), (2, 2, 2, 2)) == "undetermined"
    assert fit((1, 1, 1, 1), (2, 2, 2, 3)) == "incompatible"
    assert fit((1, 2, 3, 4), (4, 3, 2, 1)) == "incompatible"
    assert fit((1, 2, 3, 4), (1, 1, 1, 1)) == "incompatible"
    # Synthetic different rates. Check the sign of the epoch terms.
    slopes, theta = (1, 2, 3, 4, 5), (0, 3, -1, 7, 2)
    t = [[Fraction(20 + (i-j)**2 + theta[j], slopes[i]) for j in range(5)]
         for i in range(5)]
    eq = list(compare["conditions"](t))
    assert compare["rank"](eq) == 4
    assert all(sum(a*b for a, b in zip(row, slopes)) == 0 for row in eq)


def test_all_routes_and_single_opening_cycle():
    (rates, pairs, geometry), observed = compare["audit"]()
    assert rates == {
        "incompatible": 143, "undetermined": 1,
        (1, 0, True): 2261, (1, 0, False): 138, (Fraction(4, 3), -3, False): 2,
    }
    assert pairs == {0: 2509979, 1: 44712, 2: 239}
    assert geometry == (2261, 32, 210, [2, 4, 2, 6, 5])
    cycle = [(0, 15, 14), (14, 0, 15), (15, 14, 0)]
    ties = [(0, 14, 14), (14, 0, 14), (14, 14, 0)]
    assert observed == {
        "ordinary": ([(0, 43, 42), (42, 0, 43), (43, 41, 0)], cycle),
        "priority": ([(0, 44, 40), (40, 0, 44), (44, 40, 0)], cycle),
        "hands": ([(0, 41, 42), (42, 0, 41), (40, 41, 0)], ties),
        "zero": ([(0, 43, 42), (42, 0, 41), (40, 41, 0)], [cycle[0], *ties[1:]]),
    }
