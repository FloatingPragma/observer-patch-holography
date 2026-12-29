"""Certify two intrinsic angle signs on every measured B3 four-station work survey."""

from fractions import Fraction as F
from math import acos, degrees, sqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SURVEY = run_path(str(HERE.parent / "read.py"))
KERNEL = run_path(
    str(
        SURVEY["SHELL"].parent
        / "overlap/pages/mixtures/source/phase_channel"
        / "boundary_probe/six_histories/work_survey/curvature/curvature.py"
    )
)
UNIT = KERNEL["UNIT"]
ONE = (UNIT, UNIT)


def subtract(left, right):
    return left[0] - right[1], left[1] - right[0]


def certified_gram(squared, smallest, largest):
    """Box the spherical Gram for all inverse radii in the given interval."""
    assert 0 < smallest <= largest and max(map(max, squared)) * largest**2 < 9
    box = KERNEL["gram_box"](squared, (-(largest**2), -(smallest**2)))
    for count in range(1, 5):
        indices = list(range(count))
        assert KERNEL["minor"](box, indices, indices)[0] > 0
    return box


def tangent(box):
    """Bound the tangent cosine numerator and squared denominator at station B."""
    a, b, c = box[0][1], box[0][2], box[1][2]
    product = KERNEL["multiply"]
    dot = subtract(c, product(a, b))
    norm_squared = product(subtract(ONE, product(a, a)), subtract(ONE, product(b, b)))
    assert norm_squared[0] > 0
    return dot, norm_squared


def squared_offset(dot, norm_squared, threshold):
    """Sign of cos²(angle) minus the squared rational threshold."""
    bound = KERNEL["multiply"](dot, dot)
    return subtract(bound, tuple(x * threshold**2 for x in norm_squared))


def approximate_angle(parts):
    dot, norm_squared = parts
    cosine = sum(dot) / (2 * UNIT) / sqrt(sum(norm_squared) / (2 * UNIT))
    return degrees(acos(cosine))


def main():
    upper = F(101, 50)
    seen = set()
    for key, dose, (b, c), distances, visits, _ in SURVEY["measures"]():
        if not visits:
            continue
        # Each source_B/guide has an actual detector acceptance from 30.
        assert visits[0][1:3] == (30, b)
        names = (b, 30, 2, c)
        squared = [[distances[x, y] for y in names] for x in names]
        acute = tangent(certified_gram(squared, F(1), F(1)))
        obtuse = tangent(certified_gram(squared, F(2), upper))
        assert acute[0][0] > 0 and obtuse[0][1] < 0
        endpoints = [tangent(certified_gram(squared, s, s)) for s in (F(2), upper)]
        if (key, dose) == ("B3/0", 96):
            assert squared_offset(*endpoints[0], F(41, 100))[1] < 0
            assert squared_offset(*endpoints[1], F(42, 100))[0] > 0
            # Include the last-place rounding of the published screen chart.
            low = F("114.645365") * F(333, 106) / 180
            high = F("114.645375") * F(355, 113) / 180
            chart = KERNEL["entry_interval"](-(high**2), -(low**2))
            assert -F(42, 100) < F(chart[0], UNIT) <= F(chart[1], UNIT) < -F(41, 100)
        print(
            key,
            dose,
            "degrees at inverse radii 1, 2, 2.02:",
            *(f"{approximate_angle(parts):.6f}" for parts in [acute, *endpoints]),
        )
        seen.add((key, dose))
    assert seen == {
        (key, dose) for key in ("B3/0", "B3/115", "B3/23") for dose in (24, 96)
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    main()
