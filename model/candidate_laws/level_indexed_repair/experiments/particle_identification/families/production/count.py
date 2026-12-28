"""Two-energy bounds on a Born pair yield and the archived pre-funded pair control."""

from fractions import Fraction as F
from math import ceil, isqrt
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent


def sqrt_bounds(x):
    scale = 10**12
    lower = F(isqrt(int(x * scale**2)), scale)
    upper = lower if lower**2 == x else lower + F(1, scale)
    return lower, upper


def response_squared(mass, energy):
    z = (2 * mass / energy) ** 2
    return (1 + z / 2) ** 2 * (1 - z) if z < 1 else F(0)


def yield_interval(masses, errors, energy):
    lows, highs = [], []
    for mass, error in zip(masses, errors, strict=True):
        lows.append(sqrt_bounds(response_squared(mass + error, energy))[0])
        highs.append(sqrt_bounds(response_squared(mass - error, energy))[1])
    return sum(lows), sum(highs)


def count_bounds(low_at_e, high_at_double_e):
    # One first-setting open channel contributes at least sqrt(243/256) at 2E.
    ceiling_squared = F(256, 243) * high_at_double_e**2
    return ceil(low_at_e), isqrt(int(ceiling_squared))


def main():
    current = run_path(str(HERE.parent / "pairs/work/read.py"))["score"]()
    assert current["settings"] == 80 and current["queriedStations"] == 130
    delta = []
    for record in current["comparisons"].values():
        assert record["differentPairVectors"] == 3
        delta.extend(
            len(pair) - len(record["baseline"]) for pair in record["pairVectors"]
        )
    assert delta == [2] * 24
    print(
        "Native complete-sphere preparation: 24/24 pre-funded pairs left two additional deposits."
    )

    reference = run_path(str(HERE.parent / "flags/aliases.py"))
    intervals = [
        yield_interval(reference["masses"], reference["errors"], e)
        for e in (4000, 8000)
    ]
    assert F(2639976, 10**6) < intervals[0][0] <= intervals[0][1] < F(2640184, 10**6)
    assert F(2984308, 10**6) < intervals[1][0] <= intervals[1][1] < F(2984316, 10**6)
    assert count_bounds(intervals[0][0], intervals[1][1]) == (3, 3)
    assert count_bounds(F(21, 10), F(38, 10)) == (3, 3)
    assert count_bounds(F(2), F(38, 10)) == (2, 3)
    assert count_bounds(F(21, 10), F(39, 10)) == (3, 4)
    # At m=E/2 the first setting is on threshold. At the second setting the
    # response achieves the lower envelope used for all first-setting opens.
    assert response_squared(F(1), 2) == 0
    assert response_squared(F(1), 4) == F(243, 256)
    print(
        "Three empirical masses, Born forecast: 4 GeV [2.639976, 2.640184], 8 GeV [2.984308, 2.984316]."
    )
    print(
        "If measured within these intervals, exactly three open species below 2 GeV under the stated calibration."
    )


if __name__ == "__main__":
    main()
