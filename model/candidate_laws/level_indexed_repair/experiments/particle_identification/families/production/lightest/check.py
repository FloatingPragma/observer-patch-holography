"""One-energy inclusive exclusion of a lighter or mass-degenerate charged lepton."""

from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "count.py"))
weight_sq = BASE["response_squared"]
sqrt_bounds = BASE["sqrt_bounds"]


def certified(mass_hi, energy_lo, yield_hi):
    """All three bounds must apply simultaneously to a separately enrolled channel."""
    assert 0 < mass_hi and 0 < energy_lo and yield_hi >= 0
    return 2 * mass_hi < energy_lo and yield_hi**2 < 4 * weight_sq(mass_hi, energy_lo)


def main():
    assert __debug__
    m, w = F(1), F(3)
    response = weight_sq(m, w)
    assert response == F(605, 729)  # (11 sqrt(5)/27)^2
    assert certified(m, w, F(9, 5))
    assert certified(m, w, F(1821, 1000))
    assert not certified(m, w, F(1822, 1000))
    # One-percent independent mass and energy envelopes and the same held upper yield.
    mass_hi, energy_lo = F(101, 100), F(297, 100)
    assert certified(mass_hi, energy_lo, F(9, 5))
    assert not certified(mass_hi, energy_lo, F(181, 100))
    assert not certified(m, 2 * m, F(0))
    print("Threshold at W=3M:", sqrt_bounds(4 * response))
    print(
        "Threshold at M+ = 1.01, W− = 2.97:",
        sqrt_bounds(4 * weight_sq(mass_hi, energy_lo)),
    )

    # Rational response at the equality boundary, obtained with velocity 3/5:
    # mass 2, energy 5, z = 16/25. Two copies give exactly this inclusive upper bound.
    degenerate = F(99, 125)
    assert weight_sq(F(2), F(5)) == degenerate**2
    assert not certified(F(2), F(5), 2 * degenerate)
    assert certified(F(2), F(5), 2 * degenerate - F(1, 10**9))
    # A unique lightest can also exist when the test is inconclusive: two heavier
    # species of mass 1.1 together contribute more than the candidate at m=1.
    assert 4 * weight_sq(F(11, 10), w) > response
    # If the track's contribution is not tied to this run, a single lighter
    # charged species can explain a yield much smaller than the pair bound.
    assert weight_sq(F(1, 2), w) > response and certified(m, w, F(1))
    # If a sector efficiency is unbounded below, a massless channel with 1%
    # efficiency plus the candidate clears the erroneous full-efficiency test.
    upper = sqrt_bounds(response)[1] + F(1, 100)
    assert certified(m, w, upper)
    print(
        "Degenerate boundary, a unique lightest above the ceiling, untagged and hidden-channel controls passed."
    )

    # This is the actual Level 202 positive control, distinct from a physical yield.
    native = run_path(str(HERE.parents[1] / "pairs/work/read.py"))["score"]()
    deposits = [
        len(pair) - len(row["baseline"])
        for row in native["comparisons"].values()
        for pair in row["pairVectors"]
    ]
    assert native["queriedStations"] == 130 and deposits == [2] * 24
    print(
        "24/24 funded Level 202 pairs gave two extra deposits across the 130-station instrument."
    )


if __name__ == "__main__":
    main()
