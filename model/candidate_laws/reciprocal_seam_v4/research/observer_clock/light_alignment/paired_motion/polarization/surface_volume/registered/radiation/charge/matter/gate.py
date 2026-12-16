"""Finite controlled delays and a surface charge-work counter."""

from fractions import Fraction
from math import prod

from flint import arb

from . import box

DURATION = 2**20
SUBDIVISIONS = 1024
WINDOW = Fraction(1, 24)
GUARD = Fraction(3, 1000)


def instrument(shape, result):
    """Bound the finite clock's counts for one normalized plane transfer."""
    if (shape != result["shape"] or shape not in ((3,)*3, (4,)*3, (5,)*3)
            or result["weight"] is None):
        raise ValueError("Check spectral width and separation for this shape")
    # Use the elementary bounds pi < 22/7 and pi > 3.
    if 18*prod(shape) >= 3*SUBDIVISIONS:
        raise ValueError("Clock aliasing")
    guard = arb(GUARD.numerator)/GUARD.denominator
    window = arb(WINDOW.numerator)/WINDOW.denominator
    if not (result["gap_low"] > guard
            and result["gap_high"]+guard < window
            and result["next_charge"]-guard > window):
        raise ValueError("An energy may be too close to the window endpoints")
    bins = int(GUARD*DURATION*7/44)
    tail = arb(1)/(2*(bins-1))
    return dict(correct_min=(1-tail)*result["weight"]/shape[2], wrong_max=tail,
                steps=DURATION*SUBDIVISIONS, guard_bins=bins)


if __name__ == "__main__":
    for length in (3, 4, 5):
        cube = (length,)*3
        print(cube, instrument(cube, box.bounds(cube)))
