"""Check the smallest line with integer arithmetic, independently of the timed replay."""

from fractions import Fraction
from functools import lru_cache
from math import isqrt


def bracket(n):
    """Bounds on the squared smallest singular value multiplied by 4**n."""
    if type(n) is not int or n < 1:
        raise ValueError("Positive integer depth required")
    q = 4**n
    return Fraction(9*q, 4*q-4-3*n), Fraction(3*q, q-1)


def isolate(n, steps=96):
    """Bisect the first root using exact signs of the tridiagonal determinants."""
    lo, hi = bracket(n)
    if lo == hi:
        return lo, hi
    for _ in range(steps):
        centre = (lo+hi)/2
        a, b = centre.numerator, centre.denominator*4**n
        prev, delta = 1, b-a
        for _ in range(1, n):
            prev, delta = delta, (5*b-a)*delta-4*b*b*prev
        if delta > 0:
            lo = centre
        else:
            hi = centre
    return lo, hi


def physical_bounds():
    """Square the two endpoints in eV. Use a deliberately wide Planck-time range."""
    quantum = Fraction("6.62607015e-34")/(32*Fraction("1.602176634e-19"))
    above = (quantum/Fraction("5.40e-44"))**2*Fraction(9, 4**73)
    below = (quantum/Fraction("5.39e-44"))**2*Fraction(3, 4**73-1)
    return above, below


@lru_cache(maxsize=32)
def normalized(n):
    """Bounds for 2**n times the singular value. The last bin covers n >= 8."""
    if n >= 8:
        return Fraction(3, 2), Fraction(3, 2)/(1-Fraction(6, 4**8-1))
    a, b = isolate(n, steps=60)
    unit = 10**10
    floor = isqrt(int(unit**2*a))
    ceil = isqrt(int(unit**2*b))+1
    return Fraction(floor, unit), Fraction(ceil, unit)


def spacing_boxes():
    """Cover every ordered triple with first depth gap below five."""
    for first in range(1, 9):
        ta, tb = normalized(first)
        for gap in range(1, 5):
            ma, mb = normalized(first+gap)
            r, s = 2**gap*ta/mb, 2**gap*tb/ma
            for last in range(1, 10):
                ea, eb = normalized(first+gap+last)
                x = ea/mb/2**last if last < 9 else Fraction(0)
                y = eb/ma/2**last
                yield (first, gap, last), ((r-x)/(1-x), (s-y)/(1-y))


def spacing_test():
    """Apply the external comparison only after computing the model intervals."""
    boxes = dict(spacing_boxes())
    low = Fraction(3476-1)/(Fraction("206.78")-1)
    high = Fraction(3479-1)/(Fraction("206.76")-1)
    if any(a <= high and b >= low for a, b in boxes.values()):
        raise ValueError("A model interval overlaps the empirical band")
    return dict(boxes=len(boxes), reference=[float(low), float(high)],
                largest_below=float(max(b for _, b in boxes.values() if b < low)),
                smallest_above=float(min(a for a, _ in boxes.values() if a > high)))
