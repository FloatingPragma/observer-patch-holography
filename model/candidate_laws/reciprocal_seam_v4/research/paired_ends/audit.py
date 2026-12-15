"""Check the smallest line with integer arithmetic, independently of the timed replay."""

from fractions import Fraction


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
