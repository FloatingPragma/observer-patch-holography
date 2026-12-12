"""Exact comparisons for determinant twists of the two material blocks."""

from fractions import Fraction as F
from math import gcd
from typing import NamedTuple


class Lift(NamedTuple):
    r: int  # colour phase added per command
    s: int  # weak phase subtracted per command

    def pulse(self, turns):
        """Phases in turns on the common eigenvectors, double and vacancy."""
        r, s = self
        rates = (1 + r, r, r, -s, -1 - s, -1 - 2 * s, 0)
        return tuple((turns * rate) % 1 for rate in rates)

    def charge(self):
        """Same material weighting in each lift, normalized by its own double."""
        r, s = self
        d = 1 + 2 * s
        return (F(1 + 3 * r, 3 * d), -F(s, d), -F(1 + s, d))

    def scalars(self, determinant):
        """Extra colour, weak and double phases for det(A) in turns."""
        r, s = self
        return tuple((determinant * rate) % 1 for rate in (r, -s, -2 * s))


def twist(m):
    return Lift(120 * m, 180 * m)


def check(m):
    candidate = twist(m)
    r, s = candidate
    d = 1 + 2 * s
    if 3 * r != 2 * s or gcd(d, 3 * s, 3 * (1 + s)) != 1:
        raise ArithmeticError("trace or primitive weights")
    for size in (12, 60):
        for i in range(size):
            t = F(i, size)
            if candidate.scalars(t) != (0, 0, 0):
                raise ArithmeticError("material component")
            if candidate.pulse(t) != twist(0).pulse(t):
                raise ArithmeticError("port eigenphase")
    c, u, v = candidate.charge()
    if (3 * c, u + v, u - v) != (1, -1, F(1, d)):
        raise ArithmeticError("normalized current")
    if (u * v == 0) != (abs(d) == 1):
        raise ArithmeticError("weak kernel")
    return d, c, u, v


if __name__ == "__main__":
    print("m   determinant degree   colour   weak 4   weak 5")
    for m in (0, 1, 2, -1):
        print(m, *check(m), sep="   ")
