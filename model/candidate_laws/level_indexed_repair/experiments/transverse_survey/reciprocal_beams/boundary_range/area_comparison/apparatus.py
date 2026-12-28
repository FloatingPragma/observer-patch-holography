"""Registered two-arm settings and full-turn exposure counts."""

from fractions import Fraction
from math import lcm

CALLER = 47
ARMS = ((26, 13), (30, 51))
OPEN = Fraction(1)
HALF = Fraction(1, 2)
HOLD = Fraction(0)
HELD = Fraction(2, 3)


def settings():
    for near in (OPEN, HALF):
        for far in (HOLD, HALF, OPEN, HELD):
            yield near, far, far
        yield near, OPEN, HOLD
        yield near, HOLD, OPEN


def key(near, left, right):
    def name(x):
        return f"{x.numerator}of{x.denominator}"

    return "-".join(map(name, (near, left, right)))


def dose(near, left, right):
    denominators = []
    for far in (left, right):
        near_per_door = 3 * near / (9 - near * far)
        far_per_door = far * near_per_door / 3
        denominators.extend((near_per_door.denominator, far_per_door.denominator))
    return lcm(*denominators)


def permits(count, transmission):
    n, d = transmission.numerator, transmission.denominator
    return count * n // d > (count - 1) * n // d
