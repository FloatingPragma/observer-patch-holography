"""First reception before return after a directed neutral departure."""

from fractions import Fraction as F


def exit_rate(d):
    if d < 1:
        raise ValueError("Separate source and receiver contacts required")
    q = F(1)
    for _ in range(d - 1):
        q = 1 / (4 - 2 * q)
    return q


def home_mean(d):
    """One excursion, using the original side weights for acknowledged hits."""
    return d * (1 + exit_rate(d)) / 2


if __name__ == "__main__":
    print("distance,hit_before_return,acknowledged_home_mean")
    for d in range(1, 9):
        print(d, exit_rate(d), home_mean(d), sep=",")
