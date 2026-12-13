"""Exact margins for finite registered release and separate fixed-generator tails."""

from fractions import Fraction as F

from ..free_records.box import cli
from ..free_records.box import receipt as path_receipt

LAMBDA = F(691, 250)
G_MAX = F(7854, 10000)  # upper bound on pi/4


def miss(wait, aperture, initial_diameter=3):
    """Failure means a pair distance at least aperture, in links."""
    assert LAMBDA > 1 and LAMBDA + 1 / LAMBDA > F(25, 8)
    return min(F(1), 6 * LAMBDA ** (2 * wait) / 4 ** (aperture - initial_diameter))


def stress(n, wait):
    """A fresh alternating order on the same path. Transfer every active pair."""
    occupied = set(range(216, 220))
    for layer in range(wait):
        moved = {i + (1 if i % 2 == layer % 2 else -1) for i in occupied}
        assert min(moved) >= 0 and max(moved) < n
        occupied = moved
    return sorted(occupied)


def fixed_tail(squares, exits, degree, aperture):
    """One sharp source, no matching changes. Return upper bounds."""
    mu = F(squares, 108) + exits * G_MAX
    variance = exits * G_MAX**2
    cost = variance + degree * G_MAX / 108
    gap = F(aperture, 108) - mu
    assert gap > 0
    return cost / (cost + gap**2)


def upper(q):
    return ((q.numerator * 10**9 + q.denominator - 1) // q.denominator) / 10**9


def read(mounted=False):
    long_path = path_receipt(mounted, 0, 456)
    finite = []
    for wait, aperture in ((37, 64), (38, 64), (64, 96), (64, 104)):
        addresses = stress(long_path["size"], wait)
        finite.append(
            dict(
                wait=wait,
                aperture=aperture,
                outside_at_most=upper(miss(wait, aperture)),
                alternate_addresses=addresses,
                alternate_diameter=max(addresses) - min(addresses),
            )
        )
    continuous = []
    for square, exits, degree, threshold in ((14, 2, 8, 672), (3, 6, 12, 1400)):
        continuous.append(
            dict(
                squared_links=square,
                launch_exits=exits,
                maximum_degree=degree,
                aperture=threshold,
                outside_at_most=upper(fixed_tail(square, exits, degree, threshold)),
            )
        )
    return dict(path=long_path, registered=finite, continuous_only=continuous)


if __name__ == "__main__":
    cli(read, __file__)
