"""All binary effects on four labels and the sharp half-angle probability gap."""

from fractions import Fraction as F
from itertools import product


def scores(p):
    a, b, c, d = p
    return tuple(F(v, 2) for v in (a + b, c + d, a + c, b + d, a + d, b + c))


def main():
    # The score is affine on the probability cube, so its extrema are vertices.
    for bits in product((0, 1), repeat=4):
        zp, zm, xp, xm, _, _ = scores(bits)
        assert zp - zm + xp - xm == bits[0] - bits[3]
    # An independent fair choice of the native Z+ and X+ settings.
    p = (1, F(1, 2), F(1, 2), 0)
    assert scores(p) == (F(3, 4), F(1, 4), F(3, 4), F(1, 4), F(1, 2), F(1, 2))
    plus = (F(1, 2), F(1, 4), F(1, 4), 0)
    minus = plus[::-1]
    assert sum(max(a, b) for a, b in zip(plus, minus, strict=True)) / 2 == F(3, 4)
    lo, hi = F(10355, 100000), F(10356, 100000)
    assert (1 + 4 * lo) ** 2 < 2 < (1 + 4 * hi) ** 2
    print(
        "Binary score bounded by one; optimal maximum individual error "
        "against the ideal halfway polarizer is between 0.10355 and 0.10356."
    )


if __name__ == "__main__":
    assert __debug__
    main()
