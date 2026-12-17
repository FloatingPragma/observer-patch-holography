"""Contrast of two normalized cut normals at the same displaced event."""

from fractions import Fraction as F
from math import pi

from ..matter import equal


def ratio(x, strength):
    """One-drive contraction divided by the old anisotropic source contrast."""
    y = x * x
    l = 1 + y
    return ((1 - 12 * y + 3 * y * y) * l + (2 + 6 * y) * strength * x) / (
        l * (l - strength * x) ** 3
    )


def signed(y, square):
    """Average ratio on opposite interventions. y=x², square=(z s)²."""
    l = 1 + y
    r = square * y / l**2
    return ((1 - 12 * y + 3 * y * y) * (1 + 3 * r) + (2 + 6 * y) * (3 * r + r * r)) / (
        l * (1 - r)
    ) ** 3


def deficit(gain):
    # Shared event at Y=(0,0,1/2,0), s²=3/4. Opposite X tilts
    # have distinct p(n)². Exact arithmetic at the binary64 value of pi.
    x = gain**2 * F(1, 36) * F(2, 5) ** 2 / 14
    square = F(3, 4) * (4 / (3 * F(pi))) ** 2
    return 1 - signed(x * x, square)


if __name__ == "__main__":
    for d in [F(1), equal.D]:
        print(d, "signed relative deficit", float(deficit(d)))
