"""Rational budget for the uniform-age test. See AGE.md for its hypotheses."""

from fractions import Fraction as Q
from math import prod

from .measure import HERE, SCALE
import json


def bounds(n=2**20):
    # R >= 3/5. Every additional photon contributes at most π/3.
    angle_mean = (1 - Q(3, 5)) * Q(5, 4) / 108
    tail = angle_mean**6 / prod(6 - j * Q(21, 20) for j in range(6))
    squared = Q(361, n) ** 2 + tail
    eta = Q(1, 33)
    z = 1 + 6 * eta**2
    binary_squared = 24 * (eta / z) ** 2 * squared
    dark_squared = (12 * eta / z) ** 2 * squared
    return tail, squared, binary_squared, dark_squared


def optical():
    data = json.loads((HERE / "readings.json").read_text())
    pilots = data["pilots"][12]
    # The real part of the mean overlap is bounded by its norm.
    # Use the individual pilot magnitude bounds and |sin x| <= |x|.
    a = sum((abs(x) + 1) * (abs(y) + 1) for x, y in zip(*pilots, strict=True))
    return bounds()[1] * (Q(11, 365) * 2 * a / (6 * 18 * SCALE**2)) ** 2


if __name__ == "__main__":
    for n in (2**20, 2**32):
        t, z, b, d = bounds(n)
        print(n, float(t), float(z) ** 0.5, float(b) ** 0.5, float(d) ** 0.5)
    print("magnetic contrast", float(optical()) ** 0.5)
