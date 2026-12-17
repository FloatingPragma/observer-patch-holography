"""A before-or-after test on the existing pair of planar filters.

The three reserved tests use only the earlier coarse samples. Further
comparisons on each other link use the same integrals at finer marks.
"""

import json
from fractions import Fraction as Q

import numpy as np

from . import seam_ranges_source as source

# Two adjacent samples near the nominal return. The two marks used for
# the reverse test are spaced a quarter unit apart instead.
HELD = {"XY": (52, 53), "YX": (52, 54), "XYflip": (52, 53)}
H = Q(1, 8)
ERR = source.DIGITS // 10**7


def record(key, meter):
    coarse = meter(source.MARKS / 8)
    if key in HELD:
        return [coarse[t - 19] for t in HELD[key]]
    i = int(np.argmax(coarse))
    k = 19 + i
    a, b = (k - Q(1, 2)) * H, (k + Q(1, 2)) * H
    steps = []
    while b - a > Q(1, 32768):
        for pivot in [(a + b) / 2, (2 * a + b) / 3]:
            x, y = meter(np.array([float(pivot - H), float(pivot + H)]))
            steps.append([str(pivot), x, y])
            if abs(x - y) > 2 * ERR:
                if y > x:
                    a = pivot
                else:
                    b = pivot
                break
        else:
            raise ValueError("No bracket")
    return [k, coarse[i - 1 : i + 2], steps]


def make():
    return source.make(record)["scans"]


if __name__ == "__main__":
    print(json.dumps(make(), indent=1))
