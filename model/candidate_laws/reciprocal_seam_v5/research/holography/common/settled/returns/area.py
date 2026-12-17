"""Two independent comparisons for the three translated cuts.

Counts in contact units. The transverse metrics are alternative completions
of these comparisons. No unseen circumference is an archived measurement.
"""

import json
from fractions import Fraction as F
from math import comb, log, pi

from . import survey as s

CENTRES = (5, 6, 7)
WIDTH = F(1, 16)
POWER = 6


def normalizer():
    # Integral of (1-y*y)^6 over [-1,1].
    return sum(2 * F((-1) ** i * comb(POWER, i), 2 * i + 1) for i in range(POWER + 1))


def alternatives():
    h = WIDTH
    # Rim graph plus or minus one width stays outside both other balls.
    assert 9 - h * h > (F(29, 10) + h) ** 2
    assert F(29, 10) ** 2 + (1 - h) ** 2 > 9
    # Uniform bound on |f| in one patch.
    assert 3 * (1 + 2 * POWER) / F(29, 10) < 14
    I = normalizer()
    return {
        "half_width": str(h),
        "bump_integral": str(I),
        "area_per_coefficient": str(3 * h * h * I**2),
        "volume_per_coefficient": "0",
        "max_abs_coefficient_exclusive": "1/14",
    }


def tests():
    data = s.paths()
    out = {}
    for c in CENTRES:
        L = (c - 5) ** 2
        R = (c - 7) ** 2
        # Integrate (w_R-w_L)/radius^2 from 2 to 3 including endpoint zeros.
        weight = F(L - R, 4) * (F(1, 4) - F(1, 9))
        for r in (2, 3):
            row = data["cuts"][f"{c - r}-{c + r}"]
            assert F(row["weight_difference"]) == F(L - R, 2 * r)
        dw = F(L - R, 6)
        out[c] = {
            "area_change_over_b": str(-dw),
            "shell_D_change_times_4pi_d_over_b": str(weight),
            "entropy_slope": float(dw) * log(2),
            "circumference_squared_change_over_b_if_round": -pi * float(dw),
        }
    return {
        "manifest": s.stream.PIN,
        "conditional_targets": out,
        "alternatives": alternatives(),
    }


if __name__ == "__main__":
    print(json.dumps(tests(), indent=2))
