"""A two-bit control for the separated-probe obstruction, independent of the gauge source."""

import json
from fractions import Fraction as F
from math import exp, sqrt


def floor(contrast, error, residual=F(0)):
    """Equal error per entry. Residual bounds the first line of the two-group inequality."""
    if min(error, residual) < 0:
        raise ValueError("Nonnegative error bounds required")
    return max(F(0), F(4, 3) * (abs(contrast) - 4 * error - residual))


def pair(correlation):
    """The first two bits are correlated. An independent third bit supplies the far comparison."""
    r = float(correlation)
    if not -1 < r < 1:
        raise ValueError("Full support required")

    def near(t):
        return ((1 + r) * exp(-(1 - r) * t) - (1 - r) * exp(-(1 + r) * t)) / 8

    comm = abs(r) * sqrt(1 - r * r)
    delta = near(1) - near(2)
    return {
        "input_correlation": r,
        "gap": 1 - abs(r),
        "near": [near(1), near(2)],
        "far": [0.0, 0.0],
        "contrast": delta,
        "commutator": comm,
        "bound": 3 * comm / 4,
        "one_joint_update": r * (exp(-1) - exp(-2)) / 4,
    }


def report():
    d = F(1, 10**13)
    return {
        "scope": "Three bits test the algebra. The SU(3) entry is conditional on the calibrated contrast of Proposition 17.3, with no simulation of that source here.",
        "calibrated_lower_bound": str(floor(d, F(0))),
        "error_threshold_per_entry": str(d / 4),
        "controls": [pair(x) for x in (0, F(1, 2))],
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
