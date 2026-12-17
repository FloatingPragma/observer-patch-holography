"""Conditional predictions for four prompt echoes received by F.

The caller supplies bounds for T_E/T_A from one joint emission, with
F's intervals calibrated to proper duration. No mark times enter.
"""

import argparse
import json
from math import expm1, isfinite, log1p, sqrt

from scipy.optimize import brentq

from .end_map import C

E = sqrt(3)
I = 1 / sqrt(2 + 2 * C)
H = sqrt(2 + I**2)
LIMIT = -log1p(-1 / E)


def rate(ratio):
    """Infer z = expansion rate times F's duration to A and back."""
    if not isfinite(ratio) or ratio < E:
        raise ValueError("No finite noncontracting prediction")
    if ratio == E:
        return 0.0

    def residual(z):
        if z == 0:
            return ratio - E
        return expm1(-z * ratio) / expm1(-z) - E

    # The limiting root for a return arbitrarily near the horizon
    # may agree with the upper bound to machine precision.
    return min(LIMIT, brentq(residual, 0, LIMIT + 1e-12, xtol=1e-15))


def duration(r, z):
    """Ratio to A's echo duration for a target within E's radius."""
    return r if z == 0 else -log1p(r * expm1(-z)) / z


def prediction(lower, upper):
    if not 0 < lower <= upper or not isfinite(upper):
        raise ValueError("Expected finite positive ordered ratios")
    lo, hi = rate(max(lower, E)), rate(upper)
    return {
        "E_over_A_compatible": [max(lower, E), upper],
        "expansion_rate_times_T_A": [lo, hi],
        "H_over_A": [duration(H, lo), duration(H, hi)],
        "I_over_A": [duration(I, hi), duration(I, lo)],
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("lower", type=float)
    cli.add_argument("upper", type=float)
    args = cli.parse_args()
    print(json.dumps(prediction(args.lower, args.upper), indent=1))
