"""Nested angular surveys with separate, entropy-neutral radial controls."""

from fractions import Fraction
import json
from math import log, pi
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

OUT = Path(__file__).with_suffix(".json")
# First three Legendre moments of S-A, M-A and pair symmetric minus odd.
DELTA = np.array(
    [[137 / 300, 11 / 100, 2 / 175], [17 / 48, 3 / 80, 0], [5 / 36, 1 / 20, 0]]
)
Z = np.array(
    [log(2) + 0.3 * log(3), log(2) / 2 + 3 * log(3) / 8, log(3) / 2 - log(2) / 3]
)


def survey(t, x, y):
    """Legendre moments of an independent, azimuthally symmetric direction error."""
    h3 = pi / 2 * (1 - 17 * x / 432) / (1 + 307 * t / 810)
    h2 = pi / 2 * (1 - x / 48) / (1 + 17 * t / 54)
    h = np.array([h3, h3, h2])
    da = DELTA[:, 0] * t / 2
    dv = DELTA @ (pi * np.array([3 * t / 32, 5 * x / 128, 7 * y / 512]))
    return da, dv, h


def ratio(t, x, y):
    da, dv, h = survey(t, x, y)
    return (da - h * dv) / Z


def tuned_control():
    # Construct a reporting kernel that fits both regions by allowing reversals.
    t = 0.05

    def gap(x):
        _, m, p = ratio(t, x, 0)
        return m - p

    x = brentq(gap, -0.005, -0.0048, xtol=1e-15)
    s, m, _ = ratio(t, x, 0)
    y = (m - s) / (ratio(t, x, 1)[0] - s)
    return t, x, y


def report():
    source = json.loads(OUT.with_name("two_units.json").read_bytes())

    def matrix(tag):
        return np.array([[float(Fraction(c)) for c in row] for row in source[tag]])

    dx, dw = (matrix("X_w_per_end") @ matrix("drive_for_unit_step"))[:2, :2] / float(
        Fraction(source["unit"])
    )
    drives = np.array(
        [[a - 2 * b / 3, 4 * b / 3, 0] for a, b in zip(dx, dw, strict=True)]
        + [[0, 0, dx[0]]]
    )
    da, dv, h = survey(1, 1, 1)
    alpha, beta = np.linalg.solve(np.column_stack([da, dv])[:2], Z[:2])
    control = tuned_control()
    return dict(
        manifest_sha256=source["manifest_sha256"],
        unit=source["unit"],
        rows=["triple binary", "triple ternary", "mean pair binary"],
        alpha=float(alpha),
        beta_v=float(beta),
        pair_excess=float(alpha * da[2] + beta * dv[2] - Z[2]),
        radius_gains=h.tolist(),
        area=(drives @ da).tolist(),
        volume=(drives @ dv).tolist(),
        corrected=(drives @ (da - h * dv)).tolist(),
        entropy=(drives @ Z).tolist(),
        reversal_moments=list(map(float, control)),
        reversal_ratios=ratio(*control).tolist(),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
