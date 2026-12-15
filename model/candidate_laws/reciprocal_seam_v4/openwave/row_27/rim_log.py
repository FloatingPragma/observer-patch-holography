"""Source contrasts and conditional echo predictions on a single fixed rim."""

from math import acosh, asinh, exp, log, log1p, sinh, sqrt
from pathlib import Path
import json

import numpy as np
from scipy.integrate import quad

OUT = Path(__file__).with_suffix(".json")
Q = 3 / 5
STEP = 1 / 6000
FLOOR, CEILING = 1e-6, 14
SECTORS = np.array([[1, 2, 3, 4], [1, 4, 3, 0], [1, 0, 0, 0]]) / np.array(
    [[10], [8], [1]]
)
BLANK = np.array([10, 16, 1]) / 27
DRIVES = np.array([[15, -12, -3], [-20, 40, -20]]) / 9


def delay(s, q):
    """Sender's zero-corrected half-return divided by the antipodal reading."""
    a = acosh(1 / q)
    return asinh(sinh(a) * sqrt(s)) / a


def invert(y, q):
    a = acosh(1 / q)
    return (sinh(a * y) / sinh(a)) ** 2


def score(s):
    if s <= 0:
        return -log(CEILING)
    return -log(min(CEILING, max(FLOOR, -log(s))))


def contrast(values):
    return (DRIVES @ SECTORS @ np.array(values) * STEP).tolist()


def deficit(q):
    """Log of the raw time deficit, minus the uniform-reference mean."""
    a = q * q / (1 - q * q)
    k = 1 / sqrt(a)

    def correction(t):
        # t=-log(s). Evaluate only the smooth discrepancy from -log(t).
        gap = 2 * (asinh(k) - asinh(k * exp(-t / 2)))
        return log(t / gap)

    bias = np.array(
        [
            quad(lambda t: d * exp(-d * t) * correction(t), 0, 48, epsabs=1e-12)[0]
            for d in range(1, 5)
        ]
    )
    means = np.log(np.arange(1, 5)) + bias - bias[0]
    return dict(
        q=q,
        means=means.tolist(),
        shift=contrast(means),
        bound=((1 + a) * log1p(a) - a * log(a)) / 2,
    )


def report():
    half = invert(0.5, Q)
    q = 2 * half / (1 - 2 * half)
    logs = np.log(np.arange(1, 5))
    cutoff = [
        quad(
            lambda s: d * s ** (d - 1) * score(invert(delay(s, Q), q)),
            0,
            1,
            points=[exp(-CEILING), exp(-FLOOR)],
            epsabs=1e-11,
            epsrel=1e-11,
        )[0]
        for d in range(1, 5)
    ]
    fixed = 0.5
    changed = fixed + STEP * fixed * (1 - fixed) * (fixed - half) ** 2
    return dict(
        release="20261203-electric-seams-v1",
        level=202,
        seed=2026120202,
        manifest_sha256="4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47",
        uniform_half=half,
        inferred_q=q,
        right_angle=delay(fixed, Q),
        changed_right_angle=delay(changed, Q),
        dimension_log=logs.tolist(),
        uniform_subtracted_clipped=(np.array(cutoff) - cutoff[0]).tolist(),
        blank=float(BLANK @ SECTORS @ logs),
        shift=contrast(logs),
        clipped_shift=contrast(cutoff),
        raw_deficit=[deficit(x) for x in (Q, 0.1, 0.01, 0.001)],
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
