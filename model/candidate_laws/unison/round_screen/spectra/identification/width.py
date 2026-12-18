"""Check interval clocks at arbitrary placements and gains on an Arc booking."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.stats import beta

from .archive import PULSE, QUIET, RUNS, reports
from .exposure import intervals

# One pin interval plus both tails in three bins for two windows and two axes.
RISK = .05 / (25 * len(RUNS))


def pin_interval(bundle, risk=RISK):
    """Project onto a unit vector chosen before the current pointer noise."""
    previous = bundle[:-1, :, 1]
    length = np.linalg.norm(previous, axis=1, keepdims=True)
    direction = np.divide(previous, length, out=np.zeros_like(previous), where=length > 0)
    direction[length[:, 0] == 0, 0] = 1
    change = bundle[1:, :, 2] - bundle[1:, :, 0]
    x = np.einsum("ij,ij->i", change, direction)
    y = np.einsum("ij,ij->i", bundle[1:, :, 1], direction)
    return intervals(x, y, risk)


def angle(signs, risk=RISK, *, odd=False):
    """A lower bound on the largest unaliased angle, upper on the smallest."""
    return angle_counts(len(signs), int(np.sum(signs == 1)), risk, odd=odd)


def angle_counts(n, k, risk, *, odd):
    if not 0 <= k <= n:
        raise ValueError("invalid sign counts")
    low = beta.ppf(risk, k, n - k + 1) if k else 0.
    high = beta.isf(risk, k + 1, n - k) if k < n else 1.
    def phase(p):
        if odd:  # Minus sine on the first quadrant.
            return float(np.arcsin(max(0., 1 - 2*p)))
        return float(np.arccos(2*p - 1))

    return dict(n=n, plus=k, lower=phase(high), upper=phase(low))


def bound(wings, middle, k, n, half_circle):
    """Greatest optical step left by a necessary condition, in radians."""
    lower = middle["lower"]
    upper = max(w["upper"] for w in wings)
    widest = np.pi/2 if half_circle else np.pi
    maximum = widest / (k*n)
    if lower == 0:
        return maximum
    if upper <= lower:
        return 0.

    def slack(delta):
        b = n * delta / 2
        far = (k - .5) * n * delta
        offset = 0 if half_circle else 1
        return upper * (np.cos(far) + offset) - lower * (np.cos(b) + offset)

    if slack(maximum) >= 0:
        return maximum
    return float(brentq(slack, 0., maximum, xtol=1e-14))


def panel(hands, n, k, *, odd=False):
    width = 2*k*n
    if n < 2 or len(hands) < width + 1:
        return None
    # Matched writes 1 through width+1. Retain every adjacent reset on this axis.
    raw = hands[:width+1, int(odd)::2]
    selected = np.where(raw[:-1] != 0, raw[1:], 0)

    def bin_result(start, end):
        block = selected[start:end]
        return angle(block[block != 0], odd=odd)

    left = bin_result(0, n//2)
    middle = bin_result(k*n - n//2, k*n + n//2)
    right = bin_result(width - n//2, width)
    common = [max(row["lower"] for row in (left, middle, right)),
              min(row["upper"] for row in (left, middle, right))]
    return dict(left=left, middle=middle, right=right,
                constant=common if common[0] <= common[1] else None,
                limit=bound([left, right], middle, k, n, k == 3))


def assess(level, tape, hands):
    pin = pin_interval(tape["rate"])
    low = min((pair[0] or 0.) for pair in pin) if pin else 0.
    return dict(pin=pin, optical_lower=max(0., 2*low),
                pi_width=panel(hands, 2**level, 3), free_width=panel(hands, 2**level, 5),
                odd_pi=panel(hands, 2**level, 3, odd=True),
                odd_free=panel(hands, 2**level, 5, odd=True))


def analyze(root, level, seed):
    _, tape, _, hands, info = reports(root, level, seed)
    return dict(**info, **assess(level, tape, hands))


def run(root):
    return dict(law="Unison Arc", release=PULSE, unforced=QUIET, risk=RISK,
                runs=[analyze(root, level, seed) for level, seed in RUNS])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(args.archive), indent=2, allow_nan=False)
                           + "\n", encoding="utf-8")
