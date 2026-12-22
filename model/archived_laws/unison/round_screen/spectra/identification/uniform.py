"""Isolate the uniform restoring term by cancelling every signed side response."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.stats import norm

from ...geometry import chart
from .archive import PULSE, QUIET, RUNS, reports
from .exposure import quadratic
from .restoring import PRECISION

BAND = 16
RISK = .05 / len(RUNS) / BAND


def components(rate, position, m, size=BAND):
    """Sine contrasts of the two uniform readings, in order from the lowest."""
    length = len(rate)
    if len(position) != length - 1 or length < 2:
        raise ValueError("one boundary between each two consecutive rates required")
    phase = np.pi * np.arange(1, min(size+1, length)) / length
    basis = np.sqrt(2 / length) * np.sin(np.outer(phase, np.arange(1, length)))
    observed = basis @ (rate[:-1] - rate[1:])
    pins = basis @ position
    variance = (2*np.sin(phase/2)**2 / PRECISION + PRECISION*m*m/2)
    return observed, pins, variance


def outer(y, x, variance, risk=RISK):
    """Invert a two-sided normal check, keeping disconnected and unbounded sets."""
    critical = norm.isf(risk/2)**2
    a = x**2 - critical/(2*PRECISION)
    b = -x*y
    c = y**2 - critical*variance
    return quadratic(a, b, c)


def intersect(a, b):
    result = []
    for left, right in a:
        for lo, hi in b:
            x = max(left, lo) if None not in (left, lo) else (lo if left is None else left)
            y = min(right, hi) if None not in (right, hi) else (hi if right is None else right)
            if x is None or y is None or x <= y:
                result.append((x, y))
    return result


def compare(faces, bundle):
    surface = chart(faces)
    m = float(np.sqrt(1.5) / (2 * surface.radius))
    weights = np.sqrt(surface.area / surface.area.sum())
    opening, rate, closing, pulse = np.moveaxis(bundle, -1, 0)
    if np.any(pulse):
        raise ValueError("no applied pulse allowed")
    rate = rate @ weights
    boundary = ((closing[:-1] + opening[1:]) / 2) @ weights
    y, x, variance = components(rate, boundary, m)
    region = [(None, None)]
    for values in zip(y, x, variance, strict=True):
        region = intersect(region, outer(*values))
    return dict(gain=m, rate_difference=y.tolist(), position=x.tolist(),
                noise_floor=variance.tolist(), confidence=region)


def analyze(root, level, seed):
    faces, tape, _, _, info = reports(root, level, seed)
    return dict(**info, **compare(faces, tape["rate"]))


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
