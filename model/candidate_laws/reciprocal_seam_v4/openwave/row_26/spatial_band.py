"""Stationary spatial moment from angles on one track, without intermediate radii."""

from math import sqrt, tan
from pathlib import Path
import json

import numpy as np
from numpy.polynomial.legendre import leggauss

from . import angular_release as ray

OUT = Path(__file__).with_suffix(".json")
STEP = 0.001
BINS = 512


def primitive(r):
    q = sqrt(1 - r * r)
    return r / q - q / r


def track(u, v, s, t, kind):
    end, detector, _ = ray.flight(u, v, s, t, kind)
    return end, lambda phi: 1 / tan(detector(phi)[1])


def integral(path):
    span, cot = path
    nodes, weights = leggauss(24)
    return float(
        span
        * 0.5
        * sum(w * cot(span * (1 + y) / 2) for y, w in zip(nodes, weights, strict=True))
    )


def bracket(path, n=BINS):
    """Endpoint sums conditional on increasing cotangent in azimuth."""
    span, cot = path
    vals = np.array([cot(t) for t in np.linspace(0, span, n + 1)])
    if np.any(np.diff(vals) < 0):
        raise ValueError("nonmonotone samples")
    return [float(span * x.mean()) for x in (vals[:-1], vals[1:])]


def report():
    pulse = json.loads(OUT.with_name("shell_readout.json").read_bytes())
    energies = [p["shells"][0]["energy_from_clock"] for p in pulse["predictions"][:2]]
    out = []
    for u, v in ray.BANDS:
        gain = primitive(v) - primitive(u)
        minus, plus = (bracket(track(u, v, 0.5, t, "exterior")) for t in (-STEP, STEP))
        secant = [(x - y) / (2 * STEP) for x, y in zip(plus, minus[::-1], strict=True)]
        cross = []
        for s in (0.5, 1 / 3):
            a, b = (integral(track(u, v, s, t, "exterior")) for t in (-1e-5, 1e-5))
            cross.append((b - a) / 2e-5)
        out.append(
            dict(
                band=[u, v],
                gain=gain,
                eta_response=[e * gain / 4 for e in energies],
                finite_interval=secant,
                computed_derivatives=cross,
            )
        )
    return dict(synthetic_step=STEP, bins=BINS, examples=out, observed_track=None)


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
