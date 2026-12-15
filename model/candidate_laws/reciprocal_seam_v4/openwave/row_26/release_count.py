"""Mean free release from one weighted event count and relative pulse spacing."""

import json
from math import log, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import quad

from . import incoming as source

OUT = Path(__file__).with_suffix(".json")
BANDS = ((1 / 4, 3 / 8), (3 / 8, 1 / 2), (1 / 4, 1 / 2), (1 / 5, 1 / 4), (2 / 5, 1 / 2))


def q(x):
    return sqrt(1 - x * x)


def read(u, v, n, p):
    """n and p are log changes in lapse and radial gradient, at finite drive."""
    if not 0 < u < v < 1:
        raise ValueError("ordered radii required")
    # ∫ 4πr² N/√F dr times u/r at each event, per proper emitter interval.
    gate = quad(lambda x: 4 * pi * u * x * np.exp(n(x) - p(x)), u, v)[0] / (
        q(u) * np.exp(n(u))
    )
    reference = 2 * pi * u * (v * v - u * u) / q(u)
    # The proper spacing ratio is N(v)/N(u).
    return n(v) - n(u), log(gate / reference)


def mean(u, v, z, k):
    """First variation of inward acceleration after subtracting the blank."""
    return ((1 - v * v) * z + (v * v - u * u) * k) / (v - u)


def response(u, v, n, p, step=1e-5):
    a, b = (
        np.array(read(u, v, lambda x: t * n(x), lambda x: t * p(x)))
        for t in (step, -step)
    )
    z, k = (a - b) / (2 * step)
    return dict(z=z, k=k, inward_mean=mean(u, v, z, k))


def prediction(u, v, e):
    # A conditional exterior, used only to split the forecast into two readings.
    def common(x):
        return -e / (4 * x * (1 - x * x))

    z = common(v) - common(u)
    k = -common(u)
    return dict(energy=e, eta_z=z, eta_k=k, eta_inward_mean=mean(u, v, z, k))


def report():
    powers = source.reference()
    comparisons = []
    for u, v in BANDS:

        def bump(x, u=u, v=v):
            return 64 * (x - u) * (v - x)

        def zero(_):
            return 0.0

        comparisons.append(
            dict(
                radii=[u, v],
                effective_radius=sqrt(u * v),
                clock_error_gain=(1 - v * v) / (v - u),
                count_error_gain=u + v,
                localized=[prediction(u, v, e) for e in powers[:3]],
                unchanged=response(u, v, zero, zero),
                clock_inside=response(u, v, bump, zero),
                ruler_inside=response(u, v, zero, bump),
                both_inside=response(u, v, bump, bump),
            )
        )
    return dict(
        scope="Static spherical, normalized horizon. Conditional predictions and metric controls. No release used to infer the source.",
        incoming_sha256=source.s.sha256(source.OUT.read_bytes()).hexdigest(),
        bands=comparisons,
        recorded_spacing_change=None,
        recorded_count_change=None,
        measured_gravity=None,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
