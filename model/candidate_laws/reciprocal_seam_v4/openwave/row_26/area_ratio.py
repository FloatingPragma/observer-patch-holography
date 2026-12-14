"""One reference, two changes and an independent angular radar test of area."""

from itertools import product
import json
from math import asin, log, sqrt
from pathlib import Path

import numpy as np

from . import patch_charge as c, patch_balance as b, prompt_balance as beam

OUT = Path(__file__).with_suffix(".json")
SIGNAL_ERROR = 0.0003
SIN_ERROR = 0.00002
RELATIVE_ERROR = 0.0002


def record(weights, branches, visits):
    rho = sum(x * t for x, t in zip(weights, branches, strict=True))
    two, four, six = b.e.repeats(rho, visits, 0)
    reconstructed, (_, p) = b.decode(two, four)
    np.testing.assert_allclose(reconstructed, weights, atol=3e-14, rtol=0)
    pooled = b.AGES @ beam.measure(rho, visits)
    np.testing.assert_allclose(pooled, (1 + 3 * p) / 8, atol=2e-14, rtol=0)
    return dict(
        branch_weights=weights.tolist(),
        repeat_at_0=[two, four, six],
        predicted_contrast=(1 + 3 * p) / 8,
        measured_contrasts=pooled.tolist(),
    )


def ratio(values):
    a, b, c = values
    if not a > b > c:
        raise ValueError("Need three resolved, decreasing areas")
    return (a - b) / (a - c)


def bracket(intervals):
    values = [ratio(v) for v in product(*intervals)]
    return [min(values), max(values)]


def sine_bounds(a, b, guard):
    """Allowed mean launch sine for a direct outward fan with a wider passing ray."""
    if not 0 < a < b < guard <= 1:
        raise ValueError("The control ray must clear both test rays")
    lo = sqrt(1 - (a / guard) ** 2)
    hi = sqrt(1 - (b / guard) ** 2)
    # Upper mean has density proportional to [1-(s/guard)^2]^(-3/2).
    return [(a + b) / 2, (a * hi + b * lo) / (lo + hi)]


def radius_interval(half_delay, separation, a, b, guard, sine_error, relative_error):
    """a and b are measured. guard is a certified lower bound."""
    if not (
        half_delay > 0
        and separation > 0
        and 0 <= relative_error < 1
        and 0 <= 2 * sine_error < b - a
    ):
        raise ValueError("Need separated rays, positive angle and a resolved delay")
    lower = sine_bounds(a - sine_error, b - sine_error, guard)[0]
    upper = sine_bounds(a + sine_error, b + sine_error, guard)[1]
    scale = (1 + relative_error) / (1 - relative_error)
    return [
        half_delay / separation / upper / scale,
        half_delay / separation / lower * scale,
    ]


def flat_check(radius, a, b):
    # Synthetic rays from R to 2R. The estimator never gets R.
    def ray(s):
        return sqrt(4 - s * s) - sqrt(1 - s * s), asin(s) - asin(s / 2)

    u, v = ray(a)
    w, x = ray(b)
    return radius_interval(
        radius * (w - u), x - v, a, b, 0.79, SIN_ERROR, RELATIVE_ERROR
    )


def run():
    source = c.a.check_chart()
    visits = c.a.layer_matrices()
    cycle, *_ = c.d.setup(visits)
    branches = list(c.d.branches(cycle))
    _, ref = c.prepare()
    weights = [ref, c.RANKS / 26, ref / 5 + np.array([0.0, 0.0, 0.8])]
    rows = {
        name: record(w, branches, visits)
        for name, w in zip(("reference", "uniform", "high_mix"), weights, strict=True)
    }
    contrasts = [r["measured_contrasts"][0] for r in rows.values()]
    trials = {}
    for name, price in (
        ("reciprocal", lambda t: 1 / t),
        ("product", lambda t: -log(t)),
    ):
        values = [price(t) for t in contrasts]
        bounds = [[price(t + SIGNAL_ERROR), price(t - SIGNAL_ERROR)] for t in contrasts]
        controls = [flat_check(sqrt(v / values[0]), 0.46, 0.50) for v in values]
        trials[name] = dict(
            predicted_fraction=ratio(values),
            fraction_with_contrast_error=bracket(bounds),
            synthetic_flat_radar_radius_intervals=controls,
            synthetic_flat_radar_fraction=bracket(
                [[x * x, y * y] for x, y in controls]
            ),
        )
    return dict(
        source=source,
        follow_up=rows,
        assumed_absolute_contrast_error=SIGNAL_ERROR,
        conditional_area_predictions=trials,
        synthetic_radar_design=dict(
            launch_sines=[0.46, 0.50],
            control_minimum_sine=0.79,
            absolute_sine_error=SIN_ERROR,
            relative_error_each_in_half_delay_and_separation=RELATIVE_ERROR,
            scope="Separate flat annuli with outer radii twice inner radii. Instrument control only.",
        ),
        v4_angular_radar=None,
        proper_volume=None,
        calibrated_area=None,
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
