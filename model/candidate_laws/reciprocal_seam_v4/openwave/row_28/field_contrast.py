"""Prediction for a separate field instrument and two measured control channels."""

import json
from pathlib import Path

import numpy as np

from . import ten_rays as t

r = t.r
OUT = Path(__file__).with_suffix(".json")
DIRECTION = np.array([1.0, 0, 0, 0.5])
STEPS = t.STEP / np.array([1, 2, 4])
SHARP = 1e-4
RATE = 0.0005


def compare(pairs):
    plus, minus = np.array(pairs).T
    s = plus + minus
    d = plus - minus
    diff = s[1] - s[0]
    return dict(
        even_difference=diff,
        odd_first=d[0],
        odd_miss=d[1] - 2 * d[0],
        held_odd_miss=d[2] - 2 * d[1],
        held_even_miss=s[2] - s[1] - 4 * diff,
        inferred_slope=None if abs(diff) < 1e-10 else 3 * d[0] / (STEPS[0] * diff),
    )


def forecast(sharp):
    a = sum(sharp) / 4
    b = 0.75 * sum(sharp[:2])
    values = [
        [-a * (a + sign * s * b) / (0.75 * s**2) for sign in (1, -1)] for s in STEPS
    ]
    step = STEPS[0] / 8
    extra = -a * (a + step * b) / (0.75 * step**2)
    return dict(sharp=sharp.tolist(), slope=b / a, values=values, extra_positive=extra)


def allowance(sharp):
    exact = forecast(sharp)["slope"]
    calibration = (6 - exact) * SHARP / (sum(sharp) - 3 * SHARP)
    floor = 6 * ((sum(sharp) - 3 * SHARP) / 4) ** 2 / (0.75 * STEPS[0] ** 2)
    return calibration + 42 * RATE / (floor - 4 * RATE)


def panel(key, f):
    h = r.md.response(key, f)
    _, sector, gates, lower, states = r.md.second.apparatus(key, f)
    u, _ = r.md.sweep(sector, gates)
    amp = u @ u @ states[:, 1:]
    trials = [
        [t.prepare(t.ANCHOR + sign * s * DIRECTION) for sign in (1, -1)] for s in STEPS
    ]

    def controls(measure):
        y = [[measure(x) for x in pair] for pair in trials]
        return dict(values=y, comparison=compare(y))

    sharp = h["P"].diagonal().real
    return dict(
        forecasts=dict(
            recurring=forecast(sharp), first=forecast(h["D"].diagonal().real)
        ),
        recurring_allowance=allowance(sharp),
        controls=dict(
            delayed=controls(lambda x: np.trace(h["delayed"] @ x).real),
            lower_4=controls(lambda x: r.probabilities(x, amp, lower[:, 4])),
        ),
        independent_field=None,
    )


def clean(x):
    if isinstance(x, dict):
        return {k: clean(v) for k, v in x.items()}
    if isinstance(x, list):
        return [clean(v) for v in x]
    return round(float(x), 10) if isinstance(x, (float, np.floating)) else x


def report():
    key, homes = r.v.find(r.md.GROUP)
    return clean(
        dict(
            group=r.md.GROUP,
            homes=homes.tolist(),
            manifest_sha256=r.v.o.ci.g.PIN,
            direction=DIRECTION.tolist(),
            steps=STEPS.tolist(),
            sharp_error=SHARP,
            normalized_field_error=RATE,
            fields={str(f): panel(key, f) for f in r.v.FIELDS},
        )
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
