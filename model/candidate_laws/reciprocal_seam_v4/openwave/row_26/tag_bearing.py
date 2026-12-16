"""A single oblique tag checks the two clocks without using either elapsed time."""

import json
from math import sqrt
from pathlib import Path

from scipy.integrate import quad

from . import crossed_tags as tags

OUT = Path(__file__).with_suffix(".json")
U, V = tags.U, tags.V
SINE = 1 / 4
IMPACT = SINE * U / sqrt(tags.HU)


def integrals():
    """Differentiate the fixed-home ray at fixed areal radii."""

    def h(r):
        return 1 - r**2

    def phase(r):
        return 1 - IMPACT**2 * h(r) / r**2

    def density(r):
        return IMPACT / (r**2 * sqrt(phase(r)))

    def z(r):
        return 1 / (r * h(r))

    def integral(f):
        return quad(f, U, V, epsabs=1e-13, epsrel=1e-13)[0]

    weight = integral(lambda r: density(r) / phase(r))
    c = integral(lambda r: density(r) * ((z(U) - z(r)) / phase(r) + r / h(r))) / weight
    d = integral(lambda r: density(r) / r) / weight
    return dict(
        aim_sine=SINE,
        arrival_sine=IMPACT * sqrt(tags.HV) / V,
        azimuth=integral(density),
        delay=integral(lambda r: 1 / (h(r) * sqrt(phase(r)))),
        weight=weight,
        c=c,
        d=d,
    )


def infer(p, z, clock_z, clock_b):
    obs = integrals()
    a = 5 * z / 8
    b = -(p + obs["c"] * a) / obs["d"]
    x = (clock_b - tags.J * (a + b) - tags.C * a) / tags.D
    return a, b, x, x + clock_z - z


def report():
    obs = integrals()
    common = obs["c"] + obs["d"]
    timing = tags.report()
    trials = []
    for row in timing["comparisons"]:
        a, b = row["A"], row["B"]
        p, z = -obs["c"] * a - obs["d"] * b, 8 * a / 5
        trials.append(
            dict(
                launch=p,
                incidence=p + z,
                recovered_AB_drifts=infer(p, z, row["z"], row["b"]),
            )
        )
    predictions = []
    for row in timing["forecasts"]:
        target = row["energy"] / 4
        predictions.append(
            dict(
                energy=row["energy"],
                launch_times_eta=-common * target,
                incidence_times_eta=(8 / 5 - common) * target,
            )
        )
    return dict(
        scope="Conditional oblique null flight between the same areal rims as the crossed tags. Axis and station keeping are inputs.",
        reference=obs,
        controls=trials,
        forecasts=predictions,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
