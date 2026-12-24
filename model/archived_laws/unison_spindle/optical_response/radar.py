"""Opposite ball volume trends with the same sky, radial timing and radial convergence."""

from math import ceil
import json
import numpy as np

from . import impulse, angular

# Supplied one-way range, in active-write light travel units.
MULTIPLE = 3
GAP = 11.5


def power_limit(d, change, L, n):
    # g is a nonnegative dimensionless coefficient. A quintic interpolant
    # of adjacent values has |g'| <= 2 change/GAP and |g''| <= 6 change/GAP².
    return d * n * (n - 2) - 4 * L * change * n / GAP - 6 * L**2 * change / GAP**2


def construction(profiles, L):
    lower = min(r["bounds"][0] for r in profiles.values())
    upper = max(r["bounds"][1] for r in profiles.values())
    m = 1 / (MULTIPLE * np.sqrt(upper))
    d = 1 - 1 / (MULTIPLE * np.sqrt(lower))
    assert 0 < d < 1 and 0 < m < 1 - d
    step = d / 12
    a = 3
    while power_limit(d / 4, step, L, a) <= 1:
        a += 1
    change = 1 - d - m + step
    # Substitute x=1/u-1. The lower bound uses (1+x)^(-4) >= exp(-4x).
    b = max(a + 1, ceil(2 * change * (a + 4) / (m * step)))
    while power_limit(d / 2, change, L, b) <= 1:
        b += 1
    margin = 6 * (m * step / (a + 4) - change / b)
    assert margin > 0
    return dict(
        m=m,
        slack=d,
        step=step,
        slow=a,
        fast=b,
        margin=margin,
        change=change,
        radial_bounds=[power_limit(d / 4, step, L, a), power_limit(d / 2, change, L, b)],
    )


def run():
    raw = json.loads((impulse.HERE / "ball.json").read_bytes())
    L = MULTIPLE * angular.chart(3)[-1]["r0"]
    return dict(
        L=L,
        spacing=GAP,
        ratio=MULTIPLE,
        cases={k: construction(r["profiles"], L) for k, r in raw["cases"].items()},
    )


if __name__ == "__main__":
    (impulse.HERE / "radar.json").write_text(
        json.dumps(run(), indent=1, allow_nan=False) + "\n"
    )
