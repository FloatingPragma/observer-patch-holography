"""Recover a common BC exchange rate from separate terminal comparisons."""

import json
from math import asin, hypot, pi, sin, sqrt
from pathlib import Path

import numpy as np

from ...dynamics import Sector

OUT = Path(__file__).with_suffix(".json")
BC = (1597177784, 1597177736)
LIMIT = 32


def measure(e):
    sector = Sector([BC], dict(zip(BC, (5, 4), strict=True)), [e])
    first = sector.evolve(1)
    odd = (1 - np.vdot(first, first[sector.swaps[0]]).real) / 2
    return tuple(
        float(z) for z in (abs(first[1]) ** 2, odd, abs(sector.evolve(2)[1]) ** 2)
    )


def fit(p, odd):
    r = (0.5 - odd) / p
    alpha = asin(sqrt(p * (1 + r * r)))
    return alpha, r


def lifts(alpha, r):
    return {
        (n, sign): (n * pi + sign * alpha) / hypot(1, r)
        for n in range(LIMIT + 1)
        for sign in (-1, 1)
        if 0 < n * pi + sign * alpha < LIMIT * pi
    }


def decode(first, second):
    """Inputs are only (one-write hop, one-write odd) at relative cuts 0 and −1."""
    left, right = [fit(*pair) for pair in (first, second)]
    a, b = lifts(*left), lifts(*right)
    best, other, *_ = sorted(
        (abs(g - h), i, j) for i, g in a.items() for j, h in b.items()
    )
    _, i, j = best
    g = (a[i] + b[j]) / 2
    d0, d1 = g * left[1], g * right[1]
    chi = (d0 - d1) / 3
    # Held change of three launch units.
    d3 = d0 - 9 * chi
    angle = hypot(g, d3)
    p = (g * sin(angle) / angle) ** 2
    return dict(
        branches=[list(i), list(j)],
        common_residual=best[0],
        next_residual=other[0],
        exchange=g,
        detunings=[d0, d1],
        chi=chi,
        corrected_work_if_common=1.5 * chi,
        predict_third=[p, 0.5 - p * d3 / g],
    )


def forecast(p, odd):
    return 1 - (2 * p - 1) ** 2 - (1 - 2 * odd) ** 2


def report():
    data = [measure(e) for e in (0, -1, -3)]
    out = decode(data[0][:2], data[1][:2])
    out.update(
        appointments=["base", "minus_one", "minus_three"],
        BC=list(BC),
        half_gap_cap_pi=LIMIT,
        columns=["hop", "odd", "hop_two"],
        measured=data,
        predict_two=[forecast(*t[:2]) for t in data],
    )
    return json.loads(json.dumps(out))


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
