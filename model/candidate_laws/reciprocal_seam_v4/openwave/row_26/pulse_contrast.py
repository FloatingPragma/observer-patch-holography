"""Calibrate the signed contrasts for the compact Maxwell preparation."""

import json
from math import log, log1p, pi, sqrt
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.integrate import quad

OUT = Path(__file__).with_suffix(".json")


def radial(r):
    u = np.clip((r - 2) / 2, 0, 1)
    g = 1 - 10 * u**3 + 15 * u**4 - 6 * u**5
    return 3 * g - 15 * r * u**2 * (1 - u) ** 2


def occupation(order=12):
    """Split s<=r, s=ur. The inner integrals have polynomial degree at most 13."""
    x, w = leggauss(order)

    def integral(u):
        stops = (0, 2, 2 / u, 4) if u > 0.5 else (0, 2, 4)
        total = 0.0
        for a, b in zip(stops, stops[1:]):
            r = (a + b + (b - a) * x) / 2
            total += (b - a) / 2 * (w @ (r**3 * radial(r) * radial(u * r)))
        return (2 / 3) * u * (log1p(u) - log1p(-u)) * total

    return quad(integral, 0, 1, points=[0.5], epsabs=1e-10, epsrel=1e-11)[0]


def estimate(y0, y1, yplus, yminus, nu):
    """Values per arm, averaged over the three pulse axes if needed."""
    return nu * (y1 - y0 + (yplus - yminus) / sqrt(2))


def bound(span, bx, bz, nu):
    return nu * span * (bx + bz / sqrt(2))


def report():
    nu = occupation()
    span = 2 * log(5)
    rows = []
    for r in (0.5, 1.0, 1.5):
        required = 4 * pi**2 * r**4 / 15
        rows.append(
            {
                "radius": r,
                "drop_per_t": round(required, 10),
                "drop_per_nu_t": round(required / nu, 10),
                "necessary_common_overlap_if_guard_range": round(
                    required / bound(span, 1, 1, nu), 10
                ),
            }
        )
    return {
        "scope": "global control modes for the compact source, fixed boundary instrument, no recorded area supplied",
        "occupation_per_squared_amplitude": round(nu, 9),
        "example_range_nats": round(span, 9),
        "thresholds": rows,
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
