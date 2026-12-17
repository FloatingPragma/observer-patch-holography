"""Conditional optical inversion from three inclinations, spacings and one azimuth gap."""

import json
from math import sin, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

from . import optical_ray as ray

OUT = Path(__file__).with_suffix(".json")


def cubic(stations, q):
    """Descending coefficients of sin²(beta) at fixed dimensionless impact q."""
    if len(stations) != 3 or not q > 0:
        raise ValueError("Use three stations and a positive impact.")
    x = ray.ranges(stations)
    if not 0 < x[2] < x[1] < x[0]:
        raise ValueError("Use three distinct outward crossings.")
    s = np.array([sin(t["angle"]) ** 2 for t in stations])
    matrix = np.column_stack((x**3, x, np.ones(3)))
    c3, c1, c0 = np.linalg.solve(matrix, s - q**2 * x**2)
    coeff = np.array([c3, q**2, c1, c0])
    # Check both endpoints and every interior critical point on the whole arc.
    turning = np.roots(np.polyder(coeff))
    for t in [
        x[2],
        x[0],
        *(z.real for z in turning if z.imag == 0 and x[2] < z.real < x[0]),
    ]:
        if not 0 < np.polyval(coeff, t) < 1:
            raise ValueError("Outside the static outgoing branch.")
    return coeff


def arc(coeff, lo, hi):
    c3, q2, c1, c0 = coeff

    def rate(x):
        return sqrt(q2 / (1 - (((c3 * x + q2) * x + c1) * x + c0)))

    return quad(rate, lo, hi, epsabs=2e-13, epsrel=2e-13)[0]


def predict(stations, first, bracket=(0.25, 1.6)):
    """Use the first gap only. Both bracket endpoints must be admissible."""
    _, a, b = ray.ranges(stations)
    lo, hi = bracket
    if not (0 < lo < hi and first > 0):
        raise ValueError("Positive ordered bracket and gap required.")
    q = brentq(lambda t: arc(cubic(stations, t), a, 1) - first, lo, hi, xtol=1e-14)
    coeff = cubic(stations, q)
    c3, q2, c1, c0 = coeff
    return {
        "impact": q,
        "mass": float(-c3 / (2 * q2)),
        "curvature": float(-c0 / q2),
        "linear": float(-c1 / (2 * q2)),
        "second": arc(coeff, b, a),
    }


def control(m, h):
    l = 0.04
    rows = ray.survey(m, l, linear=h)[:3]
    first, second = np.diff([s["azimuth"] for s in rows]).tolist()
    data = [{k: s[k] for k in ("angle", "spacing")} for s in rows]
    fit = predict(data, first)
    # Force the linear coefficient to zero, using no azimuth information.
    _, _, gain = ray.infer(data)
    q0 = gain * sin(data[0]["angle"]) / data[0]["spacing"]
    first_zero = arc(cubic(data, q0), ray.ranges(data)[1], 1)
    return {
        "input": {"mass": m, "curvature": l, "linear": h, "impact": 0.93},
        "stations": data,
        "first": first,
        "first_if_zero": first_zero,
        "fit": fit,
        "held_second": second,
        "held_error": second - fit["second"],
    }


def report():
    return {
        "scope": "Synthetic controls. Dimensionless parameters and angles in radians.",
        "arms": [control(m, h) for m in (-0.02, 0, 0.06) for h in (-0.03, 0, 0.03)],
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
