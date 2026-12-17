"""Conditional benchmarks, not simulation of an observed v5 light ray."""

import json
from math import acos, cos, pi, sin, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import quad, solve_ivp

OUT = Path(__file__).with_suffix(".json")
INVERSE = (1.0, 0.8, 0.6, 0.5)


def survey(mass, curvature, impact=0.93, linear=0.0, gain=2.25):
    """Generate exact-model data by radial quadrature, r0 = c = 1."""

    def f(x):
        return 1 - 2 * mass * x - curvature / x**2 - 2 * linear / x

    def w(x):
        return sqrt(1 - impact**2 * x**2 * f(x))

    def integral(g, x):
        return quad(g, x, 1, epsabs=2e-13, epsrel=2e-13)[0]

    stations = []
    for x in INVERSE:
        phi = integral(lambda u: impact / w(u), x)
        duration = integral(lambda u: 1 / (u**2 * f(u) * w(u)), x)
        stations.append(
            {
                "azimuth": phi,
                "angle": acos(w(x)),
                "spacing": gain * sqrt(f(x)),
                "echo": 2 * sqrt(f(1)) * duration,
            }
        )
    return stations


def harmonic(first, middle, last):
    """An observable with no time standard and no length standard."""
    a = middle["azimuth"] - first["azimuth"]
    b = last["azimuth"] - middle["azimuth"]
    assert 0 < a and 0 < b and a + b < pi
    w, v, u = (cos(s["angle"]) for s in (first, middle, last))
    return w * sin(b) + u * sin(a) - v * sin(a + b)


def ranges(stations):
    """No coordinates or common emission date enter this comparison."""
    t = np.array([s["spacing"] for s in stations])
    a = np.array([s["angle"] for s in stations])
    if np.any(t <= 0) or np.any((a <= 0) | (a >= pi / 2)):
        raise ValueError("Use a nonradial outward arc with positive intervals.")
    return (np.sin(a) / sin(a[0])) * (t[0] / t)


def infer(three):
    """Recover dimensionless mass and curvature in the vacuum family."""
    if len(three) != 3:
        raise ValueError("Reserve the other stations.")
    _, x, y = ranges(three)
    if not 0 < y < x < 1:
        raise ValueError("The three inverse ranges must be distinct and ordered.")
    t, u, v = [s["spacing"] ** 2 for s in three]
    d = (x * x * u - t) / (x * x - 1)
    e = (y * y * v - t) / (y * y - 1)
    b = (e - d) / (x + 1 / (1 + x) - y - 1 / (1 + y))
    a = d + b * (x + 1 / (1 + x))
    if a <= 0:
        raise ValueError("No positive time calibration.")
    m, l = b / (2 * a), (a - b - t) / a
    return float(m), float(l), sqrt(a)


def forecast(three, azimuths):
    """Integrate in azimuth, holding every surveyed angle at later marks out."""
    m, l, gain = infer(three)
    f0 = 1 - 2 * m - l
    q = sin(three[0]["angle"]) / sqrt(f0)

    def orbit(phi, y):
        x, w, _ = y
        return -w / q, q * (x - 3 * m * x**2), 1 / (q * (x * x - 2 * m * x**3 - l))

    y0 = [1, cos(three[0]["angle"]), 0]
    sol = solve_ivp(
        orbit,
        (0, max(azimuths)),
        y0,
        t_eval=azimuths,
        method="DOP853",
        rtol=1e-12,
        atol=1e-14,
    )
    if not sol.success:
        raise ValueError("Arc outside the assumed branch.")
    x, w, t = sol.y
    f = 1 - 2 * m * x - l / x**2
    if np.min(f) <= 0 or np.min(x) <= 0 or np.min(w) <= 0 or np.max(w) >= 1:
        raise ValueError("Arc outside the assumed branch.")
    return np.column_stack((np.arccos(w), gain * np.sqrt(f), 2 * sqrt(f0) * t))


def report():
    out = []
    for name, mass, curvature, linear in (
        ("flat", 0, 0, 0),
        ("vacuum", 0, 0.04, 0),
        ("compact", 0.06, 0, 0),
        ("both", 0.06, 0.04, 0),
        ("linear", 0, 0.04, 0.03),
        ("negative", -0.02, 0.04, 0),
    ):
        data = survey(mass, curvature, linear=linear)
        predicted = forecast(data[:3], [s["azimuth"] for s in data])
        observed = np.array([[s["angle"], s["spacing"], s["echo"]] for s in data])
        # Only the first nonzero echo sets the length unit here.
        fitted_scale = observed[1, 2] / predicted[1, 2]
        out.append(
            {
                "name": name,
                "synthetic": [mass, curvature, linear],
                "stations": data,
                "fitted": infer(data[:3]),
                "sign_statistic": harmonic(*data[:3]),
                "held_error": (observed[-1] - predicted[-1]).tolist(),
                "length_from_first_echo": float(fitted_scale),
                "held_echo_error": float(
                    observed[-1, 2] - fitted_scale * predicted[-1, 2]
                ),
            }
        )
    return {"scope": "Synthetic optical controls, c = r0 = 1", "arms": out}


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
