"""Held angle and time comparisons from a calibrated mixed phase response.

All timestamps are counts on matched preparations. The bare delay unit is
1/(sqrt(6) R). The response supplies a second, effective time calibration.
"""

import json
from itertools import product
from math import comb
from pathlib import Path

import numpy as np
from scipy.special import hyp1f1

HERE = Path(__file__).parent
SHIFT = 1.5


def rays():
    """A dodecahedral angular rule. External channel assignment."""
    g = (1 + np.sqrt(5)) / 2
    signs = (-1, 1)
    directions = list(product(signs, repeat=3))
    for i in range(3):
        for a, b in product(signs, repeat=2):
            directions.append(np.roll([0, a / g, b * g], i))
    n = np.array(directions) / np.sqrt(3)
    e = np.cross(n, [0, 0, 1])
    e[np.linalg.norm(e, axis=1) < 1e-12] = [1, 0, 0]
    e /= np.linalg.norm(e, axis=1, keepdims=True)
    return n, np.stack((e, np.cross(n, e)), axis=1)


def gains():
    """Twenty two-component apertures, two training readings, then three electric tests."""
    n, e = rays()
    a = np.zeros((20, 2, 5))
    a[::2, 0, 0] = 1 / np.sqrt(10)
    a[1::2, 1, 1] = 1 / np.sqrt(10)
    a[:, :, 2:] = e * np.sqrt(3 / (2 * len(n)))
    return a.reshape(40, 5)


def taps(radius):
    n, _ = rays()
    return np.rint(np.sqrt(6) * radius * n[:, 2] * SHIFT).astype(int)


def blur(values, radius):
    m = 6 * radius**2
    n = min(len(values) - 1, m)
    weights = np.array([comb(2 * m, m - j) / 4**m for j in range(n + 1)])
    weights[1:] *= 2
    return weights @ np.array(values[: n + 1])


def fit_self(values, radius):
    """Only the initial part of a team's phase records used to calibrate speed."""
    c = blur(values, radius)
    if not 0 < c < 1:
        raise ValueError("Unresolved calibration")
    return 4 * (1 / np.sqrt(c) - 1)


def low_band(values, radius, error):
    """Lower bound on cosine weight at angles <1/R per calibrated comparison."""
    if error < 0:
        raise ValueError("Expected nonnegative uncertainty")
    high = np.exp(-1.5)
    lower = blur(values, radius) - error - 2 * np.exp(-24)
    return max(0.0, (lower - high) / (1 - high))


def predict(radius, s):
    """Prediction on held counts. Include rounding at the actual apertures."""
    _, e = rays()
    projection = (3 / 40) * (e**2).sum(axis=1)
    return hyp1f1(2, 0.5, -s * (taps(radius) / radius) ** 2 / 24) @ projection


def continuum(s):
    """Reference with refined directions and a continuous delay."""
    z, w = np.polynomial.legendre.leggauss(64)
    a = w * hyp1f1(2, 0.5, -s * (SHIFT * z) ** 2 / 4) * 3 / 4
    return np.array([a @ ((1 + z * z) / 2), a @ ((1 + z * z) / 2), a @ (1 - z * z)])


def forecast(row):
    r = row["radius"]
    a, b = np.array(row["training"]).T
    fits = [fit_self(v, r) for v in (a, b)]
    predictions = np.array([predict(r, s) for s in fits])
    wrong = predict(r, 1)
    return {
        "radius": r,
        "fit": fits,
        "binomial": [blur(v, r) for v in (a, b)],
        "absolute_error_budget": 1e-5,
        "weight_below_inverse_radius": [low_band(v, r, 1e-5) for v in (a, b)],
        "A": predictions[0].tolist(),
        "B": predictions[1].tolist(),
        "uncorrected": wrong.tolist(),
        "angular_limit": continuum(np.mean(fits)).tolist(),
    }


def compare(prediction, held):
    measured = np.array(held["electric"])
    return {
        **prediction,
        "measured": measured.tolist(),
        "max_errors": {
            name: float(np.max(np.abs(measured - prediction[name])))
            for name in ("A", "B", "uncorrected")
        },
        "reversed_direction": held["reversed_direction"],
    }


def report(records):
    return [compare(forecast(row), row["held"]) for row in records["runs"]]


if __name__ == "__main__":
    print(
        json.dumps(
            report(json.loads((HERE / "merged_counts.json").read_text())), indent=2
        )
    )
