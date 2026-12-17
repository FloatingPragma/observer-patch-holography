"""Two-release clock invariant and the calibrated v5 forecast.

The pulse maps are synthetic controls.  Only the aperture readings are
taken from simulated v5 follow-up records.
"""

import json
import sys
from fractions import Fraction as F
from hashlib import sha256
from math import atan, atanh, pi, sqrt, tan, tanh
from pathlib import Path

import numpy as np

from ..coincidence import forecast
from . import relaunch
from .finite import WORDS

HERE = Path(__file__).resolve().parent
REGISTER = HERE.parent / "coincidence"
MARKS = "b79c0ab6c41056f850b310ae36e41497bc4dc996171c2d3cddb84b6fd047cd65"
EPS = 1 / 36
R = 4 / 5
S = 3 / 5
A = 1 / (3 * pi)
RATE = 4 * A / sqrt(2)
AXES = np.vstack([np.zeros(3), R * np.eye(3)])
ROLES = ("angle", "clock", "single", "two_gates")
M, N, B, T = F(3, 2), F(5, 2), F(1, 10), F(3, 5)


def coefficient(m=M, n=N, b=B, t=T):
    return (
        b**2
        * (m - 1) ** 2
        * (n - 1) ** 3
        * (n + 1)
        * (2 * t + b * ((m - 1) * n * (n - 1) - m - 1))
        / (4 * m * n**2)
    )


def jet(word, m=M, n=N, b=B, t=T, k1=1, k2=1):
    """After dividing by launch scale x, keep terms of orders 1 and x^2."""
    a, c = t, 0
    for char in word:
        origin, slope, k = (0, m, k1) if char.lower() == "a" else (b, n, k2)
        if char.isupper():
            slope = 1 / slope
        c = slope * c + k * slope * (slope**2 - 1) * (a - origin) ** 3 / 12
        a = origin + slope * (a - origin)
    return a, c


def pulse_delta(x, k, scale=1.0, warp=0.0):
    """Direct constant-curvature pulse maps on a smooth nonlinear display."""
    assert x > 0 and scale > 0

    def physical(stamp):
        return scale * stamp * (1 + warp * stamp)

    def display(stamp):
        return 2 * stamp / scale / (1 + sqrt(1 + 4 * warp * stamp / scale))

    def run(word):
        t = physical(float(T) * x)
        for char in word:
            launch, m = (
                (0, float(M))
                if char.lower() == "a"
                else (physical(float(B) * x), float(N))
            )
            if char.isupper():
                m = 1 / m
            assert t > launch
            if k == 0:
                t = launch + m * (t - launch)
            else:
                direct, inverse = (tanh, atanh) if k > 0 else (tan, atan)
                h = sqrt(abs(k))
                t = launch + 2 * inverse(m * direct(h * (t - launch) / 2)) / h
        return display(t)

    first, last = map(run, WORDS)
    return (first - last) / x**3


def cone(data):
    """Half signed difference of the stationary cone comparison, per drive."""

    def q(index, arm, role):
        item = data[index][arm]
        return forecast.aperture(item, 1 if not index else S**2, role)

    def reading(arm):
        centre = q(0, arm, "clock")
        assert min(centre) > 0
        return np.mean(
            [
                q(j, arm, "angle")
                + S**2 / (2 * R**2) * q(j, arm, "clock") / centre[::-1]
                for j in (1, 2, 3)
            ],
            axis=0,
        )

    return forecast.interval((reading(0) - reading(1)[::-1]) / (2 * EPS))


def forecasts():
    marks = REGISTER / "marks.json"
    assert sha256(marks.read_bytes()).hexdigest() == MARKS
    data = forecast.load("marks.json")
    manifest = HERE.parents[5] / "cloud/receipts/level202-r13952/manifest.json"
    assert (
        sha256(manifest.read_bytes()).hexdigest()
        == data["manifest"]
        == forecast.ref.SHA
    )
    reference = REGISTER / "reference.json"
    assert sha256(reference.read_bytes()).hexdigest() == data["reference"]
    rates = forecast.ref.interval(forecast.load("reference.json")["dwell"])
    assert data["bank"] == forecast.m.N
    np.testing.assert_array_equal(AXES, forecast.m.APERTURES[:4])
    records = data["rest"][:4]
    # Delta h at native gain. Entries are lower bound, point, upper bound.
    all_roles = {}
    for role in ROLES:
        pole, x, y, z = raw = [
            forecast.finite(b, axis, 1.0, role)
            for b, axis in zip(records, AXES, strict=True)
        ]
        bearing = 2 * EPS * (2 * z - x[::-1] - y[::-1]) / (S * R**2)
        all_roles[role] = {
            "four_secants": [forecast.interval(row) for row in raw],
            "centre": forecast.interval(12 * EPS * pole),
            "transverse": forecast.interval(bearing),
        }
    return {
        "manifest": data["manifest"],
        "marks_sha256": MARKS,
        "reference_sha256": data["reference"],
        "opportunities_per_sign": data["bank"],
        "reference_rate": rates,
        "conditional_half_contrast": all_roles,
        "static_cone_secant": cone(records),
    }


def experiment():
    return {
        **forecasts(),
        "same_axis_coefficient": str(coefficient()),
        "action_first_order": 2 * A * EPS / 7,
        "static_cone_derivative": (1 + 2 * R**2) * 2 * A / 21,
        "anisotropic_control": [relaunch.trial(x) for x in (0.1, 0.05, 0.025)],
        "synthetic_differences_per_cube": [
            {
                "x": x,
                "curvature": k,
                "display_scale": scale,
                "warp": warp,
                "difference": pulse_delta(x, k, scale, warp),
                "limit": float(coefficient()) * k * scale**2,
            }
            for k in (-1, 0, 1)
            for scale, warp in ((1, 0), (1.3, 0.2))
            for x in (0.1, 0.01, 0.001)
        ],
    }


if __name__ == "__main__":
    path = HERE / "commutator.json"
    result = experiment()
    if "--write" in sys.argv:
        path.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    expected = json.loads(path.read_text())
    name = "anisotropic_control"
    for row, other in zip(result.pop(name), expected.pop(name), strict=True):
        for key in ("plus", "minus", "signed"):
            np.testing.assert_allclose(
                row.pop(key),
                other.pop(key),
                atol=3e-8 if key == "signed" else 1e-10,
                rtol=0,
            )
        assert row == other
    name = "synthetic_differences_per_cube"
    for row, other in zip(result.pop(name), expected.pop(name), strict=True):
        np.testing.assert_allclose(
            row.pop("difference"), other.pop("difference"), atol=1e-8, rtol=0
        )
        assert row == other
    assert result == expected
    print("Verified v5 forecast and separate pulse-map controls.")
