"""A proposed survey of two equal geodesic balls in a spatial space form."""

import json
from math import acos, atan, cos, degrees, sin, tan
from pathlib import Path

from scipy.integrate import quad
from scipy.optimize import brentq

from . import overlapping_balls as balls, volume_control

OUT = Path(__file__).with_suffix(".json")


def segment(b):
    return b - sin(b) * cos(b)


def fraction(b, x):
    """Lens volume divided by the volume of one ball. x counts proper radii."""
    assert 0 <= x <= 2 and 0 <= b <= 0.95
    if not b:
        return 1 - 3 * x / 4 + x**3 / 16
    h = b * x / 2
    if b < 0.02:
        # Stable integral form even as the numerator and denominator vanish.
        def k(u):
            return sin((1 + u) * b) * sin((1 - u) * b) / (b * cos(b * u)) ** 2

        return quad(k, x / 2, 1)[0] / quad(k, 0, 1)[0]
    return 1 - (h - cos(b) ** 2 * tan(h)) / segment(b)


def predict(a, reciprocal):
    def gap(b):
        k = (1 + a) * sin(b) ** 2 if reciprocal else 5 * a
        return 1.5 * segment(b) - k**1.5

    b = brentq(gap, 0.7, 0.95, xtol=1e-14)
    c = cos(b) / (1 + cos(b))
    return dict(
        increment=a,
        angular_radius=round(b, 10),
        lens=round(fraction(b, 1), 10),
        rim=round((1 - c) / 2, 10),
        half_angle_degrees=round(degrees(acos(c)), 8),
    )


def matched_rim(calibration):
    """Extreme lens fractions if the rim fraction is independently in [.319,.321]."""
    out = []
    for row, j in [(calibration[-1], 0.319), (calibration[0], 0.321)]:
        b = row["angular_radius"]
        h = atan((1 - 2 * j) * tan(b))
        out.append(
            dict(
                rim=j,
                angular_radius=b,
                half_separation=round(h, 10),
                lens=round(fraction(b, 2 * h / b), 10),
            )
        )
    return out


def read():
    a, _ = balls.inputs()
    paths = [balls.OUT, volume_control.OUT]
    geo, linear = [json.loads(f.read_bytes()) for f in paths]
    assert geo["inputs"] == linear["inputs"]
    assert round(a, 10) == geo["increment"] == linear["contrast_slope"] / linear["unit"]
    controls = {
        name: [predict(z, recip) for z in (0.147, geo["increment"], 0.154)]
        for name, recip in (("reciprocal", True), ("linear_curvature", False))
    }
    return dict(
        inputs={p.name: balls.source.digest(p) for p in paths},
        separation=1,
        full_strength=controls,
        unknown_placement={k: matched_rim(v) for k, v in controls.items()},
        near_bound=round(fraction(0.95, 0.8), 10),
        far_bound=round(fraction(0, 1.6), 10),
        measured_overlap=None,
        measured_angle=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
