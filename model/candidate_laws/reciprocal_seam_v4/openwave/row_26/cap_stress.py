"""Invert two static cap slopes and bound the support of the two field impulses."""

from fractions import Fraction
from hashlib import sha256
import json
from math import pi, sqrt
from pathlib import Path

from . import compact_action

OUT = Path(__file__).with_suffix(".json")


def secants(radii, lapses, slopes):
    """Return proper and static-time energy on enclosing caps, hbar=c=1."""
    a, b = radii  # areal radii
    n, m = lapses  # central lapse is one
    x, y = slopes
    if not (0 < a < b and 0 < m <= n <= 1):
        raise ValueError("Need ordered positive radii and compatible rim clock order")
    gain = (n + m) / (2 * pi * (b * b - a * a))
    return gain * (b * y - a * x), gain * (n * b * y - m * a * x)


def bounds(rows, tolerance):
    # Adverse endpoints of the two independent impulse readings, in millionths.
    x, y = rows[1][:2]
    u, v = rows[2][:2]
    return x + tolerance, y - tolerance, u - tolerance, v + tolerance


def ratio(data, k):
    x, y, u, v = data
    return (v - k * y) / (u - k * x)


def tight_rims(data, q):
    """At fixed outer to inner lapse ratio, maximize allowed inner lapse."""
    _, y, _, v = data
    e = (v * v - y * y) / (v * v + y * y)
    n = 2 * e / ((1 - q) + sqrt((1 - q) ** 2 + 4 * q * e**2))
    return n, q * n


def receipt():
    raw = compact_action.OUT.read_bytes()
    src = json.loads(raw)
    assert src["impulses"][:2] == [[1, 0], [0, 1]]
    assert list(map(len, src["faces"])) == [8, 12, 13]
    tol = 4110
    data = bounds(src["slopes_millionths"], tol)
    _, y, _, v = data
    curves = []
    for q in (0.50, 0.90, 0.95, 0.99, 0.999):
        n, m = tight_rims(data, q)
        h = sqrt((1 - n * n) / (1 - m * m))
        curves.append([q, round(n, 9), round(ratio(data, q * h), 9)])
    return dict(
        manifest_sha256=src["source"]["manifest_sha256"],
        compact_action_sha256=sha256(raw).hexdigest(),
        tolerance_millionths=tol,
        face_counts=[12, 13],
        measured_lapses=None,
        measured_areal_radii=None,
        proper_y_inside_over_x_total_limit=round(float(ratio(data, Fraction(y, v))), 9),
        static_y_inside_over_x_total_limit=round(ratio(data, 0), 9),
        conditional_columns=[
            "assumed_lapse_ratio",
            "max_inner_lapse",
            "max_static_ratio",
        ],
        conditional=curves,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(receipt(), indent=2) + "\n")
