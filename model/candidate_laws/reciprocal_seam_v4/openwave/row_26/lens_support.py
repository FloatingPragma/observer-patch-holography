"""A missing part of a proper lens and an allocation with free placement."""

from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

from scipy.optimize import brentq

from . import lens_ruler as lens

OUT = Path(__file__).with_suffix(".json")
REGIONS = [frozenset(i for i in range(j, j + 3)) for j in (1, 2, 3)]
# lower,upper radial limit, |X|, |azimuth|, floor for sqrt(1-X²)
STRIPS = [
    (640, 700, 350, 430, 936),
    (700, 750, 250, 790, 968),
    (750, 800, 130, 950, 991),
    (800, 840, 50, 1050, 998),
]


def excluded():
    m = F(".46")
    c = F(".224")
    assert lens.fraction(0, F(".68")) > F(".505")
    assert m * m + F(".25") < F(".68") ** 2
    assert F(".5") * (1 - F(".475") ** 2 / 6) > F(".48")
    assert 1 - F(".76") ** 2 / 6 > F(".90")
    assert F(".8") ** 2 - F(".68") ** 2 < 4 * F(".48") * F(".9") * m * c
    assert c * c + F(".974") ** 2 < 1
    assert 1 - F(".95") ** 2 / 6 > F(".83")
    assert (1 - F(".798") ** 2 / 6) ** 2 > F(".79")
    ratio = F(0)
    for row in STRIPS:
        a, t, x, y, s = [F(z, 1000) for z in row]
        assert m + a > 1 and s * s + x * x < 1
        assert t * t + F(".25") + x * t <= 1
        q = F(".974") * s * (1 - y * y / 2) - c * x
        assert q > 0 and (1 - q) * m * a < F(".83") * (m + a - 1)
        ratio += F(".79") * (t**3 - a**3) * x * y / F(22, 7)
    assert ratio > F(".0108")
    return str(ratio)


def cost(weights, region):
    return sum(v for key, v in weights.items() if set(map(int, key)) <= region)


def free(b):
    d = brentq(lambda x: lens.fraction(b, x) - 0.5, 0.68, 0.8)
    t = lens.fraction(b, 2 * d)
    weights = {"12": 0.5, "23": 0.5 - t, "34": 0.5 - t, "45": 0.5, "3": t, "24": t}
    assert 0 < t < 0.5 and abs(sum(weights.values()) - 2) < 1e-12
    a, m, c = REGIONS
    assert all(abs(cost(weights, r) - 1) < 1e-12 for r in REGIONS)
    assert cost(weights, a & m) == cost(weights, m & c) == 0.5
    assert cost(weights, a & c) == cost(weights, a & m & c) == t
    return dict(
        angular_radius=b,
        adjacent_distance=d,
        outer_distance=2 * d,
        triple=t,
        allocation=weights,
    )


def read():
    src = json.loads(lens.OUT.read_bytes())
    return dict(
        lens_sha256=sha256(lens.OUT.read_bytes()).hexdigest(),
        missing_fraction_above=excluded(),
        free_flat=free(0),
        free_at_full_strength={
            k: free(rows[1]["angular_radius"])
            for k, rows in src["full_strength"].items()
        },
        measured_support=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2, allow_nan=False))
