"""Certify a five-aperture coupling to isotropic circles and recount H's reports."""

import hashlib
import itertools
import json
from collections import defaultdict
from fractions import Fraction as F
from math import cos, sin, sqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
PINS = {
    "screen.json": "4c0e092a208b08418a0f50b63725a4564761616587c2d04547ad46c39846bc90",
    "screen_sites.json": "48af05be05695d2f8776dfd8721064269078c38fbf63281e7ed28c26374e88cc",
    "../../../../../cloud/receipts/level202-r13952/manifest.json": "e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a",
}
R = (F(1, 8), F(1, 8), F(1, 16), F(1, 16), F(9, 100))
OFFSETS = (F(0), F(0), F(35, 1000), F(6, 100))
# Mask integer in screen order. Endpoints in 1/1000 for sin(distance),
# 1/100 for cosine of tangent bearing. Each box certifies a lower bound.
BOXES = {
    2: [(92, 124, -100, 0)],
    16: [(127, 139, 90, 100)],
    18: [(100, 124, 74, 99)],
    26: [(64, 79, 65, 100)],
    30: [(15, 55, 9, 99)],
    6: [(47, 62, -100, -75)],
    22: [(59, 60, -12, -11), (60, 61, -10, -8), (61, 62, -8, -6)],
}


def box_bound(mask, box):
    """All circles in this box have exactly the requested crossing mask."""
    l, h, u, v = box
    x, y, z, w = F(l, 1000), F(h, 1000), F(u, 100), F(v, 100)
    assert 0 < x < y <= F(16, 100) and -1 <= z < w <= 1
    # Except on a tangent arc of probability at most 2/3, the second
    # direction has projection at most 1/2 towards the pole.
    assert (1 + y) ** 2 / 2 + F(1, 8) < 1 - R[0] ** 2
    assert not mask & 1
    for i, t in enumerate(OFFSETS, 1):
        small = (1 - y * y) * (t - t**3 / 6)
        lo = x * (1 - t * t / 2) - max(w * t, w * small)
        hi = y - min(z * t, z * small)
        least_z = max(z, -w, 0)
        if mask & (1 << i):
            assert max(lo**2, hi**2) + t * t * (1 - least_z**2) < R[i] ** 2
        else:
            assert max(0, lo, -hi) ** 2 > R[i] ** 2
    return (y * y - x * x) * (w - z) / 6


def certificate():
    # For the pole alone use x <= 1/10 and the same tangent restriction.
    # All displaced centres are within 0.06 radians of the tip.
    assert F(11, 10) ** 2 / 2 + F(1, 8) < 1 - (F(1, 8) + F(6, 100)) ** 2
    bounds = {1: F(1, 300)}
    for mask, boxes in BOXES.items():
        assert all(a[1] <= b[0] for a, b in itertools.pairwise(boxes))
        bounds[mask] = sum(box_bound(mask, box) for box in boxes)
    return bounds


def tickets(row):
    x, y, _, _ = map(float, row)
    s = sqrt(1 - sum(float(z) ** 2 for z in row[:3]))
    tip = (x + y) / 2 + s / sqrt(2)
    side = (x - y) / sqrt(2)
    dots = [s] + [tip * cos(t) + side * sin(t) for t in OFFSETS]
    return [
        F(round(10**12 * max(0, d - sqrt(1 - r * r)) / float(r) / s), 10**12)
        for d, r in zip(dots, R, strict=True)
    ]


def masks(rows, weights):
    mass = defaultdict(F)
    for y, w in zip(rows, weights, strict=True):
        b = tickets(y)
        assert max(b) < F(1, 2)
        low = 0
        for high in sorted(set(b) - {0}):
            key = sum(1 << j for j in range(5) if b[j] >= high)
            mass[key] += w * (high - low)
            low = high
    return mass


def recount(game, weights, gain, bounds):
    n = game["offers_per_site"]
    empirical = defaultdict(F)
    change = [F(0)] * 5
    for records, w in zip(game["journal"], weights, strict=True):
        count = 0
        for show, ans in records:
            if not show:
                count += ans
                continue
            plus, minus = ans
            size = sum(plus)
            assert size == sum(minus)
            count += size
            mask = sum(1 << (j - 5) for j in show if j >= 5)
            if mask:
                empirical[mask] += w * size / n
                for i in range(5):
                    if mask & (1 << i):
                        change[i] += w * (plus[2] - minus[2]) / n
        assert count == n
    assert set(empirical) == set(bounds)
    assert all(empirical[j] < b for j, b in bounds.items())
    estimates = [float(c * 18 / gain**2 * 10**6) for c in change]
    for val, (forecast, estimate, width) in zip(
        estimates, game["per_million"][5:], strict=True
    ):
        assert abs(val + estimate) < 1e-9 and abs(val + forecast) < width + 1e-9
    return {
        "blank_edge_change_microbits": [round(x, 9) for x in estimates],
        "min_mass_margin_factor": round(
            float(min(bounds[j] / empirical[j] for j in bounds)), 6
        ),
    }


def run():
    for file, expected in PINS.items():
        assert hashlib.sha256((HERE.parent / file).read_bytes()).hexdigest() == expected
    data = json.loads((HERE.parent / "screen.json").read_text())
    assert data["manifest"] == list(PINS.values())[-1]
    rows = json.loads((HERE.parent / "screen_sites.json").read_text(), parse_float=F)
    total = sum(y[-1] for y in rows)
    assert abs(total - 1) < F(1, 10**13) and len(rows) == 60
    weights = [y[-1] / total for y in rows]
    assert sum(r * r for r in R) < F(1, 2)
    bounds = certificate()
    mass = masks(rows, weights)
    assert set(bounds) == set(mass)
    assert all(mass[j] < b for j, b in bounds.items())
    disclosed = [sum(x for m, x in mass.items() if m & (1 << i)) for i in range(5)]
    assert all(x < r**2 for x, r in zip(disclosed, R, strict=True))
    return {
        "pins": PINS,
        "masks": {
            str(m): {"frozen_mass": str(mass[m]), "haar_lower": str(bounds[m])}
            for m in sorted(bounds)
        },
        "disclosed": list(map(float, disclosed)),
        "ref_bits_with_frozen_crossings": [float(r**2 / 2) for r in R],
        "ref_bits_without_frozen_crossings": [float(d / 2) for d in disclosed],
        "tests": {
            key: recount(data[key], weights, F(data["gain"]), bounds)
            for key in ("ray", "mixture", "shuffle")
        },
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
