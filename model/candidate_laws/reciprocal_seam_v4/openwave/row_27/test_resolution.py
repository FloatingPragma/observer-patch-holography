"""Explicit Cartesian directions, timestamp endpoints and radial light time."""

from math import cos, dist, pi, sin, sqrt
import json
from pathlib import Path

from scipy.integrate import quad

from . import resolution as v


def test_full_order():
    _, p, _ = v.records()
    pts = [(0, 0, 0)] + [
        (0.65, 0.637 * cos(k * 2 * pi / 3), 0.637 * sin(k * 2 * pi / 3))
        for k in range(3)
    ]
    pts.extend([(3727.35 + i, 0, 0) for i in (0, -0.87, 0.87)])
    centre = (-3727.35, 0, 0)
    for m in (0, 0.003, 0.01):

        def unit(pt):
            u = m / (2 * dist(pt, centre))
            return (1 + u) / (1 - u)

        for i, start in enumerate(pts):
            for j, end in enumerate(pts):
                if i == j:
                    continue
                length = dist(start, end)
                assert abs(length**2 - float(v.squared(i, j))) < 1e-7

                def index(t):
                    r = dist(
                        centre,
                        tuple(
                            (1 - t) * a + t * b for a, b in zip(start, end, strict=True)
                        ),
                    )
                    u = m / (2 * r)
                    return (1 + u) ** 3 / (1 - u)

                chord = length * quad(index, 0, 1)[0]
                threshold = p["direct_records"][i][j]
                for count in (threshold - 1, threshold):
                    for n in (
                        0,
                        min(p["productive_ticks"][i], p["productive_ticks"][j] - count),
                    ):
                        dt = (n + count) * unit(end) - n * unit(start)
                        assert dt < length if count < threshold else dt >= chord


def test_rate_and_release():
    result = v.read()
    assert result == json.loads(Path(v.__file__).with_suffix(".json").read_bytes())
    for m, field in [(0.01, "C_versus_B_phase_slip"), (1, "rejected_slip")]:
        R = 3727.35

        def lapse(s):
            area_radius = s * (1 + m / (2 * s)) ** 2
            return sqrt(1 - 2 * m / area_radius)

        assert abs(10224 * (1 - lapse(R) / lapse(2 * R)) - result[field]) < 1e-11
        if m == 0.01:
            gradient = (lapse(R + 1) - lapse(R - 1)) / 2
            value = gradient / lapse(R) / (1 + m / (2 * R)) ** 2
            assert abs(value - result["proper_inward_at_C"]) < 2e-16
    assert result["C_versus_B_phase_slip"] < 0.014 < 1 < result["rejected_slip"]
