"""Exact axis check, independent work, overlap, and optical curvature controls."""

import json
import math

import numpy as np
from scipy.integrate import quad

from model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.direct.triangle import (
    angles as a,
)

DATA = json.loads((a.HERE / "readings.json").read_text())


def test_exact_back_bearing():
    # Scale the signed A-to-B signal at count n by 3 * 64^4 * 9^(n-1).
    # The next pilot image cannot reach a detector by count 73.
    i, j = np.ogrid[-96:96, -96:96]
    w = (np.maximum(64 - (i**2 + i * j + j**2), 0) ** 4).astype(object)
    here = (96 + 24, 96)
    neighbours = tuple((a.DIR + here).T)

    def adjacent(z):
        return sum(np.roll(z, tuple(d), axis=(0, 1)) for d in a.DIR)

    prev = np.zeros_like(w)
    cur = adjacent(w) - 6 * w
    timed = power = direction = 0
    for n in range(1, 73):
        nxt = 12 * cur + adjacent(cur) - 81 * prev
        if n >= 48:
            grad = cur[neighbours] @ np.array([2, 1, -1, -2, -1, 1], dtype=object)
            direction = 81 * direction + grad * (nxt[here] - 81 * prev[here])
            timed = 81 * timed + n * cur[here] ** 2
            power = 81 * power + cur[here] ** 2
        prev, cur = cur, nxt
    assert 59828 * power < 1000 * timed < 59829 * power
    denominator = 108 * (3 * 64**4 * 9**71) ** 2
    assert 1000 * direction < -4 * denominator
    for row in DATA["trials"].values():
        for leg in row["blank"].values():
            assert abs(timed / power - leg["count"]) < 1e-12
            assert abs(direction / denominator + leg["strength"]) < 1e-14
        np.testing.assert_allclose(row["angles"], 60, rtol=0, atol=1e-12)


def test_same_work_and_crossing():
    disk = a.HERE.parents[4] / "row_26/vacuum_release/retarded/cold/region/disk"
    ref = json.loads((disk / "readings.json").read_text())["384"]["data"]["20"][
        "readings"
    ]
    for name, row in DATA["trials"].items():
        assert len(row["arms"]) == 4
        for arm in row["arms"]:
            work = ref[f"disk/{arm['s']}/{arm['m']}"]["energy"]
            assert abs(arm["work"] - work) < 2e-14
            if name == "crossing":
                assert arm["overlap"] > 0.002
                assert arm["dark_peak"] > 0.04
            else:
                assert arm["dark_peak"] == 0
            for key in (
                "max_count_change",
                "max_angle_change",
                "max_bearing_change",
                "max_trace_error",
            ):
                assert arm[key] < 5e-12


def test_detection():
    lo, late, hi = DATA["calibration"]
    assert lo["degrees"] < 176 < 184 < hi["degrees"]
    assert abs(lo["degrees"] + hi["degrees"] - 360) < 1e-12
    blank = DATA["trials"]["crossing"]["blank"]["BA"]
    assert 0.6 < late["count"] - blank["count"] < 0.7


def test_optical_excess_by_area_integral():
    # Check the independently integrated angle sum against Gauss-Bonnet.
    for row in DATA["optical_controls"]:
        mu = row["mu"]
        if not mu:
            assert abs(row["deficit"]) < 1e-12
            continue

        def f(r):
            return 1 - 2 * mu / r

        def weight(r):
            return mu * (2 - 3 * mu / r) / (r**2 * f(r) ** 1.5)

        def integral(r):
            return quad(weight, r, 10)[0]

        # Exchange order: first integrate -K dA in radius from each arc
        # to r=10, then subtract the outer wedge from the inner wedge.
        q = 8 * math.sin(row["angles"][0] / 2) / math.sqrt(f(8))
        d = 9.98
        p = d / math.sqrt(f(d))

        def lower(r):
            return integral(r) * q / (r * math.sqrt(r * r - q * q * f(r)))

        def upper(t):
            r = d + t * t
            return 2 * integral(r) * p / math.sqrt(r * (r * r + r * d + d * d - p * p))

        area = 2 * (quad(lower, 8, 10)[0] - quad(upper, 0, math.sqrt(10 - d))[0])
        assert area > 0.0003
        assert abs(area - row["deficit"]) < 1e-12
