"""Check the active records, two witness geometries and the required tilt."""

from fractions import Fraction as F
from itertools import combinations
import json
from math import ceil, cos, radians, sin, sqrt

import pytest
from . import elevation as e


def test_pulses_and_controls():
    e.b.test_centre_beacons()
    r = json.loads(e.OUT.read_bytes())
    actual = e.run()
    assert r["receipt_sha256"] == actual["receipt_sha256"]
    assert len(r["comparisons"]) == 15
    phi = {s["face"]: s["degrees"] for s in json.loads(e.b.OUT.read_bytes())["beacons"]}
    assert [phi[i] for i in r["faces"]] == [-60, -30, 0, 30, 60]
    controls = {127: (0, 0, 0)}
    for i, t, h in zip(
        r["faces"],
        r["supplied_double_range"],
        r["supplied_elevation_degrees"],
        strict=True,
    ):
        controls[i] = (t, radians(h), radians(phi[i]))
    assert {tuple(p["ports"]) for p in r["comparisons"]} == set(
        combinations(controls, 2)
    )
    assert all(
        u[0] * v[1] > u[1] * v[0] for u, v in zip(e.XY8[:-1], e.XY8[1:], strict=True)
    )
    for row, live in zip(r["comparisons"], actual["comparisons"], strict=True):
        i, j = row["ports"]
        a, u, p = controls[i]
        b, v, q = controls[j]
        dot = sin(u) * sin(v) + cos(u) * cos(v) * cos(p - q)
        t = sqrt(a * a + b * b - 2 * a * b * dot)
        assert abs(t - row["example_duration"]) < 1e-13
        m = row["planar_16_times_duration_squared"]
        assert live["planar_16_times_duration_squared"] == m
        assert row["measured_both"] == live["measured_both"]
        n = row["measured_both"]
        assert n - 1 + 0.0849 < t < n - 0.0849
        assert n - 1 + 0.051 < sqrt(m) / 4 < n - 0.051
        assert ceil(t / 2) == n // 2


def test_bearing_requirement_and_symmetric_control():
    r = json.loads(e.OUT.read_bytes())
    g, m, h = r["if_azimuths_are_calibrated_in_degrees"].values()
    assert g < 40.232 and m > 46.53 and h > 41.76
    x = F(65, 189)
    # An observed mean or single elevation at or below the threshold is excluded.
    p = radians(60) - 0.000146
    assert 2 * sin(p / 2) * cos(radians(46.53)) > 2 * x
    assert sin(p) * cos(radians(41.76)) > 2 * float(x) * sqrt(1 - x * x)
    assert sin(radians(40.232) / 2) > x
    # An angle-preserving rotation of a planar aperture cannot meet both bins.
    assert max(64 * x * x, 1 + 48 * x * x) < F(276, 100) ** 2 < F(189, 65) ** 2
    for u, v in combinations(map(radians, range(-88, 90, 10)), 2):
        dot = sin(u) * sin(v) + cos(u) * cos(v) * cos(p)
        identity = (
            sin((u - v) / 2) ** 2 * cos(p / 2) ** 2
            + cos((u + v) / 2) ** 2 * sin(p / 2) ** 2
        )
        assert abs((1 - dot) / 2 - identity) < 1e-14
        assert 1 - dot * dot >= max(cos(u) ** 2, cos(v) ** 2) * sin(p) ** 2 - 1e-14
    with pytest.raises(ValueError):
        e.lower_limits(radians(15), 65 / 63)
