"""Exact margins and a deliberately truncated oscillator control."""

from fractions import Fraction as F
from math import cos, cosh, exp, factorial, sqrt
from pathlib import Path
import json

import numpy as np

from . import route_bound as m
from . import light


def test_declared_chart_certificates():
    report = m.read()
    assert report == json.loads(Path(m.__file__).with_suffix(".json").read_bytes())
    results = report["trials"]
    assert [r["kind"] for r in results] == ["signal", "cancel"] * 2
    for r, lo, hi, a, b in zip(
        results,
        [3077, 1691, 3115, 1210],
        [4488, 2460, 4371, 1755],
        [1177, 198, 854, 46],
        [176, 23, 5125, 140],
        strict=True,
    ):
        lower, u = map(lambda z: F(str(z)), r["number"])
        assert lo <= 10000 * lower < 10000 * u < hi
        assert r["variance"][0] >= 6.928 and r["variance"][1] < 8.062
        for stop, w in [(0, a), (2, b)]:
            row = r["free_stops"][stop]
            e = F(row["electric"])
            test = e * e / (16 * F(str(r["variance"][1])))
            assert m.floor(test, u) * 10**7 > w
        assert all(
            t["normalized_floor"] > 0 and t["raw_floor"] > 0 for t in r["free_stops"]
        )
        assert m.floor(F(r["free_stops"][0]["electric"]) ** 2 / 36, u) > F(59, 10**6)
        assert 1 - 3 * u / 4 > F(663, 1000)
        assert lower / 4 * (1 - lower / 4) > F(29, 1000)
    assert results[0]["free_stops"][0]["raw_floor"] > 0.00149
    assert results[2]["free_stops"][0]["raw_floor"] > 0.00108
    assert results[0]["free_stops"][2]["raw_floor"] > 0.000224
    assert results[2]["free_stops"][2]["raw_floor"] > 0.00650


def test_error_control():
    for z, b in [(F(45, 100), F(63, 100)), (F(18, 10), F(16, 100))]:
        assert sum((-z) ** i / factorial(i) for i in range(14)) > b
    err = F(1, 100000)
    a, b = [(1 + 1 / x) / (x - err) for x in (F(63, 100), F(16, 100))]
    assert b / 2 + a * (2 / F(63, 100) + a * err) < 36


def test_one_truncated_control():
    # Plain numerical comparison only. Leaving off the rest of the chart
    # gives one local proxy, not the full vacuum.
    trial = m.load()["light"][0]
    faces = m.seam_extent.faces(trial)
    keys = sorted({e for _, col in faces for e in col})
    ids = {k: i for i, k in enumerate(keys)}
    c = np.zeros((len(keys), len(faces)))
    for j, (_, col) in enumerate(faces):
        for edge, w in col.items():
            c[ids[edge], j] = w
    room = light.Field(c, [n / 6 for n, _ in faces], keys, 0)
    _, shots = m.seam_extent.drive(trial)
    d = room.write @ light.pulse(room, *shots[0])
    for pulse in shots[1:]:
        d = room.phase * (d + room.write @ light.pulse(room, *pulse))
    receiver = light.pulse(room, *trial["receiver"]["offsets"], 1) @ room.field
    n = np.vdot(d, d).real
    v = receiver @ receiver
    shift, number, variance = m.moments(trial, faces)
    assert abs(float(shift) - 2 * receiver @ d.real) < 1e-10
    for actual, pair, gain in [(n, number, F(1, 36)), (v, variance, F(9))]:
        lo, hi = m.bracket(*pair, gain)
        assert lo < actual < hi
    assert 0.3992 < n < 0.3993 and 7.86 < v < 7.87
    r = exp(-n / 2)
    for k in [1 / (2 * sqrt(v)), 1 / 3]:
        z = k * (receiver @ d)
        w = -r * ((cos(z.real) - cosh(z.imag)) / (1 - r)) ** 2
        assert w < -m.floor(F(str(z.real)) ** 2, F(str(n)))
    assert light.read(trial)["bypass_N"] < 0.26
