"""Separate angular and timing checks on the measured two-route histories."""

from cmath import phase, rect
from fractions import Fraction as Q
from itertools import combinations
import json
from math import degrees, pi, sqrt
from pathlib import Path

import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_27.pentagon_light.geodesic.instrument import (
    vector,
)

DATA = json.loads(Path(__file__).with_name("readings.json").read_bytes())
CASES = DATA["cases"]


def test_unroll():
    e = rect(1, pi / 3)
    for c in CASES:
        r, b = c["r"], c["b"]
        a = r - b + b * e
        z = -r + b * e
        for i, (image, mid) in enumerate(((z, b * e), (e * z, (r / 2 - b) * (1 - e)))):
            via = c["cone"]["arms"][i]
            quotient = (image - mid) / (a - mid)
            assert abs(quotient.imag) < 1e-12 and quotient.real < 0
            assert abs(abs(a - image) - via["length"]) < 1e-8
            theta = degrees(phase((a - image) / (-image)))
            assert abs(theta - via["bearing"]) < 1e-6
        assert abs(abs(a) - abs(z)) < 1e-12
        x, y = c["cone"]["arms"]
        assert x["path"][2] == y["path"][2]
        assert abs(x["bearing"] - y["bearing"] - 30) < 1e-6


def test_path_count():
    # Enumerate all shortest negative-side regular walks. Keep only
    # paths with the correct midpoint sign and test the aperture gain.
    for c in CASES:
        r, b = c["r"], c["b"]
        later = c["direct"]
        left = right = 0
        for word in combinations(range(2 * r), r):
            j = sum(step < r for step in word)
            w = 1 if j < r - b else Q(1, 5) if j == r - b else 0
            if 2 * r - 1 in word:
                left += w
            else:
                right += w
        assert [right, 0, 0, 0, 0, left] == list(map(Q, later["side_weights"]))
        assert later["second_regular"]["magnetic"] == 98148
        assert abs(later["late_from_first"] + 30) > 0.7


def test_single_clock_order_and_regular_controls():
    for i, c in enumerate(CASES):
        g = c["cone_prediction"]
        assert (g["span_degrees"][0] > g["span_degrees"][1]) == (i == 0)
        assert (g["echo_minus_plus"] < 0) == (i == 0)
        assert c["echo_minus_plus"][0] > 0
        assert c["direct"]["first"] < c["direct"]["excess_at"]
        two = c["flat"]["arms"]
        assert two[0]["path"][2] != two[1]["path"][2]
        for a, b in zip(c["cone"]["arms"], two, strict=True):
            assert a["events"][-1]["at"] == b["events"][-1]["at"]
            lo, h = a["clock"]["radians"]
            k, m = b["clock"]["radians"]
            assert -0.016 < lo - m < 0 < h - k < 0.016
    assert 2 * sqrt(108) < 2 * 11


def test_unresolved_counts():
    assert vector(6, [10**4, 10**4, 0, 0, 0, 0])[1] == 27
    with pytest.raises(ValueError):
        vector(6, [3, 3, 0, 0, 0, 0])
    with pytest.raises(ValueError):
        vector(6, [100, 0, 100, 0, 0, 0])
