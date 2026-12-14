from fractions import Fraction as F
import json
from math import asin, sqrt

from . import overlapping_balls as balls


def test_receipt():
    data = json.loads(balls.OUT.read_bytes())
    assert data == balls.read()
    assert F(data["endpoint_bound"]) < F(885, 1000)
    assert F(data["strict_upper"]) == (1 + F(".147") / 100) / (1 + F(".147"))
    assert F(data["strict_upper"]) < F(".87313")
    assert data["curvature_measured"] is None
    assert 0.1304 < data["action_per_region"] < 0.133
    for row in data["controls"]:
        assert 0.82 < row["ratio"] < 0.87313
        assert row["assigned_area_ratio"] > row["required_area_ratio"]


def test_uniform_cap_and_closed_form():
    previous = 5
    for d in (0.0001, 0.001, 0.004, 0.05, 0.09, 0.134):
        k = balls.curvature(d)
        assert 5 * d / (1 + 4 * d) < k < 5 * d * (1 + d**2 / (3 * (1 - d)))
        assert 0 < k / d < previous
        previous = k / d
        z = k * (1 - d)
        exact = 1.5 * (asin(sqrt(z)) - sqrt(z * (1 - z))) / z**1.5
        assert abs(exact - (1 - d) ** (-1.5)) < 1e-11


def test_fixed_energy_control():
    for z in (0.002, 0.03, 0.2, 0.5):
        k2 = balls.volume_integral(z) ** (-2 / 3)
        assert abs(balls.curvature(1 - k2) - z / k2) < 1e-14


def test_differential_limit():
    for a in (0.147, 0.154):
        for beta in (0.001, 0.5, 1):
            for t in (0.0001, 0.001, 0.01):
                d = beta * a * t / (1 + a * t)
                assert abs(balls.curvature(d) / (5 * beta * a * t) - 1) < t
