"""Read the comparison from the journals, and check the separate geometry."""

import json
from math import log, pi

import numpy as np
import pytest
from scipy.optimize import brentq

from . import deform, stock, surface


def test_stock():
    data = stock.report()
    assert data == json.loads(stock.OUT.read_text())
    assert data["arms"] == [
        {"40/40": 8},
        {"28/40": 2, "30/40": 2, "40/28": 2, "40/30": 2},
    ]
    assert data["writes"] == data["timing"]["passed"] == 96
    assert data["timing"]["max_time"] < 0.732
    ordinary, lower, full, higher = data["mixes"]
    assert full["multiplicities"] == [3, 1, 1]
    assert set(full["reports"].values()) == {"1/5"}
    assert full["saturated"] and full["gap"] == 0
    assert ordinary["gap"] > 0.25
    for side in lower, higher:
        assert 0.00129 < side["gap"] < 0.00132
    assert data["slopes"]["entropy"] == pytest.approx(log(3) / 2)
    assert data["slopes"]["capacity"] == pytest.approx(-log(3) / 2)
    assert abs(data["slopes"]["stock_residual"]) < 1e-14
    assert not data["coarse"]["saturated"]
    assert data["coarse"]["probabilities"] == full["probabilities"]
    assert data["coarse_slopes"]["stock_residual"] == pytest.approx(log(1.5) / 2)


def test_surface():
    report = surface.report()
    assert report == json.loads(surface.OUT.read_text())
    assert report["writes"] == report["after_priority"] == 7663
    assert report["after_return"] == 7661
    assert report["kernel_error"] < 1e-14
    assert report["maximum_duration"] < 0.937


def test_ball_and_flat_limit():
    data = deform.report()
    assert data == json.loads(deform.OUT.read_text())
    assert min(data["clearance_lower_bounds"].values()) > 4 * deform.L
    target = data["conditional_eta_times_derivative_per_q"]
    assert target["area_at_fixed_volume"] == pytest.approx(-log(3) / 2)
    assert target["transverse_log_rate"] < 0
    assert target["normal_Einstein_at_home"] > 0
    errors = []
    for block in data["variations_per_lambda"]:
        assert block["volume_at_fixed_radius"] < 0
        assert block["area_at_fixed_volume"] < 0
        assert block["weighted_curvature"] / block[
            "area_at_fixed_volume"
        ] == pytest.approx(-1)
        errors.append(abs(block["small_ball_ratio"] - 1))
    assert 0 < errors[2] < errors[1] < errors[0] < 5e-5
    flat = deform.factors(deform.L, 0)
    assert flat["weighted_curvature"] / deform.L**4 == pytest.approx(32 * pi / 15)
    assert flat["small_ball_ratio"] == pytest.approx(1)
    with pytest.raises(ValueError):
        deform.factors(1)


def test_equal_volume_by_finite_differences():
    # Independent finite deformations of coordinate spheres. The initial
    # sphere has constant mean curvature so the first variation is shared
    # by all shapes that preserve the volume.
    t, w = np.polynomial.legendre.leggauss(24)
    radius = deform.L
    h = deform.H
    reference = deform.factors(radius)

    def area_volume(r, lam):
        x = np.sin(h * r) / h
        a = 2 * pi * x * x * (np.exp(-2 * lam * x * x * (1 - t * t)) @ w)
        y = np.sin(h * r * (t + 1) / 2) / h
        vol = pi * r * (w * y * y) @ np.exp(-3 * lam * np.outer(y * y, 1 - t * t)) @ w
        return a, vol

    v = area_volume(radius, 0)[1]

    def rim(lam):
        r = brentq(
            lambda x: area_volume(x, lam)[1] / v - 1,
            radius * 0.9,
            radius * 1.1,
            xtol=1e-17,
        )
        return area_volume(r, lam)[0]

    derivative = (rim(1) - rim(-1)) / 2
    assert derivative / reference["area_at_fixed_volume"] == pytest.approx(1, rel=1e-8)


def test_histogram_and_alphabets():
    from . import registers as r

    report = r.report()
    assert report == json.loads(r.OUT.read_text())
    assert report["timing"]["passed"] == report["writes"] == 261
    panels = report["panels"]
    for label, counts in (
        ("endpoints", [3, 1, 1]),
        ("with_position", [9, 4, 4]),
        ("with_offers", [24, 8, 8]),
        ("local_offer", [12, 12, 8, 8]),
        ("local_write", [8, 8, 6, 4] + [2] * 7),
    ):
        p = panels[label]
        assert p["multiplicities"] == counts
        assert p["saturated"] == (label != "with_position")
        residual = 0 if p["saturated"] else log(4 / 3) / 2
        for row in p["slopes"]:
            assert row["residual"] == pytest.approx(residual, abs=1e-14)
    assert panels["local_offer"]["mean_entropy_slope"] == pytest.approx(log(1.5) / 2)
    assert panels["local_write"]["mean_entropy_slope"] < -0.119
    # No reliance on last-bit differences to obtain the local classes.
    coarse = []
    records = dict(r.reservoir.load())
    slot, _ = r.radial.frames(records[r.reservoir.ARMS[0]][0])
    for i, t, h in records.values():
        pos, rows = r.readouts(i, t, h, slot)
        (words, hand, order, setting, *readings), ext = rows["local_write"]
        local = words, hand, order, setting, *(tuple(np.round(x, 2)) for x in readings)
        coarse.append((pos, local, ext))
    assert r.analyze(coarse) == panels["local_write"]
