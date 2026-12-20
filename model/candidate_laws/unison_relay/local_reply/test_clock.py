"""Checks separate from the opposed-sum inference."""

import json
from math import cos, pi, sqrt
import numpy as np
import pytest
from flint import ctx
from .. import trace
from ..echo.test_echo import compare
from . import clock
from .clock import main, side, loop, travel


def test_report():
    r = clock.report()
    compare(r, json.loads((main.HERE / "clock.json").read_bytes()))
    assert r["archive"]["writes"] == 1980
    assert r["comparison"]["epsilon"] < 7e-6
    assert r["comparison"]["patch_radius_upper"] < 0.00677
    assert r["comparison"]["centre_radius_upper"] < 0.00566
    assert r["illustrations"][0]["far_deficit"] > 0.025
    assert r["comparison"]["direct"]["common_split_upper"] < 0.004785
    assert r["comparison"]["direct"]["unequal_far_upper"] < 0.004790
    assert r["comparison"]["loop"]["short_radius_upper"] < 0.003225
    assert r["comparison"]["loop"]["far_radius_upper"] < 0.006100
    tighter = r["comparison"]["loop"]["refined"]
    assert max(tighter["far_radius_upper"], tighter["short_radius_upper"]) < 0.003235
    for row in r["illustrations"]:
        alt = row["unequal_near"]
        assert alt["opposite"] == pytest.approx(1)
        assert alt["short_proper"] + alt["long_proper"] == pytest.approx(2)
        assert alt["loop_excess"] > 0.0029
        assert alt["short_time"] < 0.1
    assert all(low <= 0 <= high for low, high in r["cosine"].values())


def test_blind_probability_prediction():
    reference, predictions = {}, {}
    thresholds = {**main.brackets(), **clock.read_extra(side), **clock.read_extra(loop)}
    for src in main, side, loop:
        settings = json.loads(src.BOOK.read_bytes())["cases"]
        for (name, p, j, k), (key, (i, t, h)) in zip(
            src.cases(), src.load(), strict=True
        ):
            assert key == name
            a, b, c = reference.setdefault(p, (i, t, h))
            assert a == i
            for field in b:
                np.testing.assert_array_equal(b[field], t[field])
            np.testing.assert_array_equal(c[:-1], h[:-1])
            if k == 1:
                prob = trace.probabilities((i, t, np.zeros_like(h)), j=j, origin=1)[
                    -1, 9
                ]
                lo, hi = thresholds[p, j]
                assert lo < prob < hi
                predictions[p, j] = prob
            assert (h[-1, 9] > 0) == (settings[name]["uniform"] < predictions[p, j])
    assert len(predictions) == 10
    assert predictions["side", 0] - predictions["far", 0] > 0.11
    assert predictions["loop", 0] - predictions["near", 0] > 0.10


def test_resolution():
    def band(t):
        c = cos(t * pi / 6)
        return (c - 1.3e-6, c + 1.3e-6)

    with ctx.workprec(128):
        # A reflected lift changes the sign. It cannot erase this shift.
        permitted = travel.lost(band(9), band(8.999), 2)
        assert any(a <= 0.001 <= b for a, b in permitted)
        assert not any(a <= 0 <= b for a, b in permitted)


def test_geometry_controls():
    for theta in (0.1, 1, pi):
        assert clock.geodesic(0.1, 0, theta) == pytest.approx(
            sqrt(1 - 0.02 * (1 - cos(theta)))
        )
        times = [clock.geodesic(0.1, k, theta) for k in (0, 1.5, 4)]
        assert times[0] < times[1] < times[2]
        assert times[0] < 1 < times[2]
    for k in (0, 1.5, 4):
        assert clock.geodesic(0.1, k, pi / 2) - clock.geodesic(0.1, k, pi) >= 0.01 / 3
    # Boundary examples of the proof, independent of the interval arithmetic.
    for a, d in ((sqrt(5) / 3, 0.6), (1 / 3, 0.4), (-1, 0.5)):
        tau = sum(clock.geodesic(0.1, 2.75, clock.acos(a), 1 + s * d) for s in (-1, 1))
        if a > 0:
            assert tau > 2 + 0.02 * 0.22084
        else:
            assert tau < 2 - 0.02 * 0.09231
