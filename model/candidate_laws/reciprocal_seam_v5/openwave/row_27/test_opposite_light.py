"""Compare counts and independent null intersections in a test geometry."""

import json
from itertools import pairwise
from math import atan, atanh, cos, sin, sqrt

import numpy as np
import pytest
from scipy.optimize import brentq

from . import opposite_light as op


def test_source_and_mismatched_gain():
    data = op.report()
    receipt = json.loads(op.OUT.read_bytes())
    assert data["pilot_radius"] == receipt["pilot_radius"] == 3 / 4
    for key in ("manifest", "equal_sha256", "multiplier_at_ideal_gain"):
        assert data[key] == receipt[key]
    np.testing.assert_allclose(
        data["central_trace"], receipt["central_trace"], atol=2e-11, rtol=0
    )
    f = np.array(data["central_trace"]).reshape(3, 2)
    pole = (f[:, 0] - f[:, 1]) * 4 / 15
    np.testing.assert_allclose(pole, [0.6, 0.8, 0], atol=2e-11, rtol=0)
    for name, expected in (
        ("active", pole),
        ("mixed", 0 * pole),
        ("correlated", pole * np.array([16, 64, 64]) / 7),
    ):
        values = data[name]
        mean, width = np.array(values["odd"]).T
        np.testing.assert_allclose(
            values["odd"], receipt[name]["odd"], atol=1e-13, rtol=0
        )
        assert np.all(abs(mean - expected) < width)
        if name == "mixed":
            assert receipt[name]["X_over_Y"] is values["X_over_Y"] is None
        else:
            np.testing.assert_allclose(
                values["X_over_Y"], receipt[name]["X_over_Y"], rtol=0, atol=1e-13
            )
    low, high = data["active"]["X_over_Y"]
    assert 0.7455 < low < 0.75 < high < 0.7542
    assert data["correlated"]["X_over_Y"][1] < 0.189


U = np.array([0.6, 0.8, 0.0])


def reflection(r, e, c, free, simultaneous):
    # P = 1+c w², w=t+u·x. Rays are straight in these conformal coordinates.
    a = e @ U
    if not simultaneous:
        l = 2 * r / (1 + sqrt(1 - 4 * c * (1 + a) ** 2 * r * r))
        assert l / (1 + c * l * l * (1 + a) ** 2) == pytest.approx(r)
    if free:
        # Central geodesic parametrized by w. dτ/dw=P^-2.
        def clock(w):
            k = sqrt(abs(c))
            return (
                w / (1 + c * w * w) + (atan(k * w) if c > 0 else atanh(k * w)) / k
            ) / 2

        def gap(w):
            t = clock(w)
            return w * t - l * ((1 - a) * w + (1 + a) * t)

        if simultaneous:
            # Match just the receipt event. Solve for the reflection point.
            w = 2 * r
            t = clock(w)
            l = w * t / ((1 - a) * w + (1 + a) * t)
        else:
            w = brentq(gap, r, 3 * r, xtol=1e-18)
        proper = clock(w)
        time = (w + proper) / 2
        x = (w - proper) * U / 2
        speed = ((1 + c * w**2) ** 2 - 1) / ((1 + c * w**2) ** 2 + 1)
    else:
        assert not simultaneous
        time = 2 * l
        x = np.zeros(3)
        k = sqrt(abs(c))
        proper = (atan(k * time) if c > 0 else atanh(k * time)) / k
        speed = 0.0
    n = (l * e - x) / (time - l)
    assert abs(n @ n - 1) < 1e-12
    # Aberrate incoming source direction, then spin the receiving device.
    gamma = 1 / sqrt(1 - speed**2)
    seen = (n + ((gamma - 1) * (n @ U) + gamma * speed) * U) / (
        gamma * (1 + speed * (n @ U))
    )
    ang = 0.3 + 0.3 * proper
    turn = np.array([[cos(ang), 0, sin(ang)], [0, 1, 0], [-sin(ang), 0, cos(ang)]])
    return 2 * proper + proper**2 / 2, turn @ seen


def read(r, c, free=True, simultaneous=False):
    dates, directions = zip(
        *(
            reflection(r, s * e, c, free, simultaneous)
            for e in np.eye(3)
            for s in [1, -1]
        ),
        strict=True,
    )
    t = np.array(dates).reshape(3, 2)
    sky = np.array(directions).reshape(3, 2, 3)
    axis = sky[:, 0] - sky[:, 1]
    axis /= np.linalg.norm(axis, axis=1)[:, None]
    bends = np.array(
        [
            (sky.sum(axis=(0, 1)) - pair.sum(axis=0)) @ x / 4
            for x, pair in zip(axis, sky, strict=True)
        ]
    )
    return np.array([(t[:, 0] - t[:, 1]) / t.mean(axis=1), bends]) / r**2


@pytest.mark.parametrize("c", [0.02, -0.02])
def test_geometry_control(c):
    # Exaggerated coefficient, independent of the pressure numbers.
    want = 4 * c * U / 3
    errors = []
    for r in (0.02, 0.01, 0.005, 0.0025):
        actual = read(r, c)
        errors.append(np.max(abs(actual - want)))
    assert all(y < 0.56 * x for x, y in pairwise(errors))
    assert errors[-1] < 0.00007
    zero, matched = read(0.0025, c, simultaneous=True)
    assert not zero.any()
    assert max(abs(matched - want)) < 1e-7
    assert abs(matched[0] / matched[1] - 0.75) < 1e-6
    # Holding the source at coordinate rest accelerates it.
    delays, bends = read(0.0025, c, False)
    assert max(abs(bends)) < 2e-5 and abs(delays[1]) > 0.06


def test_fixed_radius_can_miss_the_central_delay():
    # Start with the same simultaneous events. Change only the transverse
    # scale at the six reflections, away from the sender and all tilt cuts.
    r, c = 0.01, 0.02
    w = 2 * r
    proper = (w / (1 + c * w * w) + atan(sqrt(c) * w) / sqrt(c)) / 2
    events, scales = [], []
    for e in np.vstack([np.eye(3), -np.eye(3)]):
        a = e @ U
        l = w * proper / ((1 - a) * w + (1 + a) * proper)
        point = np.r_[l, l * e]
        assert all(np.linalg.norm(point - old) > r for old in events)
        assert np.linalg.norm(point[1:]) > 0.9 * r
        # Euclidean coordinate distances to the six spacelike planes.
        for direction in np.vstack([np.eye(3), -np.eye(3)]):
            assert abs(5 * l - 3 * direction @ point[1:]) / sqrt(34) > r / 4
        events.append(point)
        radius = l / (1 + c * l * l * (1 + a) ** 2)
        scales.append(r / radius)
        assert abs(scales[-1] * radius - r) < 1e-15
    assert 1e-7 < max(scales) - min(scales) < 1e-4
    # The conformal factors do not change these events' null paths or
    # the received sky and dates at the unaffected sender.
    delays, bends = read(r, c, simultaneous=True)
    assert not delays.any() and bends[0] > 0.015
