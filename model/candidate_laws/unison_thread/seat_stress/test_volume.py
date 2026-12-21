"""Rebuild receiver 110, then check slopes using the other (loop) instrument."""

from fractions import Fraction
import json

import numpy as np
import pytest
from scipy.optimize import brentq

from . import volume, volume_run
from .settle import HERE

pytestmark = pytest.mark.usefixtures("archive_arithmetic")


def test_weighted_surface_and_all_seals():
    rows, receipts = zip(*volume_run.read(replay=True))
    saved = json.loads((HERE / "volume.json").read_bytes())
    actual = volume.evaluate(rows, receipts)
    assert len(receipts) == 104
    assert all(v["receiver"] == 110 for v in receipts)
    assert saved["receiver110"] == actual["receiver110"]
    assert [(v["edge"], v["d"]) for v in actual["rows"] if v["chosen"]] == [
        (408, -0.25),
        (436, 0.25),
    ]
    assert actual["rows"] == saved["rows"]
    assert actual["result"]["exact"] == saved["result"]["exact"]
    assert actual["result"]["resolved"] and actual["matched_error"] < 1e-10
    assert Fraction(saved["result"]["exact"]) < 0

    # Independent increments from the incident loop reports and local words.
    chosen = rows[:8] + rows[16:24] + rows[56:64]
    impulses = []
    gains = []
    for p in chosen:
        q = p["rate"][3]
        b = (2 * q[:, 1] - 3 * q[:, 3]) / 5
        # Orientation and ring lengths from the L2 face containing home 110.
        impulses.append([b[30], -b[30] - b[151], b[151]])
        gains.append(p["gain4"][[173, 171, 470]] * [-1, -1, 1])
    # Include the third ring shared by seams 173 and 470, which is
    # common to the masks but may move across backgrounds.
    from ..reader import field

    layout = field.layout(json.loads(chosen[0]["header"].item()))
    for loc, idx, reverse in layout.rings:
        if 153 in loc:
            k = np.flatnonzero(loc == 153)[0]
            oriented = dict(zip(idx[k], np.where(reverse[k], -1, 1), strict=True))
            signs = np.array([oriented[173], 0, -oriented[470]]) * 6 / idx.shape[1]
            break
    ring = np.array([p["rate"][3, 153] for p in chosen])
    impulses = (
        np.array(impulses) + (2 * ring[:, 1:2] - 3 * ring[:, 3:4]) * signs / 5
    ) / 3
    points = impulses + gains
    # Check against the independent openings before using either covariance.
    observed = np.stack([p["opening5"][[173, 171, 470]] * [-1, -1, 1] for p in chosen])
    np.testing.assert_allclose(
        points - points[0], observed - observed[0], atol=1e-10, rtol=0
    )

    def logs(t):
        f, x, y = t
        w = np.kron([1 - x - y, x, y], np.array([f, 1 - f, 1 - f, f] * 2) / 4)

        def measure(data, n):
            v = np.cov(data.T, aweights=w, ddof=0)
            return np.log(np.linalg.eigvalsh(v)[-n:]).sum() / 2

        return np.array([measure(points, 3), measure(impulses, 2)])

    t = np.array([0.5, 1 / 3, 1 / 3])
    step = 0.0002
    grad = np.stack(
        [
            (8 * (logs(t + s) - logs(t - s)) - (logs(t + 2 * s) - logs(t - 2 * s)))
            / (12 * step)
            for s in step * np.eye(3)
        ],
        axis=1,
    )
    result = saved["result"]
    np.testing.assert_allclose(
        grad, [result["dlogV"], result["dlogA"]], atol=1e-9, rtol=0
    )
    np.testing.assert_allclose(
        np.linalg.det(grad[:, 1:]), result["determinant"], rtol=2e-5, atol=0
    )
    for key in ("fixed_entropy", "fixed_area"):
        movement = result[key]
        np.testing.assert_allclose(
            grad @ movement["direction"],
            [movement["dlogV"], movement["dlogA"]],
            atol=2e-9,
            rtol=0,
        )
    # Finite illustration with unchanged f and one tenth less mass on 408.
    v, a = logs(t)

    def at(y):
        return logs([0.5, 1 / 3 - 0.1, y])

    y = brentq(lambda val: at(val)[0] - v, 0.2, 0.5)
    assert abs(at(y)[0] - v) < 1e-12 and at(y)[1] - a > 1e-8
