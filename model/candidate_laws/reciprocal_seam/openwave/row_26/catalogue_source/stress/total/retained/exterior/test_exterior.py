"""A direct Newton-potential control with adverse and rotated sources."""

from fractions import Fraction as Q
from math import sqrt
import json

import numpy as np
from . import read as r


def test_receipt():
    assert r.run() == json.loads((r.HERE / "readings.json").read_bytes())


def test_six_and_single():
    w = np.array(
        [
            float(Q(t["work"]))
            for t in json.loads((r.held.HERE / "readings.json").read_text())["profile"]
            if Q(t["work"])
        ]
    )
    w /= sum(w)
    diag = np.ones(3) / sqrt(3)
    axis = np.eye(3)[0]
    six = np.vstack((np.eye(3), -np.eye(3)))
    rng = np.random.default_rng(551)
    pts = rng.normal(size=(40, len(w), 3))
    pts /= np.linalg.norm(pts, axis=2)[:, :, None]
    pts[20:] *= rng.uniform(size=(20, len(w), 1))
    pts[0] = np.where(w[:, None] > 0, diag, axis)
    pts[1] = np.where(w[:, None] < 0, diag, axis)
    pts[2] = np.where(w[:, None] > 0, -axis, axis)
    pts[3] = -pts[2]

    def read(R):
        delta = R * six[None, None, :, :] - pts[:, :, None, :]
        distance = np.linalg.norm(delta, axis=3)
        inward = (delta * six).sum(axis=3) / distance**3
        return (
            (inward * w[None, :, None]).sum(axis=1),
            ((1 / distance) * w[None, :, None]).sum(axis=1),
        )

    for row in r.run()["results"]:
        R = row["radius"]
        release, potential = read(R)
        outer = read(2 * R)[1]
        average = release.mean(axis=1) * R**2
        clock = 2 * R * (potential - outer).mean(axis=1)
        for key, a in [
            ("six_release", average),
            ("one_release", release * R**2),
            ("six_clock_interval", clock),
        ]:
            low, high = np.array(row[key]) / 1e7
            assert a.min() >= low - 1e-13 and a.max() <= high + 1e-13
            if key != "six_clock_interval":
                assert a.min() - low < 1.01e-7 and high - a.max() < 1.01e-7
        if R == 2:
            assert release[2, 0] < 0 < average[2]
        # Central difference at fixed bearing compared to the direct response.
        step = R / 10**5
        fd = (read(R - step)[1] - read(R + step)[1]) / (2 * step)
        np.testing.assert_allclose(fd, release, rtol=1e-7, atol=1e-9)


def test_pressure_control():
    for s in [(1, 2, 3), (3, -3, 0), (2, -4, 5)]:
        mass = Q(25, 1224)
        timelike = (mass + sum(s)) / 2
        null = [mass + p for p in s]
        assert sum(null) / 2 - timelike == mass
        assert (2 * timelike == mass) == (sum(s) == 0)
        assert (sum(null[:2]) + null[0]) / 2 - timelike != mass
