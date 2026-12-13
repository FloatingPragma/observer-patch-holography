"""Discriminate through shorter stops, even for a complete sweep phase match."""

import json
from pathlib import Path

import numpy as np

from . import clock_alias as c

DATA = json.loads(Path(c.__file__).with_suffix(".json").read_bytes())


def test_prices():
    c.verify(c.read(), DATA)
    assert DATA["angle"] == 1.82 and DATA["unit"] == c.p.UNIT == 10**9
    c.p.verify(np.array(DATA["success"]), False, 112000)
    for arm, limits in [
        ("fourth", [980700, 85700, 866000, 783000]),
        ("control", [982400, 416000, 427000, 155000]),
    ]:
        for name, bound in zip(
            ("real", "visited", "adjacent", "clock"), limits, strict=True
        ):
            upper = name != "real" and (name == "visited") == (arm == "fourth")
            c.p.verify(np.array(DATA[arm][name]), upper, bound)
    late = DATA["late"]
    for k in ("real", "imag"):
        assert abs(late[k] - DATA["fourth"][k][5]) <= 2
    assert late["start"] == 556
    assert 32 * (sum(late["parts"]) / c.p.UNIT - 4e-6) > 2.8828
    assert 32 * (sum(DATA["separate"]) / c.p.UNIT + 2e-6) < 2.841


def test_compatible_returns():
    # Interior in both quadratures, with one part per million errors.
    def points(key):
        return np.array([DATA[key][k][:6] for k in ("real", "imag")]).T / c.p.UNIT

    triangle = points("fourth")[[0, 1, 5]]
    rival = points("control")[3]
    weights = np.linalg.solve(np.vstack([triangle.T, np.ones(3)]), np.r_[rival, 1])
    np.testing.assert_allclose(
        weights, [0.44583016, 0.14526089, 0.40890895], atol=1e-6, rtol=0
    )
    # Each component of each difference is <=1 and changes by at most 2e-6.
    # Same strict orientation for all three edges survives the determinant error.
    x, y = (triangle - rival).T
    det = x * np.roll(y, -1) - y * np.roll(x, -1)
    assert np.min(abs(det)) > 8.01e-6 and np.all(np.sign(det) == np.sign(det[0]))
