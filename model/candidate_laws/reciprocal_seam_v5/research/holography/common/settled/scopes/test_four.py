"""Check pointwise recovery and independent tangent construction in native directions."""

import json
from math import sqrt

import numpy as np

from . import four as f
from . import overlap as o


def test_ten_and_held():
    raw = f.run()
    saved = json.loads((o.HERE / "four.json").read_text())
    assert raw["manifest"] == saved["manifest"]
    for family in ("exchange", "fair"):
        for mode in ("ideal", "calibration_estimate"):
            for row, ref in zip(raw[family][mode], saved[family][mode], strict=True):
                for name in row:
                    np.testing.assert_allclose(
                        row[name], ref[name], rtol=1e-7, atol=1e-8
                    )
    for r in raw["exchange"]["ideal"]:
        y = r["depth"]
        want = np.diag([y - 1, 1 / (y * (1 - y)), 1, 1])
        np.testing.assert_allclose(f.matrix(r["metric"]), want, atol=1e-8)
        assert abs(r["held_normalized_error"]) < 1e-10
        assert r["symmetric_gain"] < r["twelve_tangents_gain"] < r["max_component_gain"]
    for r in raw["fair"]["ideal"]:
        assert abs(r["held_normalized_error"]) > 5e-4


def test_bearings_direct():
    for r in o.RIMS:
        x = r * r
        for y in o.DEPTHS:
            a, k = f.normal(x, 1 - x, y)
            u = np.array([0.0, 0.0, sqrt(y)])
            for theta, eps in ((0, 1), (np.pi / 2, 1), (5 * np.pi / 4, -1)):
                e = np.array([np.cos(theta), np.sin(theta), 0])
                w = (
                    e * sqrt(f.GAMMA**2 * x / y - 1)
                    + eps * f.GAMMA * sqrt((y - x) / y) * np.eye(3)[2]
                )
                np.testing.assert_allclose(w @ w, 32 / 49, atol=1e-14)
                g = np.eye(3) + np.outer(w, w) / (1 + f.GAMMA)
                n = np.linalg.solve(g, u) / r
                du = e * eps * k + np.cross(np.eye(3)[2], e) + np.eye(3)[2] / sqrt(y)
                dn = np.linalg.solve(g, du) / r
                assert abs(n @ dn) < 1e-12 and abs(n @ n - 1) < 1e-12
                s = r / sqrt(1 - x)
                dh = s * (w @ dn) / (1 - (s * (w @ n)) ** 2)
                assert abs(dh - eps * a) < 1e-11
                assert abs(x * (dn @ dn) - du @ du + 1 / (y - x)) < 1e-11
