"""Independent controls on the finite interval and area forecast."""

import json
import numpy as np
import pytest
from scipy.integrate import quad
from . import ten_rays as t


def test_hidden_phase():
    # The two-copy sign retains an imaginary contrast that single odd counts miss.
    p, q = (t.r.Q @ (np.eye(2) + sign * 0.6 * t.r.Y) @ t.r.Q.T / 2 for sign in (1, -1))
    assert np.max(abs(t.signs.single(p)[:3] - t.signs.single(q)[:3])) < 1e-13
    assert abs(t.separation(p, q) - 1.44) < 1e-12
    for x in t.r.ARMS.values():
        for y in t.r.ARMS.values():
            h = t.r.coordinates(t.r.Q.T @ (x - y) @ t.r.Q)
            assert abs(t.separation(x, y) - t.ap.square(h)) < 1e-12


def test_native_receipt():
    src = json.loads(t.OUT.read_bytes())
    data = t.report()
    assert data["manifest_sha256"] == src["manifest_sha256"]
    for f, p in data["fields"].items():
        saved = src["fields"][f]
        for key in (
            "readings",
            "metric_diagonal",
            "log_slope",
            "curvature",
            "conditional_area",
            "area_interval",
        ):
            np.testing.assert_allclose(p[key], saved[key], atol=2e-6, rtol=0)
        g, grad, d, e = t.invert(saved["readings"])
        assert e < 1e-7 and abs(d - p["curvature"]) < 1e-8
        np.testing.assert_allclose(
            g, np.diag(saved["metric_diagonal"]), rtol=0, atol=2e-6
        )
        assert abs(p["nonlinear_gain_mismatch"] - 3 / 101) < 1e-6
        assert np.linalg.det(g) < 0 and grad[0] > 0
    assert data["proper_area_record"] is None


def test_two_steps_two_centres_and_held_out_rays():
    for a in ([0.5, 0.02, 0.06, 0.03], [0.53, -0.03, 0.02, -0.01]):
        x = np.array(a)
        h = np.array([0.67, 0.2, 0.03, -0.17])
        for step in (0.05, 0.16):
            w = np.array(
                [
                    [
                        (x @ h) * ((x + j * step * u) @ h) / t.ap.square(u) / step**2
                        for j in (1, -1)
                    ]
                    for u in t.probes()
                ]
            )
            g, lapse, k, error = t.invert(w, step)
            assert error < 1e-12 and abs(k + t.ap.square(h)) < 1e-11
            np.testing.assert_allclose(g, t.ap.ETA / (h @ x) ** 2, atol=1e-11)
            np.testing.assert_allclose(lapse, h / (h @ x), atol=1e-12)
            w[-1, 0] *= 1.05
            assert t.invert(w, step)[3] > 0.01
    with pytest.raises(ValueError):
        t.invert(np.zeros((10, 2)))


def test_fixed_volume_and_domain():
    for cfg in json.loads(t.OUT.read_bytes())["fields"].values():
        k = cfg["curvature"]
        radius = np.sqrt(t.area(k) / (4 * np.pi))
        volume = quad(lambda u: 4 * np.pi * u * u / np.sqrt(1 - k * u * u), 0, radius)[
            0
        ]
        assert abs(volume - 4 * np.pi / 3) < 1e-11
        assert np.arcsin(np.sqrt(k) * radius) / np.sqrt(k) < 1.02
        assert 12 < t.area(k + 0.001) < t.area(k) < t.area(0)
    with pytest.raises(ValueError):
        t.area(-0.1)
    with pytest.raises(ValueError):
        t.prepare([0.5, 0.6, 0, 0])
