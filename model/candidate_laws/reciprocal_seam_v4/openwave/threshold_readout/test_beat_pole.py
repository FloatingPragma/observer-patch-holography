"""Finite comparison at the two observed angles and controls for the pole test."""

import json
from pathlib import Path

import numpy as np

from . import beat_pole as t


def test_replay():
    d = json.loads(Path(t.__file__).with_suffix(".json").read_bytes())
    t.verify(t.read(), d)
    assert d["holders"][1:4] == [1557806144, 1557804672, 1557804864]
    for name, q, strength in [
        ("N", [0.609021, 0.410063], 0.08316077),
        ("P", [0.970816, 0.122028], 0.10240130),
    ]:
        x = d[name]
        assert x["gap"] > 4 * d["radius"] and x["min_factor"] > 75000
        assert x["response_norm"] > 167000 and x["inverse_norm"] < 18 * t.UNIT
        np.testing.assert_allclose(np.array(x["q"]) / t.UNIT, q, atol=2e-6, rtol=0)
        means = np.array(x["flux"]) / d["mean_unit"]
        assert abs(abs(t.beat.signal(means)) ** 2 / 4 - strength) < 1e-8
        assert abs(t.beat.signal(means)) / 2 - np.sqrt(2) * 1e-5 > np.sqrt(0.08)


def test_inverse_has_a_zero_at_a_visible_line():
    # Independent calculation on a diagonal real action plus a common port rotation.
    rng = np.random.default_rng(307)
    c, _ = np.linalg.qr(rng.standard_normal((8, 8)))
    a = np.arange(1, 9) / 4
    lam = np.exp(-1j * a)
    v, err, *_ = t.kernel(lam, c, 0)
    x0 = 1 / lam[0]

    # Each mode contributes 2 sin(a)/(1-2x cos(a)+x²).
    def inverse(x):
        return (c * ((1 - 2 * x * np.cos(a) + x**2) / (2 * np.sin(a)))) @ c.T

    np.testing.assert_allclose(v, inverse(x0), atol=1e-12, rtol=0)
    for e in np.exp(2j * np.pi * np.arange(19) / 19):
        assert np.max(abs(inverse(x0 + e * t.RADIUS) - v) - err) < 0


def test_visible_line_can_coexist_with_a_pole_in_another_inverse_entry():
    # Control response diag(1/q,q) has a pole AND a zero. Its bordered
    # inverse is singular on the other coordinate. This need not be a v4 law.
    a = 0.9
    x0 = np.exp(1j * a)
    for r in (1e-3, 1e-6):
        x = x0 * (1 - r)
        q = 1 - 2 * x * np.cos(a) + x * x
        y = np.diag([1 / q, q])
        assert abs(y[0, 0]) > 0.5 / r
        assert abs(np.linalg.inv(y)[1, 1]) > 0.5 / r
