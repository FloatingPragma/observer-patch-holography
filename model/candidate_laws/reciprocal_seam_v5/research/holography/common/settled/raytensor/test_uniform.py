"""Independent certificates, extreme hidden pilots and the local cap comparison."""

from fractions import Fraction as F

import numpy as np
import pytest
from scipy.spatial import ConvexHull

from . import uniform as g


def test_six_words_and_polar():
    assert g.certify() == F(167936, 160083)
    hull = ConvexHull(g.AXES / 256)
    assert abs(min(-hull.equations[:, -1]) - np.sqrt(160083 / 167936)) < 2e-14
    for seed in g.SEEDS:
        u = g.logical(seed)
        # 16 G has Gaussian integer entries. All contractions are dyadic here.
        assert np.array_equal(u, u.conj().T)
        assert np.array_equal(u @ u, np.eye(4))
        obs = u @ np.diag([1, 1, -1, -1]) @ u
        avg = (obs[::2, ::2] + obs[1::2, 1::2]) / 2
        assert np.array_equal(
            avg, np.einsum("a,aij->ij", g.vector(seed), g.PILOT_AXES) / 256
        )
        assert len(g.compile_word(seed)) > 0


def test_whole_ball():
    hull = ConvexHull(g.AXES / 256)
    nearest = hull.equations[np.argmax(hull.equations[:, -1]), :3]
    rng = np.random.default_rng(231)
    v = rng.normal(size=(128, 3))
    v /= np.linalg.norm(v, axis=1)[:, None]
    v = np.vstack([v, v * 0.42, np.zeros(3), nearest, -nearest])
    for d in np.vstack([np.eye(3), -np.eye(3), nearest]):
        for r in (0, 1e-6, 1 / 7, 0.75, 0.86):
            y = d * r
            gates = g.gate(y, v)
            expected = (
                3 * (1 + v @ y) ** 2 + (1 - y @ y) * (1 - (v * v).sum(axis=1))
            ) / 16
            np.testing.assert_allclose(gates, expected, atol=4e-15, rtol=0)
            assert min(gates) > 0 and max(gates) < 1
            ops = g.menu(y)
            assert min(w for w, _, _ in ops) >= 0
            assert abs(sum(w for w, _, _ in ops) - (1 - r * r / 4)) < 1e-14
    with pytest.raises(ValueError):
        g.menu(np.array([0.86001, 0, 0]))


def test_aperture_and_nested_ticket():
    x = np.array([0.5, 0.5, 0])
    r = 32 / 257
    assert g.ticket(x, x, r) == pytest.approx(1)
    assert g.ticket(-x, x, r) == 0
    with pytest.raises(ValueError):
        g.ticket(x, x, 1 / 8)
    with pytest.raises(ValueError):
        g.ticket(x, np.array([0.81, 0, 0]), r)
    z = np.array([0, 0, 1.0])
    moved = x * np.cos(0.03) + z * np.sin(0.03)
    for a in np.linspace(-0.15, 0.15, 100):
        y = x * np.cos(a) + z * np.sin(a)
        assert g.ticket(y, moved, 0.08) <= g.ticket(y, x, r)
    # Independently check the integrated activation on a complete quadratic basis.
    v, w, _ = g.panel.design()
    coeff = g.volume(x, r)
    for a in [np.eye(3)[k] for k in range(3)] + [
        np.array([1.0, 1.0, 0.0]),
        np.array([1.0, 0.0, 1.0]),
        np.array([0.0, 1.0, 1.0]),
    ]:
        p = (v @ a) ** 2
        value = coeff @ (w @ p - p)
        expected = (
            4
            / 35
            * np.sqrt((1 - r * r) * (1 - x @ x))
            * r**4
            * ((a @ a) / 6 - (x @ a) ** 2)
        )
        assert abs(value - expected) < 1e-16
    # A profile unrelated to y by reshuffled pilots produces the zero contrast.
    assert abs(w @ (w @ p - p)) < 1e-15


def test_registered():
    out = g.run()
    assert out["admission"] == "7/32" and out["max_visits"] == 518
    assert out["settings"] == 216
    assert out["centre_and_displaced"][0] > 6e-6
    assert out["centre_and_displaced"][1] < -5e-6
