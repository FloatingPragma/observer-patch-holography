"""Independent continuum, nested support and saved-observation checks."""

import json
from math import asin, cos, pi, sin

import numpy as np
from scipy.integrate import quad

from . import aperture as a


def integral(r, j):
    # Direct angular integral of r^(2j) rather than the J recurrence.
    upper = asin(r)
    return quad(
        lambda x: (
            16 * (cos(x) - cos(upper)) * cos(x) * sin(x) ** (2 * j + 2) / (pi * r)
        ),
        0,
        upper,
        epsabs=1e-14,
    )[0]


def test_quadratics_and_area():
    q = np.column_stack([np.ones(len(a.NODES)), a.NODES])
    for r in [*a.RADII, 0.746, 0.790, 0.95, 0.9999, 1]:
        g = a.gates(r)[a.ORBIT]
        # 1, u_j and u_j u_k, including profiles with a displaced zero.
        m0, m1 = [integral(r, j) for j in range(2)]
        target = np.diag([m0] + [m1 / 3] * 3)
        obs = q.T @ np.diag(a.WEIGHTS * g) @ q
        np.testing.assert_allclose(obs, target, rtol=0, atol=2e-14)
        assert abs(m0 / 6 - m1 / 3 - a.area(r)) < 1e-14
    # Clipping one shell cannot recover even an arbitrary radial quartic.
    r = 3 / 4
    assert abs(integral(r, 2) - a.P @ (a.gates(r) * a.Z**2)) > 0.005
    assert abs(a.P @ (a.gates(r) * (a.Z / 3 - 1 / 6)) + a.panel.AREA) < 1e-14


def test_local_inclusion():
    a.certify()
    radii = np.unique(np.r_[np.linspace(0, 1, 2001), a.RADII, a.A])
    g = np.stack([a.gates(r) for r in radii])
    assert np.all(g[0] == 0) and np.all(g[-1] == 1)
    assert np.min(np.diff(g, axis=0)) >= -2e-14
    assert np.max(np.abs(g[radii[:, None] <= np.sqrt(a.Z)])) < 2e-14
    for r in radii:
        local = [a.local(i, s) for i, s in enumerate(a.raw(r))]
        np.testing.assert_allclose(local, a.gates(r), rtol=0, atol=1e-13)
    # Shift centre by .04 radians while growing by exactly the same angle.
    h = np.sqrt(1 - a.Z[a.ORBIT])

    def displaced(t):
        angle = 0.8 + t
        dot = cos(t) * h + sin(t) * a.NODES[:, 0]
        scores = np.maximum(0, dot - cos(angle)) / (h * sin(angle))
        return np.array([a.local(i, s) for i, s in zip(a.ORBIT, scores, strict=True)])

    assert np.all(displaced(0.04) >= displaced(0))
    assert np.max(displaced(0.04) - displaced(0)) > 0.05


def test_raw_limits():
    r = 0.75
    # 1st nonzero shell is forced. A thinning of the raw rule fails.
    assert a.P @ (a.raw(r) * a.Z) < integral(r, 1) / 7
    assert a.gates(r)[1] > 7 * a.raw(r)[1]
    assert integral(0.73, 1) > 0.02 and (a.gates(0.73) * a.Z).sum() == 0

    # The unmodified rule overestimates here and underestimates at a larger cut.
    def ratio(s):
        return a.P @ (a.raw(s) * (1 / 6 - a.Z / 3)) / a.area(s)

    assert ratio(r) > 1.21 and ratio(7 / 8) < 0.78


def test_replay():
    data = json.loads((a.HERE / "aperture.json").read_text())
    a.experiment.replay(a.run(), data)
    for name in ["ray", "mixture"]:
        rows = data[name]["held_observation_width_prediction"]
        for value, width, expected in rows:
            assert abs(value - expected) <= width
        for j in [1, 4]:
            value, width, expected = rows[j]
            assert abs(value - data["raw_over_desired"][j] * expected) > width
    assert 264 * np.exp(-26) < 2e-9
