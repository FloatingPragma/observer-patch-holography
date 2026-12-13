"""Controls and precision of a two-turn reconstruction."""

import json
from math import pi, sqrt

import numpy as np
import pytest

from . import read as r


def saved():
    return json.loads((r.HERE / "record.json").read_bytes())


def test_replay():
    assert r.result() == saved()


def optical(e, m, t):
    # Rodrigues formula evaluated from the signed tangent of the optical excess.
    cross = -t * np.cross(e, m) / (3 - t * (e @ m))
    x, y, z = cross
    skew = np.array([[0.0, -z, y], [z, 0.0, -x], [-y, x, 0.0]])
    return np.eye(3) + 2 * (skew + skew @ skew) / (1 + cross @ cross)


def test_off_shell_and_frame():
    # Different reference orientation. No common radius in this control.
    ns = np.array([r.area.ports.trial(i)[0] for i in range(12)])
    k = np.array([1.0, 2.0, 3.0]) / sqrt(14)
    b = np.arange(1, 13) / 13
    pairs = np.array(
        [[optical(u * k, n, t) for u in (1, -1)] for n, t in zip(ns, b, strict=True)]
    )
    y, G = r.reconstruct(pairs)
    np.testing.assert_allclose(G, ns @ ns.T, atol=2e-13, rtol=0)
    np.testing.assert_allclose(y, 2 * b / (1 + b * b), atol=2e-13, rtol=0)
    pairs[0, 0] = pairs[0, 0].T
    with pytest.raises(AssertionError):
        r.reconstruct(pairs)


def test_one_ambiguity_and_one_control():
    a = saved()
    n = r.area.ports.trial(1)[0]
    alt = n - (n @ r.X) * r.X
    alt /= np.linalg.norm(alt)
    positive, negative = np.array(a["signs"])[1]
    v = 3 * np.linalg.norm(r.tangent(positive))
    np.testing.assert_allclose(positive, optical(r.X, alt, v), rtol=0, atol=2e-12)
    assert np.linalg.norm(negative - optical(-r.X, alt, v)) > 0.02
    assert abs(2 * v / (1 + v * v) - 0.6) > 0.04


def test_same_physical_sector_and_precision():
    a = saved()
    angles = np.array(a["signs"])
    y, G = r.reconstruct(angles, 1e-12)
    np.testing.assert_allclose(y, 0.6, atol=1e-10, rtol=0)
    for f, omega in r.triples(G):
        # Proper and optical area fractions at the interior shell.
        x = y[f[0]]
        assert abs(x * x * omega / (4 * pi) - 9 / 500) < 1e-10
        assert abs(x * x * omega / (1 - x * x) - 9 * pi / 80) < 1e-10
    error = 1e-5
    dt = (2 * sqrt(3) + 3 * 0.13) * error / (3.9 - 3 * error)
    assert dt < 1.1 * error
    inv = dt / (0.05 * (0.05 - dt))
    assert inv < 0.0045
    assert 2 * (3 + 1 / 3) * inv / (9 - inv) < 0.0035
    assert 2 * sqrt(inv * inv + (2 * dt / 0.05) ** 2) < 0.01
    # Perturb every displayed correlation with both signs of the rounding error.
    rng = np.random.default_rng(202)
    for _ in range(8):
        h, C = r.reconstruct(
            angles + (error - 1e-12) * rng.choice([-1, 1], angles.shape), error
        )
        assert max(abs(h - 0.6)) < 0.0035 and np.max(abs(C - G)) < 0.01
        assert [f for f, _ in r.triples(C)] == a["faces"]
