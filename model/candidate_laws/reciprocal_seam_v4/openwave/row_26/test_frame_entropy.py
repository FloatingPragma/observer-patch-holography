"""Probe the response through independent launch variations and collision readings."""

import json
import numpy as np
import pytest

from . import frame_entropy as f


@pytest.fixture(scope="module")
def key():
    return f.r.v.find(f.r.md.GROUP)[0]


def test_receipt():
    assert f.report() == json.loads(f.OUT.read_bytes())


def test_odd_and_collision_spectrum():
    for k in f.r.ARMS.values():
        expected = np.linalg.eigvalsh(f.r.Q.T @ k @ f.r.Q)[::-1]
        obs = f.collision_spectrum(k)
        np.testing.assert_allclose(obs, [*expected, 1 - sum(expected)], atol=2e-12)
    with pytest.raises(ValueError):
        f.minimum(np.diag([1, 0]))


@pytest.mark.parametrize("field", [0, -1])
def test_all_directions_at_weighted_minimum(key, field):
    p = f.r.Q.T @ f.r.md.meter(key, field) @ f.r.Q
    k = f.minimum(p)
    _, slope, central = f.calibrated(p)

    def det(x):
        return np.linalg.det(x).real

    assert abs(np.trace(p @ k).real / np.sqrt(det(k)) - 2 * np.sqrt(det(p))) < 1e-12

    def entropy(x):
        rho = f.r.Q @ x @ f.r.Q.T + (1 - np.trace(x).real) * f.r.pure(f.r.S)
        y = f.collision_spectrum(rho)
        return -np.log(y) @ y

    for h in f.r.PAULI:
        t = 1e-5
        plus, minus = k + t * h, k - t * h
        derivative = (entropy(plus) - entropy(minus)) / (2 * t)
        assert (
            abs(derivative - slope * np.trace(p @ h).real - central * np.trace(h).real)
            < 2e-8
        )
        assert np.trace(p @ plus).real / np.sqrt(det(plus)) > 2 * np.sqrt(det(p))
    a, b = np.linalg.eigvalsh(p)
    u = np.linalg.eigh(p)[1]
    h = (u * np.array([1, -a / b])) @ u.conj().T
    assert abs(np.trace(p @ h)) < 1e-11
    assert (entropy(k + t * h) - entropy(k - t * h)) / (2 * t) < -0.75
    # Reversing the reference eigenvalues leaves its collision entropy unchanged.
    flip = np.eye(2) * f.WEIGHT - k
    assert abs(entropy(flip) - entropy(k)) < 1e-11
    h = p - np.eye(2) * np.trace(p) / 2
    assert (entropy(flip + t * h) - entropy(flip - t * h)) / (2 * t) < -0.45


def test_finite_gate():
    for case in json.loads(f.OUT.read_bytes())["field_settings"].values():
        a, b = case["price"]
        q = a / b
        assert 0.125 <= q <= 0.134 and b + 0.001 < 0.613
        r = np.array(case["reference"])
        for sign in (-1, 1):
            p = r + sign * 0.05 * np.array([1, -q, q - 1])
            assert (p - 0.001 >= [0.536, 0.066, 0.288]).all()
            assert (p + 0.001 <= [0.645, 0.087, 0.380]).all()
    assert 0.1 * 0.001 * 1.134 + 2 * 0.001 * 0.613 < 0.00134
    bound = np.log(0.380 / 0.536) + 0.125 * np.log(0.087 / 0.288)
    assert bound < -0.493 and 0.1 * bound + 0.002 * np.log(0.646 / 0.065) < -0.044


def test_references_and_held_controls(key):
    p, q = [f.r.Q.T @ f.r.md.meter(key, i) @ f.r.Q for i in (0, -1)]
    assert np.linalg.norm(p @ q - q @ p) > 1e-5
    for h in [p, q]:
        k = f.minimum(h)
        assert (
            min(np.linalg.norm(k - f.r.Q.T @ rho @ f.r.Q) for rho in f.r.ARMS.values())
            > 0.05
        )
        ref, beta, c = f.calibrated(h)
        assert 3.80 < beta < 4.02 and -0.88 < c < -0.87
        m = 1 / (1 + np.exp(-c) / 2)
        x, b, _ = f.calibrated(h, m)
        gibbs = np.exp(-b * np.append(np.linalg.eigvalsh(h), 0))
        np.testing.assert_allclose(gibbs / gibbs.sum(), x, atol=1e-11)
