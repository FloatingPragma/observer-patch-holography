"""Duration-frame calibration, collision polarization and an independent vacancy test."""

from itertools import product
import json

import numpy as np
import pytest

from . import action_frame as a


@pytest.fixture(scope="module")
def key():
    return a.r.v.find(a.r.md.GROUP)[0]


def test_receipt():
    assert json.loads(a.OUT.read_text()) == a.report()


def test_interfield_pilots(key):
    x, y = (a.r.md.meter(key, f) for f in (0, -1))
    first, second = (a.Q.T @ p @ a.Q for p in (x, y))
    d = a.distance(first, second)
    assert 0.02817 < d < 0.02818
    assert abs(a.distance(np.linalg.inv(first), np.linalg.inv(second)) - d) < 1.0e-11
    floor = a.lower_bound(first, second, a.EPS)
    assert 0.0255 < floor < d

    # The worst allowed sharp-mean errors still separate the two pilot ratios.
    def ratio(h, signs):
        i, j, k = h.diagonal().real + a.EPS * np.array(signs)
        return (i + j - k / 2) / (1.5 * k)

    trials = list(product((-1, 1), repeat=3))
    assert (
        min(ratio(x, z) for z in trials) / max(ratio(y, z) for z in trials)
        >= np.exp(2 * floor) - 1.0e-12
    )
    # A common change of basis/filter and independent scalar gains cancel.
    m = np.array([[2, 1j], [0.2j, 1.0]])
    assert (
        abs(a.distance(m @ first @ m.conj().T, 7 * m @ second @ m.conj().T) - d)
        < 1.0e-11
    )


@pytest.mark.parametrize("f", [0, -1])
def test_cyclic_calibration_and_polarization(key, f):
    _, actions, _, _ = a.r.projection(key, f)
    cost = a.Q.T @ actions @ a.Q
    for h, p in zip(actions, cost, strict=True):
        x, y, z = h.diagonal().real
        t = np.sqrt(3) * (x - y) * (1 + 1j) / 2
        np.testing.assert_allclose(
            [[x + y - z / 2, t], [t.conjugate(), 1.5 * z]], p, atol=1e-11, rtol=0
        )
    low, high = np.linalg.eigvalsh(cost).T
    assert min(low[:2]) > 0.09 and max(low[2:]) < -0.017 and min(high) > 0.037
    assert np.linalg.svd(a.design(cost), compute_uv=False).min() > 0.004
    p = a.Q.T @ a.r.md.meter(key, f) @ a.Q
    assert np.linalg.norm(p - cost.sum(axis=0)) < 1.0e-10
    assert np.linalg.eigvalsh(p)[0] > 0.074
    # A non-normalized, full-rank input. Use determinant polarization directly.
    k = np.array([[0.24, 0.12 + 0.07j], [0.12 - 0.07j, 0.47]])
    for h in (p, *cost[:2]):
        b = np.linalg.inv(h)
        d = a.distance(k, b)
        det = np.linalg.det
        inner = (det(k + b) - det(k) - det(b)) / 2
        assert abs(np.cosh(d) - inner / np.sqrt(det(k) * det(b))) < 1e-11
        assert abs(np.trace(h @ k) - 2 * np.sqrt(det(h) * det(k)) * np.cosh(d)) < 1e-11
    for excluded in (*cost[2:], np.diag([0, 1])):
        with pytest.raises(ValueError):
            a.distance(excluded, k)


@pytest.mark.parametrize("f", [0, -1])
def test_twins_and_missing_direction(key, f):
    _, actions, _, _ = a.r.projection(key, f)
    cost = a.Q.T @ actions @ a.Q
    plus, minus = a.twins()
    common = actions.trace(axis1=1, axis2=2) / 2
    for rho in (plus, minus, (plus + minus) / 2):
        np.testing.assert_allclose(
            a.readings(actions, rho), common, atol=1.0e-11, rtol=0
        )
    k, other = a.Q.T @ a.twins() @ a.Q
    assert abs(a.distance(k, other) - np.log(4)) < 1e-12
    expected = 1 / 3 + 0.6 / np.sqrt(24) * np.array([[1, -1], [-1, 1]])
    np.testing.assert_allclose(a.vacancy(key, f), expected, atol=1.0e-12, rtol=0)
    # Different input. Pin the sign and time ordering of the local meter.
    wave = np.array([1, -1 + 2j]) / np.sqrt(6)
    h = np.outer(wave, wave.conj())
    rho = a.Q @ h @ a.Q.T
    turn = (np.eye(3) + 1j * np.eye(3)[[1, 0, 2]]) / (1 + 1j)
    before = rho[0, 0].real
    after = (turn @ rho @ turn.conj().T)[0, 0].real
    raw = a.readings(actions, rho)
    assert np.linalg.norm(a.recover(cost, raw, before, after) - h) < 1.0e-10
    assert np.linalg.norm(a.recover(cost, raw, after, before) - h) > 0.1
