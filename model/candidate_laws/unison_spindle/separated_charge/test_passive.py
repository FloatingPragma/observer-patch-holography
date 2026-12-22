"""Test the envelope against direct voltage solves and moving phase extrema."""

import numpy as np
import pytest

from . import passive


@pytest.mark.parametrize("layers", (2, 3, 7, 10))
def test_networks(layers):
    rng = np.random.default_rng(layers)
    x = np.array(
        [0.012, 0.013, 0.013 + 1.0e-12, 0.024, 0.1, 0.7, 1.0, 2.0, 3.0, 5.0, 6.0]
    )
    coefficients = rng.normal(size=(144, len(x)))
    bounds = passive.envelope(coefficients, x)
    z = rng.normal(size=144) + 1j * rng.normal(size=144)
    lo, hi = passive.interval(z, bounds)
    for run in range(10):
        c = np.triu(rng.uniform(size=(layers, layers)), 1)
        if run < 2:
            c[:] = 0
        c[np.arange(layers - 1), np.arange(1, layers)] += 1
        c += c.T.copy()
        lap = np.diag(c.sum(axis=1)) - c
        w = rng.dirichlet(np.ones(layers)) if run else np.eye(layers)[0]
        retained = x * np.array(
            [w @ np.linalg.solve(lap + value * np.eye(layers), w) for value in x]
        )
        assert (np.diff(retained) >= -1e-12).all()
        assert (retained <= (x + 1) / (x + 2) + 1e-12).all()
        phase = coefficients @ ((1 - retained) / x)
        assert np.all(bounds[:, 0] <= phase + 1e-10)
        assert np.all(phase <= bounds[:, 1] + 1e-10)
        reading = (z * np.exp(1j * phase)).real
        assert np.all((lo - 1e-10 <= reading) & (reading <= hi + 1e-10))


def test_conservative_intervals():
    z = np.array([1.0, 1j, 1.0, 1.0, 0.0])
    bounds = np.array([[-0.1, 0.4], [0.0, np.pi], [1.0, 2.0], [3.0, 10.0], [-10, 10]])
    lo, hi = passive.interval(z, bounds)
    np.testing.assert_allclose(lo, [np.cos(0.4), -1, np.cos(2.0), -1, 0], atol=1e-14)
    np.testing.assert_allclose(hi, [1, 0, np.cos(1.0), 1, 0], atol=1e-14)
    with pytest.raises(ValueError):
        passive.interval(z, bounds[:, ::-1])
    c = np.full(len(z), 0.5)
    assert passive.score(c, z, c + lo, bounds, 0)["margin"] <= 0
    assert passive.score(c, z, c + hi, bounds, 0)["margin"] <= 0
    assert passive.score(c, z, c + z.real, bounds, 0)["native"] == 0
    assert passive.score(c, z, c, bounds * 0, 0)["unresolved"]


@pytest.mark.parametrize("conductance", [1.0e-6, 1.0e-3, 0.01, 0.5])
def test_weak_path_uniform_bound(conductance):
    x = np.array([0.01, 0.07, 1.0, 2.0, 6.0])
    for h in (2, 3, 7, 32):
        v = np.diff(np.eye(h), axis=0)
        lap = v.T @ v
        for mode in x:
            op = mode * np.eye(h) + conductance * lap
            voltage = np.linalg.solve(op, np.eye(h)[0])
            assert voltage[0] >= 1 / (mode + conductance) - 1.0e-11
            assert voltage[0] <= 1 / mode + 1.0e-11
            assert mode * voltage.sum() == pytest.approx(1.0)
