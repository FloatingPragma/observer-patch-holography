"""Analytic controls for INVERSION.md. No simulated evidence in these checks."""

import numpy as np

from . import read


def probabilities_and_energy(qutrit, qubit):
    p, k = [], []
    for block in (qutrit, qubit):
        p.append(1 - abs(np.exp(1j * block).mean(axis=1)) ** 2)
        centered = block - block.mean(axis=1, keepdims=True)
        k.append(0.9 * np.sum(centered**2, axis=1))
    return np.clip(np.stack(p, axis=1), 0, 1), np.stack(k, axis=1)


def test_extremizers():
    # The global minimum reaches unit miss on the three equally spaced phases.
    t = np.linspace(0, np.pi, 4097)[:, None]
    lower = 2 * t / 3 * [-1, 0, 1]
    upper = t * [0, 0, 1]
    qubit = t * [-0.5, 0.5]
    for pattern, inverse in [(lower, read.lower), (upper, read.upper)]:
        p, k = probabilities_and_energy(pattern, qubit)
        np.testing.assert_allclose(inverse(p), k, atol=1e-12, rtol=5e-8)
        correction = inverse(p) - p * [2.7, 1.8]
        assert np.min(np.diff(correction, axis=0)) > -2e-13
        assert np.min(correction) >= -1e-14


def test_general_blocks():
    rng = np.random.default_rng(410719)
    for width in (np.pi, 4 * np.pi / 3, 12 * np.pi):
        phases = rng.uniform(size=(24000, 5)) * width + rng.normal(size=(24000, 1))
        p, k = probabilities_and_energy(phases[:, :3], phases[:, 3:])
        assert np.all(read.lower(p) <= k + 2e-10)
        if width == np.pi:
            assert np.all(p[:, 0] <= 8 / 9)
            assert np.all(k <= read.upper(p) + 2e-10)


def test_ambiguity_and_guard():
    # Equal observed probabilities at distinct allowed kinetic energies.
    p = np.array([[0.6, 0.5]])
    assert read.lower(p)[0, 0] < read.upper(p)[0, 0]
    # Even a perfect one-cut return can hide winding.
    p, k = probabilities_and_energy(
        np.array([[-2, 0, 2]]) * np.pi, np.array([[-1, 1]]) * np.pi
    )
    np.testing.assert_array_equal(p, 0)
    assert np.all(k > read.upper(p))
    # The guard excludes that history if the opening and kick bound hold.
    np.testing.assert_allclose(read.GUARD, [1 - (19 / 45) ** 2, 1 - (2 / 15) ** 2])
    t = np.linspace(np.pi - 4 / 15, np.pi + 4 / 15, 1001)[:, None]
    p, _ = probabilities_and_energy(t * [-0.5, 0, 0.5], t * [-0.5, 0.5])
    assert np.all(p > read.GUARD)
