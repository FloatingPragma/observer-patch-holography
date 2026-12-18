"""Check the occupation comparison against interacting finite Fock evolution."""

from itertools import combinations
from math import asin, sqrt

import numpy as np
import pytest
from scipy.linalg import expm
from scipy.sparse import csr_matrix

from ...reciprocal_seam_v6.geometry import build_wilson_dirac, load_sphere
from .__main__ import supplied
from .stationarity import bounds, certified_change


X = np.array([[0, 1], [1, 0]])
Y = np.array([[0, -1j], [1j, 0]])
Z = np.diag([1, -1])


def lift(matrix, words):
    """Second quantization at fixed number using signs of sorted orbitals."""
    rows = {word: i for i, word in enumerate(words)}
    result = np.zeros((len(words), len(words)), complex)
    for column, word in enumerate(words):
        for i, initial in enumerate(word):
            others = word[:i] + word[i+1:]
            for final in np.flatnonzero(matrix[:, initial]):
                if final not in others:
                    updated = tuple(sorted(others + (int(final),)))
                    sign = (-1)**(i + updated.index(final))
                    result[rows[updated], column] += sign * matrix[final, initial]
    return result


@pytest.mark.parametrize("strength,phase,mu", [(1., 0., 0.), (1., 1.24, 2.), (0., 2., 1.)])
def test_drifts_even_without_a_known_phase(strength, phase, mu):
    # Two homes, two spins and two parities. Evolve all 70 four-particle states.
    words = list(combinations(range(8), 4))
    mass = 0.6
    w = strength * np.kron(np.eye(2) - X, np.eye(2))
    d = w @ np.kron(np.eye(2), Z) + 0.7 * np.kron(Y, X)
    control = np.cos(phase) * X + np.sin(phase) * Y
    k = np.kron(Z, d)
    trial = k + mass * np.kron(control, np.eye(4))
    occupied = np.linalg.eigh(trial)[1][:, :4]
    state = np.array([np.linalg.det(occupied[list(word)]) for word in words])
    # At total number four the two deviations from half filling are opposite.
    load = np.diag([2 * (sum(i % 4 < 2 for i in word) - 2)**2 for word in words])
    h = lift(k, words) + mu * load

    def hand(axis, spin):
        projection = np.diag(np.arange(4) % 2 == spin)
        return lift(np.kron(axis, projection), words) / 2

    q = (hand(Y, 0) @ hand(X, 1) - hand(X, 0) @ hand(Y, 1)) / 2
    assert np.max(abs(load @ q - q @ load)) < 1e-14
    assert abs(state.conj() @ q @ state) < 1e-13
    derivative = 1j * (h @ q - q @ h)
    observed = (state.conj() @ derivative @ state).real
    eigen, basis = np.linalg.eigh(d)
    inverse = (basis / np.hypot(mass, eigen)) @ basis.conj().T
    predicted = mass**2 * np.trace(inverse) * np.trace(w @ inverse) / 8
    assert abs(predicted - observed) < 1e-12
    bound = bounds(csr_matrix(d), np.ones(2), mass, mu)
    assert np.linalg.norm(h @ derivative - derivative @ h, ord=2) <= bound.curvature
    if not strength:
        assert abs(observed) < 1e-12 and bound.gain == 0
        return
    assert observed >= bound.slope > 0
    for factor in (0.9, 1.0, 1.1):
        s = asin(2 * sqrt(17) * factor * bound.clock_target) / (2 * sqrt(17))
        evolved = expm(-1j * s * h) @ state
        assert (evolved.conj() @ q @ evolved).real >= bound.gain > 0
        held = expm(-1j * s * lift(trial, words)) @ state
        assert abs(held.conj() @ q @ held) < 1e-12

    # A parity rotation at each home leaves the load intact and lowers energy.
    weight = np.trace(w @ d @ d).real / np.trace(w)
    angle = -np.arctan(mass / sqrt(mass**2 + weight))
    axis = np.cos(phase) * Y - np.sin(phase) * X
    local = lift(np.kron(axis, np.kron(np.eye(2), Z)), words)
    other = expm(-0.5j * angle * local) @ state
    saving = (state.conj() @ h @ state - other.conj() @ h @ other).real
    assert saving / 2 >= bound.energy_drop_per_home - 1e-12 > 0


@pytest.mark.parametrize("level", [1, 2, 3])
def test_complete_sphere_certificate(level):
    g = load_sphere(level)
    d = build_wilson_dirac(g)
    m = supplied(level)
    result = bounds(d, g["cell_area"], m)
    assert result.slope > 0.009
    assert result.energy_drop_per_home > 0.0038
    assert result.gain > 1e-11
    assert result == bounds(d, g["cell_area"], -m)
    assert bounds(d, g["cell_area"], 0).slope == 0
    assert certified_change(result.slope, result.curvature, 0, result.clock_target) == 0
    with pytest.raises(ValueError, match="positivity"):
        bounds(-d, g["cell_area"], m)
    with pytest.raises(ValueError, match="spin conjugation"):
        bounds(d + csr_matrix(([1.], ([0], [0])), shape=d.shape), g["cell_area"], m)
