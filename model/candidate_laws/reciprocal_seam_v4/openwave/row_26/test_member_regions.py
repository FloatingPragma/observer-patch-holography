"""Differentiate the five live exposures and independently count terminal words."""

from itertools import combinations

import numpy as np
import pytest
from scipy.linalg import expm
from scipy.special import entr

from . import member_regions as r


@pytest.fixture(scope="module")
def key():
    return r.v.find(r.md.GROUP)[0]


@pytest.mark.parametrize("f", [0, -1])
def test_held_contact_derivative(key, f):
    _, s, gates, _, state = r.md.second.apparatus(key, f)
    _, prices, _, _ = r.projection(key, f)
    u = gates[1] @ gates[0]
    phase, w = np.linalg.eig(u)
    assert np.min(abs(phase[:, None] - phase) + np.eye(len(phase))) > 0.0007
    assert np.linalg.norm(w.conj().T @ w - np.eye(len(w))) < 1.0e-9
    slopes = r.contacts(s, gates)

    def vary(j, t):
        z = np.eye(len(w))
        for layer in s.layers:
            h = s._generator(layer)
            # Suppress just this swap to recover its exchange part.
            exchange = h - s._generator([k for k in layer if k != j])
            electric = np.diag(np.asarray(s.fluxes)[:, j] ** 2 / 108)
            z = expm(-1j * (h + t * (electric + exchange))) @ z
        return z

    dt = 1.0e-5
    for j, p in enumerate(prices):
        deriv = 1j * u.conj().T @ (vary(j, dt) - vary(j, -dt)) / (4 * dt)
        assert np.linalg.norm(deriv - slopes[j]) < 1.0e-8
        projected = (w * np.diag(w.conj().T @ deriv @ w)) @ w.conj().T
        assert np.linalg.norm(u.conj().T @ projected @ u - projected) < 1.0e-9
        assert np.linalg.norm(r.md.contrast(projected, state) - p) < 1.0e-8
        assert np.diag(p).real @ [2, -1, -1] > 0.03
        for sign, index in ((-1, 0), (1, 1)):
            launch = np.array([1, sign * 1j, 0]) / np.sqrt(2)
            assert abs(launch.conj() @ p @ launch - p[index, index]) < 1.0e-10


@pytest.mark.parametrize("f", [0, -1])
def test_held_histograms_and_separation(key, f):
    _, s, gates, _, state = r.md.second.apparatus(key, f)
    _, prices, banks, _ = r.projection(key, f)
    u = gates[1] @ gates[0]
    _, w = np.linalg.eig(u)
    base = np.eye(3) / 3
    tilt = np.diag([2.0, -1.0, -1.0])
    active = u @ u @ state[:, 1:]
    lines = w.conj().T @ state[:, 1:]

    def distribution(age, rho):
        if age == "second":
            return np.diag(active @ rho @ active.conj().T).real
        # Forget age first. These weights use the separate simple eigenbasis.
        return abs(w) ** 2 @ np.diag(lines @ rho @ lines.conj().T).real

    for age in ("second", "averaged"):
        for charge in (True, False):
            words = np.asarray(s.words)
            if charge:
                words = (words == 5).astype(int)
            for cut in combinations(range(6), 3):
                labels = words[:, cut]
                code = labels @ [1, 6, 36]
                gradient = r.reader(labels, banks[age])

                def derivative(direction):
                    t = 1.0e-5
                    freq = [
                        np.bincount(
                            code, weights=distribution(age, base + a * direction)
                        )
                        for a in (t, -t)
                    ]
                    assert all(
                        abs(p.sum() - 1) < 1.0e-10 and p.min() >= -1.0e-14 for p in freq
                    )
                    return (entr(freq[0]).sum() - entr(freq[1]).sum()) / (2 * t)

                slope = derivative(tilt)
                assert abs(np.trace(gradient @ tilt) - slope) < 1.0e-8
                phased = np.array([1, 1j, 0]) / np.sqrt(2)
                change = np.outer(phased, phased.conj()) - np.diag([0.0, 1.0, 0.0])
                gap = derivative(change)
                assert abs(r.theta(gradient)[1] - gap) < 1.0e-8
                if age == "second":
                    if charge:
                        assert slope < 0
                    assert abs(gap) > 1.0e-8
                else:
                    assert abs(gap) < 1.0e-8
                    delta = r.separator(prices, gradient)
                    assert abs(np.trace(delta)) < 1.0e-12
                    for arm in (base - delta / 6, base + delta / 6):
                        assert np.linalg.eigvalsh(arm).min() > 0
                    assert min(np.trace(p @ delta).real for p in prices) > 5.0e-5
                    assert derivative(delta) < -0.001
