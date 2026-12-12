"""Replay the returns in seam variables, with no modal phase reconstruction."""

from itertools import combinations, product
import json
import math

import numpy as np
from scipy.linalg import sqrtm

from model.candidate_laws.reciprocal_seam.openwave.row_23.scale_response import (
    study as s,
)


def test_result():
    result = json.loads((s.HERE / "result.json").read_text())
    assert result == s.compute()
    assert len(result["held"]) == 14 and len(result["lines"]) == 26


def test_full_seam_propagation():
    # Use the chart recurrence one step per record. For each of the eight
    # words, carry its phase, electric increment and magnetic increment.
    c, a, idx, _ = s.calibrate()
    d = c / np.sqrt(np.array(a, dtype=float))
    H = d.T @ d
    null = np.sqrt(np.array(a, dtype=float))
    center = np.outer(null, null) / (null @ null)
    W = sqrtm(H - H @ H / 36 + center).real - center
    # Remove roundoff at the flux null vector before inverting.
    project = np.linalg.pinv(d) @ d
    W = project @ W @ project
    W_inv = np.linalg.pinv(W, rcond=1e-10)
    assert np.linalg.norm(W @ W - H + H @ H / 36) < 1e-10
    g, _ = s.geometry()
    duty = 3 * np.eye(len(c))[idx[:3]]
    words = np.array(list(product((0, 1), repeat=3)))
    unit = np.linalg.pinv(d)
    preload = np.zeros(len(c))
    preload[idx[:3]] = g[2]
    E = np.zeros((8, len(c)))
    p = np.zeros((8, len(a)))
    theta = np.zeros(8)
    signal = duty.copy()
    beacon = np.zeros((3, len(a)))
    r = json.loads((s.HERE / "result.json").read_text())

    def step(E, p, theta, J):
        theta = theta - np.sum(J * (J + 2 * preload + E), axis=1) / 108
        p = p - (E + J) @ d / 3
        E = E + p @ d.T / 3
        return E, p, theta

    def observe(E, p, theta):
        x = E @ unit.T
        pi = p - x @ H / 6
        # Direct pointer products. Two local flag maps after correction
        # coincide, so summing all eight flag words restores the kernel.
        radiative = (x @ W @ x.T + pi @ W_inv @ pi.T) / 72
        diagonal = np.diag(radiative)
        imag = (x @ pi.T - pi @ x.T) / 36
        sheet = (
            np.exp(
                2 * radiative
                - diagonal[:, None]
                - diagonal[None, :]
                + 1j * (theta[:, None] - theta[None, :] - imag)
            )
            / 8
        )
        assert np.min(np.linalg.eigvalsh(sheet)) > -1e-10
        out = []
        z = np.diag([1, -1])
        for k in range(3):
            rows = []
            for mask in product((np.eye(2), z), repeat=2):
                row = []
                for axis in (np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]])):
                    operators = list(mask)
                    operators.insert(k, axis)
                    op = np.kron(np.kron(*operators[:2]), operators[2])
                    row.append(np.trace(sheet @ op).real)
                rows.append(row)
            out.append(rows)
        return out

    for n in range(max(s.SETTINGS) + 1):
        if n in s.SETTINGS:
            signs = r["signed"][s.SETTINGS.index(n)]
            late = words * [0, 0, 1]
            comparable = observe(*step(E, p, theta, late @ duty))
            np.testing.assert_allclose(
                comparable, np.array(signs) / s.UNIT, atol=2e-10, rtol=0
            )
            angles, _ = s.extract(signs)
            np.testing.assert_allclose(
                angles[1:], signal[:2, idx[2]] / 18, atol=5e-12, rtol=0
            )
        E, p, theta = step(E, p, theta, words @ duty)
        beacon -= signal @ d / 3
        signal += beacon @ d.T / 3


def test_noise_and_uncertainty():
    geo, _ = s.geometry()
    for n in (6, 7, 383, 918):
        history = s.evolution(geo, n)
        clean = s.readings(history)
        noisy = s.readings(history, True)
        assert np.max(abs(np.array(clean) - noisy)) > s.UNIT / 10
        for current in (clean, noisy):
            phase, _ = s.extract(current)
            mag = np.linalg.norm(np.array(current) / s.UNIT, axis=(1, 2))
            for (i, j), theta in zip(combinations(range(3), 2), phase, strict=True):
                u, v = mag[i], mag[j]
                assert abs(math.sin(theta / 2)) * u * v <= math.sqrt(
                    (1 - u * u) * (1 - v * v)
                )
            np.testing.assert_allclose(phase, s.extract(clean)[0], atol=1e-11)
    # Artificially preserving contrast while keeping both phases violates
    # the common-field assumption, even allowing arbitrary coherent noise.
    raw = np.array(clean) / s.UNIT
    perfect = raw / np.linalg.norm(raw, axis=(1, 2))[:, None, None]
    phase, least = s.extract(perfect * s.UNIT)
    assert least > 0.999999 and max(abs(phase)) > 0.001
    assert min(1 / np.sqrt(1 + np.abs(np.sin(phase / 2)))) < least


def test_blind_mark():
    geo, _ = s.geometry()
    raw = np.array(s.readings(s.evolution(geo, 6)))
    raw[2] = 0
    angles, floor = s.extract(raw)
    assert floor == 0 and np.isnan(angles[1:]).all()
