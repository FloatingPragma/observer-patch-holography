"""Independent interval propagation and operational conservation tests."""

from itertools import combinations
import json
from pathlib import Path

from mpmath import iv
import numpy as np
import pytest
from scipy.linalg import expm

from ...runner import check
from . import cycle as c

SAVED = json.loads(Path(c.__file__).with_suffix(".json").read_bytes())


def test_replay():
    check(c.read(), SAVED)


def small_launches():
    for k in range(7):
        yield ((k, 1),)
    for i, j in combinations(range(7), 2):
        for z in (1, 1j):
            yield ((i, 1), (j, z))


def interval_bank(u, bank):
    # Unnormalized integer directions. Divide each probability by both
    # squared norms. Include all scalar phases relative to the central site.
    g = iv.pi / 4
    d = iv.mpf(u) / 27
    w = iv.sqrt(g * g + d * d)
    a = iv.cos(w) + 1j * d * iv.sin(w) / w
    b = 1j * g * iv.sin(w) / w
    inputs = list(small_launches())
    for j, x in enumerate(inputs):
        v = [iv.mpc(0) for _ in range(7)]
        for k, z in x:
            v[k] = iv.mpc(z.real, z.imag)
        for layer in (0, 1):
            idle = 6 if layer == 0 else 0
            v[idle] *= iv.exp(-2j * d * (idle - 3))
            for k in range(layer, 6, 2):
                phase = iv.exp(-1j * (g + (2 * k - 5) * d))
                s, t = v[k : k + 2]
                v[k] = phase * (a * s + b * t)
                v[k + 1] = phase * (b * s + (iv.cos(w) - 1j * d * iv.sin(w) / w) * t)
        for i, y in enumerate(inputs):
            z = sum(v[k] * (wgt.conjugate()) for k, wgt in y)
            p = (z.real**2 + z.imag**2) / (len(x) * len(y))
            assert abs(c.PREC * p - bank[i][j]) < 1


def test_directed_enclosures():
    precision = iv.dps
    try:
        iv.dps = 36
        for u, b in zip(c.OFFSETS, SAVED["banks"], strict=True):
            interval_bank(u, b)
    finally:
        iv.dps = precision
    c.certificate(SAVED["banks"])


def test_conservation_and_price_gauge():
    chart = c.f.wiring()
    for u in c.OFFSETS:
        a, b = c.total(u)
        step = c.sweep(chart, u)
        h = c.generator(step)
        np.testing.assert_allclose(h, step.conj().T @ h @ step, atol=1e-12, rtol=0)
        # No additive per-stock energy can be detected in the table.
        np.testing.assert_allclose(
            c.measurements(step), c.measurements(step * np.exp(0.313j)), atol=1, rtol=0
        )
        np.testing.assert_allclose(c.generator(expm(-1j * a)), a, atol=1e-12, rtol=0)
        assert abs(step[4, 0]) < 1e-13 and abs(expm(-1j * (a + b))[4, 0]) ** 2 > 1e-5
        # Reconstruct the relative price from 49 expectation values, then
        # predict the uniform-input reading on a separate terminal copy.
        q = c.frame()
        measurements = np.abs(q.conj() @ q.T) ** 2
        row = SAVED["trials"][c.OFFSETS.index(u)]
        coeff = np.linalg.solve(measurements, row["phase_means"])
        for t in (0, 1, 2, 5):
            y = np.linalg.matrix_power(step, t) @ (np.ones(7) / np.sqrt(7))
            assert abs(coeff @ (abs(q.conj() @ y) ** 2) - np.vdot(y, h @ y)) < 1e-12


def test_simultaneous_and_frozen_controls():
    banks = []
    for u in c.OFFSETS:
        a, b = c.total(u)
        v = expm(-1j * (a + b))
        np.testing.assert_allclose(v.conj().T @ (a + b) @ v, a + b, atol=1e-12, rtol=0)
        banks.append(c.measurements(v))
    for control in (banks, [c.measurements(np.eye(7))] * 4, SAVED["banks"][:3]):
        with pytest.raises(ValueError):
            c.certificate(control)


def test_high_bias_coefficient():
    # The leading expansion used in the all-integer argument, including
    # unmatched endpoint phases. Use the trigonometric two-word rotation.
    for u in (3000, 7000):
        slope = 2 * u / 27
        g = np.pi / 4
        z = np.exp(-1j * slope)
        w = np.hypot(g, slope / 2)
        one = np.array(
            [
                [np.cos(w) + 0.5j * slope * np.sin(w) / w, 1j * g * np.sin(w) / w],
                [1j * g * np.sin(w) / w, np.cos(w) - 0.5j * slope * np.sin(w) / w],
            ]
        )
        exact = np.eye(7, dtype=complex)
        for j in (0, 1):
            layer = np.diag(z ** np.arange(7))
            for k in range(j, 6, 2):
                layer[k : k + 2, k : k + 2] = (
                    np.exp(-1j * (g + (k + 0.5) * slope)) * one
                )
            exact = layer @ exact
        for k in range(6):
            # A-first bonds always land on a site paid in the second layer.
            # B-last bonds always start on a site paid in the first layer.
            predicted = g * np.exp(-2j * g) * z ** (2 * k + 1 - k % 2) * (1 - z) / slope
            assert abs(exact[k + 1, k] - predicted) < 2 / slope**2
