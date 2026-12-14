"""Spectral prediction, direct count and phase-delay controls."""

import json
from math import asin, pi
import numpy as np
from scipy.linalg import schur

from . import pulse_clock as c
from ..row_26.history_check import compare

DATA = json.loads(c.OUT.read_bytes())


def test_replay():
    compare(c.read(), DATA, ("reference", "uniform", "matched"))


def test_terminal_in_native_chart():
    states, a, b, _ = c.preparations()
    # Finite matched counts using the complex native ray and direct sweep powers.
    ray = c.port.rays()[0]
    p = np.outer(ray, ray.conj())
    ports = [np.kron(p, np.eye(81)), np.kron(np.eye(81), p)]
    for n in (1, 2, 35, c.N):
        sweep = np.linalg.matrix_power(b @ a, n)
        for slot, sign in enumerate((1, -1)):
            prop = sweep @ np.kron(c.port.exposure(sign * c.port.ANG), np.eye(81))
            checks = [prop.conj().T @ q @ prop for q in ports]
            for name, rho in states.items():
                for j, effect in enumerate(checks):
                    value = np.sum(rho * effect.T)
                    assert abs(value - DATA["hits"][name][slot][j][n] / c.UNIT) < 6e-11


def test_receiver_prediction_operator():
    # Check every sweep gap in an independent basis of T, including dark lines.
    _, a, b, _ = c.preparations()
    mirror = np.arange(243).reshape((3,) * 5).T.ravel()
    w = a[mirror]
    assert np.max(abs(w @ w - b @ a)) < 1e-14
    left = np.diag(np.arange(243) // 81 == 0).astype(float)
    right = np.diag(np.arange(243) % 3 == 0).astype(float)
    assert np.max(abs(w.conj().T @ left @ w - right)) < 1e-14
    lines, signs, rows = c.decoder(a)
    assert np.max(abs(signs + np.exp(0.5j * lines))) < 1e-12
    assert np.max(np.sum(abs(rows), axis=1)) < 1.4
    t, v = schur(b @ a, output="complex")
    roots = t.diagonal()
    gaps = roots[:, None] * roots.conj()
    # Rounding here only groups coincident points for the polynomial check.
    points, inverse = np.unique(gaps.round(13), return_inverse=True)
    inverse = inverse.reshape(gaps.shape)
    for sign, row in zip(signs, rows, strict=True):
        e = (v.conj().T @ (right - sign * left) @ v).T
        response = np.polynomial.polynomial.polyval(points, row)[inverse]
        assert np.linalg.norm(e * response) < 1e-8


def product(z):
    return z[0] * z[1] * (z[2] * z[3]).conj()


def test_phase_and_held_offset():
    _, a, _, _ = c.preparations()
    lines, signs, rows = c.decoder(a)
    assert abs(lines[0] + lines[1] - lines[2] - lines[3]) < 1e-12
    ref = c.extract(DATA["hits"]["reference"], rows)[1]
    for name, h in DATA["hits"].items():
        local, remote, late = c.extract(h, rows)
        assert abs(local).min() > 0.000296
        assert abs(local[1:3]).min() > 0.000751
        assert abs(local.real).max() < 1e-10
        assert abs(remote - signs * local).max() < 1e-10
        assert abs(late - np.exp(1j * lines) * signs * local).max() < 1e-10
        pivot = product(remote / ref)
        assert abs(pivot / abs(pivot) - (1 if name == "reference" else -1)) < 1e-6
        for late_idx, channel in enumerate((remote, late)):
            phase = channel / (signs * local)
            assert (
                abs(np.angle(phase[1] / phase[2]) / (lines[1] - lines[2]) - late_idx)
                < 1e-6
            )
    # Unknown positive gains, common phase and an arbitrary fractional shift.
    changed = ref * np.array([0.3, 1.5, 4.0, 0.7]) * np.exp(1j * (0.2 - 12.3 * lines))
    assert abs(np.angle(product(changed / ref))) < 1e-11


def test_resolution():
    gain = max(DATA["row_bound"])
    assert gain < 1.4
    err = gain * (2.0001e-6 + 16 * c.N * 1e-11) + 1e-9
    assert err < 3.1e-6
    assert 8 * asin(3.1e-6 / 0.000295) < 0.085
    line_gap = DATA["frequency_per_sweep"][1] - DATA["frequency_per_sweep"][2]
    assert line_gap > 1.715
    assert 8 * asin(3.1e-6 / 0.00075) / line_gap < 0.020
    assert pi / line_gap > 1.83 - 1e-3
