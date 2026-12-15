"""Fock-space, frequency integral and arbitrary-filter checks of the coherent score."""

import json
from math import pi

from flint import arb
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.linalg import expm

from . import quantum_guard as q


def two_modes(dim, phase=0):
    # One axis, selected with probability 1/3, two independent thermal modes.
    n = np.array([0.12, 0.30])
    m = np.array([0.5, 0.34])
    ratio = n / (1 + n)
    p = np.kron(*(x ** np.arange(dim) for x in ratio))
    p /= p.sum()
    rho = np.diag(p)
    b = np.diag(np.sqrt(np.arange(1, dim)), 1)
    a = np.sqrt(m[0]) * np.kron(b, np.eye(dim)) + np.exp(1j * phase) * np.sqrt(
        m[1]
    ) * np.kron(np.eye(dim), b)
    k = a.conj().T - a
    dot = (k @ k @ rho - 2 * k @ rho @ k + rho @ k @ k) / 6
    # Invert the symmetrized product with the actual diagonal density.
    sld = 2 * dot / (p[:, None] + p[None, :])
    info = 3 * np.sum(p[:, None] * abs(sld) ** 2)
    return n, m, rho, k, dot, info


def test_two_thermal_oscillators():
    n, m, rho, k, dot, info = two_modes(18)
    predicted = sum(q.information(m, n))
    assert abs(info - predicted) < 3e-9
    assert abs(two_modes(10)[-1] - predicted) > 1e-6
    assert abs(two_modes(18, 0.71)[-1] - info) < 1e-10
    # Apply the two actual displacement unitaries and average over the
    # four other signed axes which have unchanged reductions here.
    t = 1e-5
    u = expm(k * np.sqrt(t))
    changed = (u @ rho @ u.conj().T + u.conj().T @ rho @ u - 2 * rho) / 6
    assert np.linalg.norm(changed / t - dot) < 2e-6
    # The two coherent questions have opposite contrasts after subtracting
    # their shared diagonal contribution. A number measurement misses this.
    mirror = np.diag(np.tile((-1.0) ** np.arange(18), 18))
    flipped = mirror @ dot @ mirror
    np.testing.assert_array_equal(np.diag(flipped), np.diag(dot))
    plus = np.zeros(18 * 18)
    plus[[0, 19]] = 1 / np.sqrt(2)
    delta = plus @ (dot - flipped) @ plus
    expected = 2 * np.sqrt(m.prod()) / (3 * (1 + n).prod() ** 2)
    assert abs(delta - expected) < 2e-11


def test_frequency_integral():
    # Integrate directly over both positive frequencies without convolution.
    a, b = leggauss(160)
    x = (1 + a) * 4
    m = 4 * b * q.a.modes.h2(x)
    n = 1 / np.expm1(2 * pi * x)
    value = sum(q.information(m, n))
    assert abs(value - q.SUPREMUM) < 2e-10
    assert value <= q.SUPREMUM + 1e-12


def test_overlapping_complex_frequencies():
    # Compression can use overlapping complex filters. Diagonalize
    # the compressed temperature matrix before using the two sums.
    rng = np.random.default_rng(552)
    n = np.array([0.03, 0.15, 0.22, 0.3, 0.7, 1.2])
    h = rng.normal(size=6) + 1j * rng.normal(size=6)
    matrix = rng.normal(size=(6, 6)) + 1j * rng.normal(size=(6, 6))
    u = np.linalg.qr(matrix)[0]
    full = q.information(abs(h) ** 2, n)
    for k in range(1, 7):
        v = u[:, :k]
        s, e = np.linalg.eigh(v.conj().T @ (n[:, None] * v))
        m = abs(e.conj().T @ v.conj().T @ h) ** 2
        limited = q.information(m, s)
        if k < 6:
            assert np.all(np.array(limited) < full)
        else:
            np.testing.assert_allclose(limited, full, atol=1e-10, rtol=0)


def test_receipt_and_analytic_guard():
    data = json.loads(q.OUT.read_bytes())
    assert data == q.report()
    variance, _ = q.a.guard()
    assert max(r["total"] for r in data["mode_checks"]) < q.SUPREMUM
    # Re-evaluate the recorded guard multiplicities and closed-form
    # margin with directed enclosures, separately from quadrature.
    v = arb(5).log() ** 2 * (arb(430) / 132 - (arb(230) / 132) ** 2)
    assert abs(v - variance) < 1e-12
    target = 4 * arb.pi() ** 2 / 15
    sup = 35 * arb.pi() ** 4 / 768
    assert target / sup.sqrt() > arb(1249) / 1000
    assert (v * sup).sqrt() / target < arb(6065) / 10000
    assert target - (v * sup).sqrt() > arb(10358) / 10000
