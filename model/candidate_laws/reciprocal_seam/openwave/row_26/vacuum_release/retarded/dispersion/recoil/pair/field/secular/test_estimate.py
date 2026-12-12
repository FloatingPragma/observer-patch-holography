import math

import numpy as np
from scipy.integrate import quad

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.dispersion.recoil.pair.field.secular import (
    estimate as e,
)


def test_finite_record_and_alias_bounds():
    V = e.lines(64)
    discrete = e.filtered(2**18)
    for q, gap in e.aliases.DELTA.items():
        mu = q * q * 3 / 800
        p = mu**6 / math.prod(5.975 - j * 1.05 for j in range(6))
        lower = 2 / gap**3 * (1 - q * q * 0.012)
        error = 6 / (e.WIDTH * gap) ** 2 + (92 + (2 * e.WIDTH**3 + 1) * p) / lower
        assert error < 0.0031
        assert abs(discrete[q] / V[q]["susceptibility"] - 1) < error
    assert V[1]["spread"] - V[4]["spread"] > 0.0023
    w = 42e-6
    assert 8 * (w + w * w) < 0.00034


def test_angular_damping_and_same_unit():
    # Independent free oscillator advance and sampled sine average.
    for eigenvalue in [0.00015, 1, 6, 9]:
        angle = 2 * np.arcsin(np.sqrt(eigenvalue) / 6)
        x, y = 1.0, 0.0
        for n in range(13):
            assert abs(x - np.cos((n + 0.5) * angle) / np.cos(angle / 2)) < 1e-13
            y -= eigenvalue * x / 3
            x += y / 3
    u = np.linspace(0, 20, 201)
    assert np.min(1 - np.sinc(u / (2 * np.pi)) ** 2 - (1 - np.cos(u)) / 6) > -1e-14


def test_green_against_full_fourier_sum():
    n, r = 192, 9
    u, v = np.meshgrid(*([2 * np.pi * np.arange(n) / n] * 2), indexing="ij")
    lam = 6 - 2 * (np.cos(u) + np.cos(v) + np.cos(u - v))
    for s in [0.02, -4.01]:
        G = np.fft.ifft2(1 / (lam + 9 * s)).real
        K = e.kernels(r, s, 20)
        contacts = e.flight.star()
        for i, (a, j, *_a) in enumerate(contacts):
            for k, (b, m, *_b) in enumerate(contacts):
                h = b - a + [0, r]
                x, y = e.flight.mesh.U[[j, m]]
                value = (
                    G[tuple(h)]
                    - G[tuple(h - x)]
                    - G[tuple(h + y)]
                    + G[tuple(h - x + y)]
                )
                assert abs(K[i, k] - value / 54) < 2e-17


def test_two_contours_and_moments():
    # Independently sum the Abel-regularized time product for a pair of angles.
    for x, y in [(0.2, 0.7), (0.75, 1.02)]:

        def term(z):
            return np.sin(x) * np.sin(y) / ((z - np.cos(x)) * (z - np.cos(y)))

        integral = quad(lambda u: term(np.cosh(u)) - term(-np.cosh(u)), 0, 36)[0]
        assert abs(integral / np.pi - 1 / np.tan((x + y) / 2)) < 1e-12
    for q, c in [(1, 3), (4, 24)]:
        W = np.zeros((2, 2))
        for _, k, z, _ in e.flight.star():
            h = e.flight.mesh.U[k] @ e.flight.mesh.B
            if abs(z) == q:
                W += q * q * np.outer(h, h)
        np.testing.assert_allclose(W, c * np.eye(2), atol=1e-14)
    z = quad(
        lambda t: 9 / (1 + t * t) ** 5 - 6 / (1 + t * t) ** 4 + 2 / (1 + t * t) ** 3,
        -np.inf,
        np.inf,
    )[0]
    assert abs(z - 171 * np.pi / 128) < 1e-12


def test_two_return_comparisons_directly():
    # One shared field oscillator with two addressed two-word alternatives.
    # Test the complex ordering, including the sign of the retarded term.
    from scipy.linalg import expm

    N = 16
    theta, a, b = 0.35, -0.14, 0.23
    levels = (np.arange(N) * theta + np.array([0.0, 0.08, 0.13, 0.21])[:, None]).ravel()
    lower = np.diag(np.sqrt(np.arange(1, N)), 1)
    flip = np.array([[0, 0], [1, 0]])

    def meter(label, amp, first, wait):
        displacement = expm(amp * (lower.T - lower))
        forward = np.kron(label, displacement)
        swap = forward + forward.T

        def gate(n):
            return np.exp(1j * n * (levels[:, None] - levels[None, :])) * swap

        product = gate(first + wait) @ gate(first)
        return (product - product.conj().T) / (2j), product[0, 0]

    A, x = meter(np.kron(np.eye(2), flip), a, 0, 3)
    B, y = meter(np.kron(flip, np.eye(2)), b, 13, 5)
    ax = a * (1 - np.exp(3j * theta))
    by = b * (1 - np.exp(5j * theta)) * np.exp(13j * theta)
    cross = ax.conjugate() * by
    predicted = x.imag * y.imag * np.cosh(cross) + x.real * y.real * np.sinh(cross)
    assert abs((A @ B)[0, 0] - predicted) < 1e-14
    assert abs(predicted.imag) > 1e-5
