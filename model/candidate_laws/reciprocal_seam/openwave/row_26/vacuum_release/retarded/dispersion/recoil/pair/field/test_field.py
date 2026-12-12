"""Independent triangular transform, off-shell and real propagation checks."""

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.dispersion.recoil.pair.field import (
    aliases,
    flight,
)


def test_density_and_fourier_coefficients():
    d = aliases.moments(1024, 31)
    assert abs(d[1].imag + 1 / 324) < 2e-14

    # The triangular density is integrated independently over both Bloch angles.
    def torus(n):
        u = 2 * np.pi * (np.arange(n) + 0.5) / n
        m = 4 * np.sin(u / 2) ** 2
        lam = m[:, None] + m + 4 * np.sin((u[:, None] - u) / 2) ** 2
        omega = np.sqrt(lam * (1 - lam / 36))
        theta = 2 * np.arcsin(np.sqrt(lam) / 6)
        return np.array(
            [np.mean(np.exp(-1j * j * theta) / (108 * omega)) for j in (0, 1, 13, 30)]
        )

    a, b, c = [torus(n) for n in (192, 384, 768)]
    np.testing.assert_allclose(
        ((2 * c - b) * 8 - (2 * b - a)) / 7, d[[0, 1, 13, 30]], atol=1e-10, rtol=0
    )


def test_direct_c2_pilot_and_raw_arms():
    r, steps, n = 7, 24, 72
    angles = flight.transfers(np.array([r]), steps)
    U = flight.mesh.U
    edges = flight.star()

    def directed(e, shift):
        p, j, q, _ = e
        if j >= 3:
            p, j, q = p + U[j], j - 3, -q
        return (j, *(p + shift * U[0])), q

    E = np.zeros((9, 3, n, n))
    B = np.zeros((9, n, n))
    for i, u in enumerate(edges):
        ijk, q = directed(u, 0)
        E[i, *ijk] = q
    totals = np.zeros((9, 6))
    for t in range(1, steps + 1):
        for j, v in enumerate(edges[:6]):
            ijk, q = directed(v, r)
            totals[:, j] += q * E[:, *ijk] / 54
        np.testing.assert_allclose(angles[t, 0], totals, atol=1e-16, rtol=0)
        for i, offset in enumerate(U[:3]):
            B -= (E[:, i] - np.roll(E[:, i], offset, axis=(-2, -1))) / 3
        for i, offset in enumerate(U[:3]):
            E[:, i] += (B - np.roll(B, -offset, axis=(-2, -1))) / 3

    d = aliases.moments(256, steps + 1)
    expected = flight.velocity(angles, d)[-1, 0]
    late = 1j / 2
    early = late * np.exp(d[-1] - d[0] - 1j * steps / 162)
    v = np.zeros(2)
    for u in range(9):
        for j, e in enumerate(edges[:6]):
            contrast = early * np.exp(-1j * totals[u, j]) - early
            v += (2 * (late.conjugate() * contrast).real) * e[3] / 16
    np.testing.assert_allclose(v, expected, rtol=0, atol=1e-16)
    assert not flight.velocity(angles * 0, d).any()


def test_opening_and_leakage():
    d = aliases.moments(512, 770)
    for q in (1, 4):
        assert aliases.coef(d[:1], q, 1) == 0.25
        values = aliases.rate(d, q)
        assert values[6] > aliases.proven_minimum(q)
        assert values[7] > values[6]
        assert sum(aliases.rate(d, q, 2).values()) > 1000 * sum(values.values())
        frozen = np.full_like(d, d[0])
        for n in (100, 701):
            exact = (
                np.sin(n * aliases.DELTA[q] / 2) / (2 * np.sin(aliases.DELTA[q] / 2))
            ) ** 2
            np.testing.assert_allclose(
                aliases.coef(frozen[:n], q, 1), exact, atol=1e-10
            )


def test_axial_asymptote_and_hold():
    assert flight.coefficient(0)["moment"] == 27 / 4
    x = flight.transfers(np.array([39, 59]), 150)
    v = flight.velocity(x, aliases.moments(256, 151))
    for j, r in enumerate((39, 59)):
        n = round(r / flight.mesh.C)
        predicted = 3.7908467e-6 * np.cos(n / 162) / r ** (5 / 3)
        correction = flight.rounding_factor((flight.mesh.C * n - r) / r ** (1 / 3))
        assert abs(v[n, j, 0] / predicted / correction - 1) < 0.2
