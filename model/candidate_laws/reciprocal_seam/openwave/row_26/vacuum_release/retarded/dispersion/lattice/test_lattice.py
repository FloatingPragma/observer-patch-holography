"""Independent direct Fourier, registered recurrence, line, and quantum tests."""

import numpy as np
from scipy.integrate import quad

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.dispersion.lattice import (
    lattice as m,
    floquet,
    moments,
)


def test_real_lags():
    # Two co-directed contacts at each end. Advance plain c2 before weighting.
    n, R = 32, 7
    directions = ((1, 0), (0, 1), (-1, 1))
    impulse = np.zeros((3, n, n))
    impulse[0, 0, :2] = np.sqrt(m.A) / 2
    E = impulse.copy()
    B = np.zeros((n, n))
    values = []
    for _ in range(250):
        values.append(np.sum(E * np.roll(impulse, R, axis=2)))
        B -= m.H * sum(
            row - np.roll(row, d, axis=(0, 1))
            for row, d in zip(E, directions, strict=True)
        )
        E += m.H * np.array(
            [B - np.roll(B, (-i, -j), axis=(0, 1)) for i, j in directions]
        )
    assert not any(values[: R - 1]) and any(values)
    for sign in [1, -1]:
        r = sign * np.exp(-0.18)
        expected = (1 - r) * np.polynomial.polynomial.polyval(r, values)
        got = m.kernel(n, R, (1 - r) ** 2 / r)[0, 0, 0, 0]
        np.testing.assert_allclose(got, expected, atol=3e-16, rtol=0)


def test_periodic_fourier():
    n, R = 128, 11
    pts, idx, q = m.sites(R)
    u = 2 * np.pi * np.arange(n) / n
    a, b = np.meshgrid(u, u, indexing="ij")
    H = 4 * sum(np.sin(x / 2) ** 2 for x in [a, b, a - b])
    for s in [0, 0.00017, 0.009, -4.07]:
        d = H + s / m.H**2
        reciprocal = np.divide(1, d, where=d != 0, out=np.zeros_like(d))
        data = np.fft.ifft2(reciprocal).real[tuple(pts.T)]
        expected = -np.einsum("abij,ati,buj->abtu", data[idx], q, q)
        np.testing.assert_allclose(m.kernel(n, R, s), expected, rtol=0, atol=2e-16)


def test_quantum_and_lines():
    gap, ops = floquet.bonds(0.1)
    np.testing.assert_allclose(gap[1:], [0.1 * m.X, 0.1 * m.lines.S])
    profile = m.footprint()[1][0, :, ::2]
    for x, y in zip(ops[:, 0, 1:].T / m.Q, profile, strict=True):
        np.testing.assert_allclose(np.outer(x, x), np.outer(y, y))
    assert all(abs(a["quantum"] - a["imaginary"]) > 1e-12 for a in floquet.read())


def test_quadratures():
    val = quad(
        lambda x: np.mean(m.continuum(x) ** 2), 0, 60, epsabs=1e-12, epsrel=1e-12
    )[0]
    np.testing.assert_allclose(val, 171 * np.pi**2 / 2048, rtol=1e-12)

    def ratios(n, order):
        return np.array([v["ratio"] for v in m.sample(n, 64, order)["readings"]])

    actual = ratios(2048, 20)
    np.testing.assert_allclose(actual, ratios(2048, 24), rtol=1e-8)
    np.testing.assert_allclose(actual, ratios(4096, 24), rtol=2e-5)
    assert np.all((actual > 1) & (actual < 1.003))


def test_moments():
    rho = m.lines.S / m.X
    for gaps, w, ratios in [
        (moments.GAPS, moments.W, [1]),
        (*moments.extended(), [1, rho, 1 / rho]),
    ]:
        assert abs(w.sum()) < 2e-14 and w @ gaps > 0
        for b in (1, 2):
            for r in ratios:
                assert abs(w @ (1 / (gaps + b * r))) < 2e-14
                assert abs(w @ (gaps / (gaps + b * r))) < 2e-14
    coarse = moments.check(4096, 16)["readings"][0]
    fine = moments.check(8192, 16, 32)["readings"][0]
    for a in [coarse, fine]:
        assert max(a["both"][:2]) < -10 and min(a["middle"][:2]) > 0.7
        assert min(a["wide_both"][:2]) > 0.48 and a["wide_both"][2] < -10
    np.testing.assert_allclose(
        coarse["wide_both"], fine["wide_both"], atol=2e-5, rtol=0
    )
