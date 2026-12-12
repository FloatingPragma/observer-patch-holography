"""Independent pulse, support, thermal first law and paired-slope checks."""

from math import comb, pi, sqrt

import numpy as np
from scipy.integrate import quad
from scipy.linalg import expm
from scipy.special import xlogy

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.source.diamond.line import (
    pulse,
)


def test_electric_and_magnetic_read_the_same_signed_work():
    for m in (3, 4):
        energy, moment = pulse.exact(m)
        last = np.inf
        for n in (16, 36, 64, 100):
            row = pulse.chart(m, n)
            assert abs(row["magnetic"] - row["work"]) < 1e-12
            assert 0 < energy - row["work"] < last
            last = energy - row["work"]
        assert last < 0.001
        assert abs(row["line_moment"] - moment) < 0.00023
        assert abs(row["spatial_moment"] - moment) < 0.001


def test_even_pulse_support_and_dispersion():
    n = 9
    w, f = pulse.weights(3, n)
    side = len(w)
    i = np.rint(np.fft.fftfreq(side) * side).astype(int)
    x, y = np.meshgrid(i, i, indexing="ij")
    distances = [
        np.maximum.reduce([abs(x - a), abs(y), abs(x - a + y)]) for a in (0, 1)
    ]
    assert np.count_nonzero(w[np.minimum(*distances) >= n]) == 0
    u, v = 2 * pi * x / side, 2 * pi * y / side
    lam = 6 - 2 * (np.cos(u) + np.cos(v) + np.cos(u - v))
    angle = 2 * np.arcsin(np.sqrt(lam) / 6)
    smear = f[0] + sum(2 * f[k] * np.cos(k * angle) for k in range(1, n))
    wk = smear * (1 + np.exp(-1j * u)) / 2
    np.testing.assert_allclose(wk, np.fft.fft2(w), atol=2e-14)
    power = np.sqrt(lam / (1 - lam / 36)) / 36 * abs(wk) ** 2
    work = pulse.chart(3, n)["work"]
    assert abs(work - n * np.mean(np.sin(angle) * power)) < 1e-13
    # The uncorrected frequency gives a different finite work meter.
    assert abs(work - n * np.mean(angle * power)) > 0.01


def test_spatial_packet_projection_and_moments():
    c = pulse.C
    for m in (3, 4):
        beta = pi * comb(2 * m, m) / 4**m
        e, j = pulse.exact(m)
        for t in (0, 0.35, 0.72):

            def h(y):
                return max(1 - t * t - (y / c) ** 2, 0) ** (m - 0.5) / (c * c * beta)

            marginal = quad(
                h, -c, c, points=[-c * sqrt(1 - t * t), c * sqrt(1 - t * t)]
            )[0]
            np.testing.assert_allclose(c * marginal, (1 - t * t) ** m, rtol=2e-9)

        def density(r):
            derivative = (
                (2 * m - 1) * r * (1 - (r / c) ** 2) ** (m - 1.5) / (c**4 * beta)
            )
            return pi * r * c**2 * derivative**2 * sqrt(3) / 12

        np.testing.assert_allclose(quad(density, 0, c)[0], e, rtol=1e-12)
        np.testing.assert_allclose(
            quad(lambda r: (r / c) ** 2 * density(r), 0, c)[0], j, rtol=1e-12
        )


def test_thermal_entropy_derivative_in_a_truncated_oscillator():
    # Check the non-Gaussian mixture directly. The unitary displacement alone
    # must preserve entropy. A mode with a thermal blank has a finite slope.
    d, n, a = 38, 0.3, 0.25
    annihilate = np.diag(np.sqrt(np.arange(1, d)), 1)
    u = expm(a * (annihilate.T - annihilate))
    rho = np.diag((n / (1 + n)) ** np.arange(d) / (1 + n))
    plus, minus = u @ rho @ u.T, u.T @ rho @ u

    def entropy(r):
        values = np.maximum(0, np.linalg.eigvalsh(r))
        return -xlogy(values, values).sum()

    assert abs(entropy(plus) - entropy(rho)) < 1e-14

    def difference(p):
        return (entropy((1 - p) * rho + p * (plus + minus) / 2) - entropy(rho)) / p

    observed = 2 * difference(1e-4) - difference(2e-4)
    assert abs(observed - np.log1p(1 / n) * a**2) < 1e-9


def test_thermal_modes_and_paired_slope():
    for m in (3, 4):
        e, j = pulse.exact(m)
        values = {}
        for length in (3, 4, 5):
            target = pi * (length * e - j / length)
            row = pulse.bins(m, length)
            assert 0 < row["slopes"]["4"] < row["slopes"]["32"] < row["refined"]
            assert row["refined"] - row["slopes"]["32"] < 0.0011
            assert abs(row["refined"] - target) < 0.00016
            other = pulse.bins(m, length, cap=256, step=128, order=224)
            assert abs(other["refined"] - target) < 0.00001
            values[length] = other["refined"]
        for a, b in ((3, 4), (4, 5), (3, 5)):
            predicted = (b * values[b] - a * values[a]) / (b**2 - a**2)
            assert abs(predicted - pi * e) < 6e-6


def test_start_before_interval_two_signed_loops():
    n, steps = 4, 12
    w, _ = pulse.weights(3, n)
    w = np.pad(np.fft.fftshift(w), steps + 1)
    # Back up the desired midpoint data z=w, Phi=0. Write Phi as L a.
    z, a = w.copy(), np.zeros_like(w)
    for _ in range(steps):
        z -= pulse.lap(a) / 3
        a += z / 3
    first = -3 * a
    second = z - first - pulse.lap(a) / 3
    # Issue both writes before any receiver reports. Retain both halves
    # of the resulting free field history and test its odd time parity.
    flux = -pulse.lap(first) / 3
    stream = first + flux / 3 + second
    history = [flux]
    for _ in range(2 * steps):
        flux = flux - pulse.lap(stream) / 3
        stream += flux / 3
        history.append(flux)
        if len(history) == steps + 1:
            np.testing.assert_allclose(stream, w, atol=2e-14)
    np.testing.assert_allclose(history, -np.array(history[::-1]), atol=4e-14)


def test_center_time_changes_line_moment_with_fixed_work():
    for m in (3, 4):
        energy, _ = pulse.exact(m)
        s0 = pulse.bins(m, 4)["refined"]
        for tau in (0.25, -0.25):
            shifted = pulse.bins(m, 4, shift=tau)["refined"]
            assert abs((s0 - shifted) - pi * energy * tau**2 / 4) < 2e-6
