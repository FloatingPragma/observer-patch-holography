"""Independent information checks on the signed guides and a thermal oscillator."""

from itertools import product
import json
from math import pi, sqrt

import numpy as np
import pytest
from scipy.linalg import expm
from scipy.special import ndtr, xlogy

from . import conditional_sign as c


def information(plus, minus):
    mean = (plus + minus) / 2
    return ((xlogy(plus, plus) + xlogy(minus, minus)) / 2 - xlogy(mean, mean)).sum()


def test_hidden_sign_on_unequal_pairs():
    row = c.report()["cases"][0]
    b = row["finite"]["all_pairs_bound"] / 2
    weights = np.array([0.25, 0.125, 0.625])

    # Each pair uses the exact orthonormal basis blank, -i B blank / sqrt(b).
    def arm(s):
        return np.kron(np.kron([1, s[0]], [1, s[1]]), [1, s[2]])

    vacuum = arm(np.zeros(3))
    derivative = (arm(np.sqrt(weights)) - arm(-np.sqrt(weights))) / 2
    derivative[-1] = 0  # Remove the cubic term.
    settings = (vacuum + np.array([[1], [-1]]) * derivative) / sqrt(2)
    np.testing.assert_allclose(settings @ settings.T, np.eye(2), atol=2e-15)
    for t in (25, 0.5, 1e-5):
        p = t * b * weights
        plus, minus = (arm(s * np.sqrt(p)) / sqrt(np.prod(1 + p)) for s in (1, -1))
        assert plus @ minus == pytest.approx(np.prod((1 - p) / (1 + p)))
        assert information(plus**2, minus**2) == 0

        def distribution(state):
            rates = (settings @ state) ** 2
            return np.r_[rates, 1 - rates.sum()]

        observed = information(distribution(plus), distribution(minus))
        assert observed <= 1 - abs(plus @ minus) <= 2 * b * t
    assert observed / t == pytest.approx(2 * b, rel=1e-5)


def test_mixed_thermal_reference_and_phase_control():
    mean, alpha = 0.3, 0.4 + 0.3j
    y, bound = c.quantum_and_record([alpha], [mean])
    a = np.diag(np.sqrt(np.arange(1, 36)), 1)
    thermal = (mean / (mean + 1)) ** np.arange(len(a))
    rho = np.diag(thermal / thermal.sum())
    generator = alpha * a.T - alpha.conjugate() * a
    sld = 2 * (alpha * a.T + alpha.conjugate() * a) / (2 * mean + 1)
    np.testing.assert_allclose(
        generator @ rho - rho @ generator, (rho @ sld + sld @ rho) / 2, atol=1e-15
    )
    assert np.trace(rho @ sld @ sld).real == pytest.approx(2 * bound, abs=2e-14)

    def entropy(matrix):
        values = np.linalg.eigvalsh(matrix).clip(min=0)
        return -xlogy(values, values).sum()

    def slopes(t):
        u = expm(sqrt(t) * generator)
        plus, minus = u @ rho @ u.conj().T, u.conj().T @ rho @ u
        np.testing.assert_allclose(plus.diagonal(), minus.diagonal(), atol=1e-14)
        mixed = (plus + minus) / 2
        chi = entropy(mixed) - entropy(rho)
        p = ndtr(sqrt(2 * t * bound))
        bit = information(np.array([p, 1 - p]), np.array([1 - p, p]))
        return np.array([chi, bit]) / t

    np.testing.assert_allclose(
        2 * slopes(5e-5) - slopes(1e-4), [y, 2 * bound / pi], rtol=2e-8
    )
    assert 0 < bound < y


def test_commuting_score_for_one_actual_contact():
    # Six independent X signs in the blank. Use J = X(E) X(D) on one pair.
    x = np.array(list(product((-1, 1), repeat=6)))
    j = (x[:, 0] + x[:, 1]) * (x[:, 2] + x[:, 3] - x[:, 4] - x[:, 5]) / sqrt(8)
    z = j**2
    assert z.mean() == pytest.approx(1)
    assert z.var() == pytest.approx(4)
    for k in (1, 5, 256):
        t = 0.5
        # Expectation of average J^2 on k pairs is its one-pair expectation.
        a = sqrt(t / k)
        assert (z * abs(np.exp(-1j * a * j)) ** 2).mean() == pytest.approx(1)
        p = abs(1 - 1j * a * j) ** 2
        assert z @ p / p.sum() == pytest.approx(1 + 4 * t / (k + t))


def test_receipt_and_stress_against_independent_readings():
    stored = json.loads(c.OUT.read_text())
    for case, saved in zip(c.report()["cases"], stored["cases"], strict=True):
        width, guide = case["width"], case["finite"]
        assert guide == pytest.approx(saved["finite"], abs=2e-13)
        n = guide["sweeps_per_unit"]
        indices, weights = c.marks.shape(width, n)
        centred = np.convolve(weights, [0.5, 0, -0.5])
        k = int(np.argmax(abs(centred)))
        assert abs(k - len(indices) // 2 - 1) == guide["peak_distance_from_centre"]
        assert guide["tap_slope"] == pytest.approx(pi * centred[k] ** 2 / 4, abs=2e-14)
        r = case["field"]
        assert r == pytest.approx(saved["field"], rel=1e-11)
        assert r == pytest.approx(c.field(width, high=320, order=320), rel=2e-10)
        m, moment = c.pulse.energy(width)
        slope = pi * (stored["aperture"] * m - moment / stored["aperture"])
        assert r["thermal_entropy"] == pytest.approx(slope, rel=3e-12)
        assert 0 < r["thermal_quadrature"] < r["global_bound"] < 8 * slope / (3 * pi**2)
