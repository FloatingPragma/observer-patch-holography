"""Checks using joint displaced counts, controls and an outward variance bound."""

import json
from math import log, pi

import numpy as np
from flint import arb, ctx
from scipy.special import eval_laguerre

from . import area_covariance as c
from . import ball_survey


def thermal_counts(mean, shift2, cap):
    # Displaced thermal number distribution, including the entire unresolved tail.
    k = np.arange(cap)
    p = (
        np.exp(-shift2 / (1 + mean))
        * (mean / (1 + mean)) ** k
        * eval_laguerre(k, -shift2 / (mean * (1 + mean)))
        / (1 + mean)
    )
    return np.r_[p, 1 - p.sum()]


def test_right_derivative_with_common_hidden_axis_and_overflow():
    means, masses, caps = (0.56, 1.7), (0.9, 1.1), (3, 5)

    def axis(t):
        return np.kron(
            *(
                thermal_counts(n, t * m, k)
                for n, m, k in zip(means, masses, caps, strict=True)
            )
        )

    blank = axis(0)

    def launch(t):
        p = axis(t)
        return (np.kron(p, blank) + np.kron(blank, p) + np.kron(blank, blank)) / 3

    step = 1e-5
    p = launch(0)
    slope = (-3 * p + 4 * launch(step) - launch(2 * step)) / (2 * step)
    u, v = [
        m * c.local_score(np.arange(k + 1), n, k) / 3
        for n, m, k in zip(means, masses, caps, strict=True)
    ]
    one = np.add.outer(u, v).ravel()
    score = np.add.outer(one, one).ravel()
    assert abs(p @ score) < 1e-14
    assert np.max(abs(slope - p * score)) < 1e-10
    predicted = sum(
        2 * c.modes.entropy_weight(n, k) * m / 3
        for n, m, k in zip(means, masses, caps, strict=True)
    )
    assert abs(-slope @ np.log(p) - predicted) < 1e-8


def test_covariance_predicts_survey_for_fixed_kernel_and_exposes_leakage():
    n, cap = 1.5, 3
    levels = np.arange(cap + 1)
    score = c.local_score(levels, n, cap)
    p = thermal_counts(n, 0, cap)
    y = np.array([[6, 3, 4, 7], [4, 2, 4, 5], [2, 4, 5, 6], [1, 2, 5, 8]], dtype=float)
    y /= p @ y
    z = ball_survey.shape(*y.T)
    assert abs(p @ z) < 1e-14
    eps = 1e-5

    def read(t):
        return thermal_counts(n, t, cap) @ y

    direct = ball_survey.shape(
        *((-3 * read(0) + 4 * read(eps) - read(2 * eps)) / (2 * eps))
    )
    assert abs(direct) > 0.01
    assert abs(direct - p @ (score * z)) < 1e-9
    # Knowing overflow occurred does not fix an additional resolved reading.
    q = n / (1 + n)
    exact = (cap + 1) * q**cap / (1 + n) ** 2
    from_word = p[-1] * score[-1] * q
    assert abs(exact - from_word - q**cap / (1 + n) ** 2) < 1e-14
    assert exact > from_word


def test_upper_bound_without_spectral_quadrature():
    # Bound each h² integral using positive factors, no monotonicity of h needed.
    with ctx.workprec(96):
        p = arb.pi()
        upper = arb(0)
        steps = 128
        for a, b, _ in c.modes.edges():
            a, b = arb(a), arb(b)
            dx = (b - a) / steps
            mass = arb(0)
            for j in range(steps):
                x = a + j * dx
                y = x + dx
                mass += dx * (2 * p**2 / 3) * y * (1 + y**2) / (p * x).sinh() ** 2
            upper += mass * ((b * b - a * a) / 2 + (b**4 - a**4) / 4) * 8 * p**2 / 9
        assert upper < arb(".1115")
        lower = (4 * p**2 / 15) * arb(".9923")
        variance = arb(5).log() ** 2 * (arb(5) / 36 + arb(10) / 121)
        assert (upper * variance).sqrt() < arb(".097") * lower
        assert 106 * upper * variance < lower**2


def test_resolution_guard_and_receipt():
    variance, _ = c.guard()
    assert abs(variance - log(5) ** 2 * (5 / 36 + 10 / 121)) < 1e-14
    assert json.loads(c.OUT.read_text()) == c.receipt()
    s, i = c.coefficients(order=22)
    assert abs(s - c.modes.detector(0)["finite"] / 2) < 1e-13
    assert abs(s / (4 * pi**2 / 15) - 0.9966004773) < 1e-9
    assert 0.11024 < i < 0.11026
    for split in (2, 4, 8, 16):
        new_s, new_i = c.coefficients(split)
        assert s < new_s < 4 * pi**2 / 15
        assert 0.499 < new_i / i < 0.504
        s, i = new_s, new_i
