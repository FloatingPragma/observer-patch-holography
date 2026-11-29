"""Independent finite checks of the population and shared-record identities."""

from fractions import Fraction as Q
from itertools import product
from math import comb

import numpy as np

from . import measure as m
from . import shared_witness as w


def test_binomial_mark_moments():
    n, p = 7, 0.31
    alpha, beta, gamma = 38 / 1155, -1780 / 124509, 131792 / 622545
    prob = np.array([comb(n, j) * p**j * (1 - p) ** (n - j) for j in range(n + 1)])
    marks = np.array([0] + [alpha * 48 * n + gamma + beta * j for j in range(1, n + 1)])
    active, mean, variance = m.population(n, p, alpha, beta, gamma)
    assert np.isclose(active, 1 - prob[0], rtol=1e-14)
    assert np.isclose(mean, prob @ marks, rtol=1e-14)
    assert np.isclose(variance, prob @ (marks - mean) ** 2, rtol=1e-14)


def test_cube_window_by_independent_pair_positions():
    rng = np.random.default_rng(198131)
    delta = rng.uniform(-0.5, 0.5, (200000, 3)) - rng.uniform(-0.5, 0.5, (200000, 3))
    directions = rng.normal(size=(200000, 3))
    directions /= np.linalg.norm(directions, axis=1)[:, None]
    phase = (delta * directions).sum(axis=1)
    for q, value in zip(
        [0.1, 2, 8], m.angular_window(np.array([0.1, 2, 8]), 64), strict=True
    ):
        readings = np.cos(q * phase)
        assert abs(value - readings.mean()) < 5 * readings.std() / len(readings) ** 0.5
    assert abs(m.angular_window(np.array([0.0]), 16)[0] - 1) < 1e-14


def test_shared_query_covariance_by_complete_flag_enumeration():
    f = Q(3, 11)
    for offset in [(0, 1), (1, 1), (2, 0), (3, 0)]:
        first = set(w.NEIGHBORS)
        second = {(x + offset[0], y + offset[1]) for x, y in w.NEIGHBORS}
        sites = sorted(first | second)
        expectation = Q(0)
        for word in product([0, 1], repeat=len(sites)):
            record = dict(zip(sites, word, strict=True))
            prob = f ** sum(word) * (1 - f) ** (len(word) - sum(word))
            a = sum(record[x] for x in first) / Q(4)
            b = sum(record[x] for x in second) / Q(4)
            expectation += prob * a * b
        assert expectation - f * f == w.pair_covariance(f, offset)


def test_structure_factor_matches_full_covariance_sum():
    f = Q(3, 11)
    variance = f * (1 - f)
    for kx, ky in [(0.2, 0.6), (1.3, 2.1), (0.0, 0.0)]:
        direct = sum(
            float(w.pair_covariance(f, (x, y)) / variance) * np.cos(kx * x + ky * y)
            for x in range(-3, 4)
            for y in range(-3, 4)
        )
        formula = (
            1 + (np.cos(2 * kx) + np.cos(2 * ky)) / 8 + np.cos(kx) * np.cos(ky) / 2
        )
        assert abs(direct - formula) < 2e-15


def test_support_separating_contrast():
    y = np.array([2.0, 0.3])
    cov = np.array([[0.02, 0.003], [0.003, 0.01]])
    lower = np.array([0.7, 0.6])
    upper = np.ones(2)
    bound = m.best_support_contrast(y, cov, lower, upper)
    i, j = bound["first_bin"], bound["second_bin"]
    v = np.zeros(2)
    v[i] = lower[j] / upper[i]
    v[j] = -1
    for amplitude in [0.01, 0.5, 1.0, 5.0]:
        for a, b in product([0.0, 0.25, 0.8, 1.0], repeat=2):
            predicted = amplitude * (lower + (upper - lower) * np.array([a, b]))
            residual = y - predicted
            assert v @ predicted <= 1e-15
            assert (
                residual @ np.linalg.solve(cov, residual)
                >= bound["covariance_distance_lower"] - 1e-12
            )
