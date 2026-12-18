"""Independent angular and distinct-block checks on the cylinder prescription."""

from itertools import combinations
from math import comb, cos, exp, sin

import numpy as np
import pytest
from scipy.special import eval_chebyu, eval_legendre

from model.candidate_laws.unison.round_screen import latitude as lat


def test_ideal_lines_and_missing_uniform_component():
    obj = lat.compare(np.ones((4, 6)), np.arange(6) + 0.5)
    np.testing.assert_allclose(obj["delta"], 0, atol=1e-13)
    np.testing.assert_allclose(obj["corrected_without_zero"], 0, atol=1e-13)
    np.testing.assert_allclose(obj["double_delta"], -np.array(obj["ideal_beta"]))
    np.testing.assert_allclose(obj["shift_error"], 0)
    assert obj["alpha_without_zero"][2] == pytest.approx(1 / 3)
    assert obj["beta_without_zero"][2] == 0
    np.testing.assert_allclose(obj["beta_without_zero"][-3:], [2 / 5, 8 / 7, 16 / 35])
    assert obj["depth_without_zero"][1] == pytest.approx(obj["depth_without_zero"][2])
    assert obj["depth"][1] > obj["depth"][2]


def test_spherical_addition_both_parities():
    obj = lat.compare(np.ones((6, 5)), np.arange(5) + 0.5)
    for left, right in (*lat.VIEWS, (-0.41, 0.83)):
        for x in (-0.7, 0.0, 0.31, 1.0):
            X = cos(left) * cos(right) * x + sin(left) * sin(right)
            for n in range(5):
                result = 0.0
                for ell in range(n + 1):
                    odd = (n - ell) % 2
                    i = lat.LINES.index((n - odd, ell))
                    result += (
                        obj["beta" if odd else "alpha"][i]
                        * eval_legendre(ell, x)
                        * lat._radial(n, ell, left)
                        * lat._radial(n, ell, right)
                    )
                assert result == pytest.approx(eval_chebyu(n, X), abs=1e-13)
    expected = [
        sum(exp(-n - 1) * eval_chebyu(n, cos(a - b)) for n in range(5))
        for a, b in lat.VIEWS
    ]
    np.testing.assert_allclose(obj["depth"], expected)


def test_signed_products_by_independent_quadrature():
    powers = np.random.default_rng(79).normal(size=(6, 6))
    freq = np.arange(6) + 0.52
    result = lat.compare(powers, freq)
    # Directly multiply the truncated elementary polynomials on angular nodes.
    x, w = np.polynomial.legendre.leggauss(8)
    leg = eval_legendre(np.arange(5)[:, None], x)
    for r, key in [(2, "alpha"), (4, "beta")]:
        direct = np.zeros((len(x), 5))
        for block in combinations(powers[:, :5], r):
            for j in range(len(x)):
                coef = [1.0]
                for row in block:
                    coef = np.convolve(coef, row * leg[:, j])
                direct[j] += coef[:5] / comb(len(powers), r)
        expected = [
            (2 * ell + 1) / 2 * (r / 2) * ((leg[ell] * w) @ direct[:, n])
            for n, ell in lat.LINES
        ]
        assert min(expected) < 0
        np.testing.assert_allclose(result[key], expected, atol=1e-12)
        np.testing.assert_allclose(result[key + "_energy_error"], r * 0.02)
    np.testing.assert_allclose(result["shift_error"], 0.04)
    difference = np.array(result["depth"]) - result["depth_index"]
    assert np.all(abs(difference) <= np.array(result["depth_frequency_bound"]) + 1e-14)
    # No dependence on the order of blocks or on the unused ultraviolet mode.
    powers[:, 5] = 1e8
    freq[5] = 1e5
    for key, x in lat.compare(powers[::-1], freq).items():
        np.testing.assert_allclose(x, result[key], atol=1e-12)


def test_incomplete_inputs():
    with pytest.raises(ValueError):
        lat.compare(np.ones((3, 6)), np.arange(6) + 0.5)
    with pytest.raises(ValueError):
        lat.compare(np.ones((5, 4)), np.arange(4) + 0.5)
    with pytest.raises(ValueError):
        lat.compare(np.ones((5, 6)), np.arange(6))
