"""Direct code-space effects and signed products, independent of the Gamma CDF."""

import json
from math import exp, sqrt

import numpy as np
from scipy.integrate import quad_vec

from . import smooth_tag as s


def block(y, gain):
    """Pointwise positive density on the blank and two-pair sectors."""
    if y <= 0:
        return np.zeros((2, 2))
    x = y / s.SCALE
    f = exp(-x) * x**3 / (6 * s.SCALE)
    h = sqrt(2) * (1 - 3 / x)
    return f * np.array([[1, -gain * h], [-gain * h, h * h]])


def test_normalized_positive_and_causal():
    for gain in (-1, -0.5, 0, 1):
        for y in (-1, 0, 0.001, 0.3, 1, 5, 10, 40):
            assert np.linalg.eigvalsh(block(y, gain))[0] > -1e-14
        full, _ = quad_vec(lambda y: block(y, gain), 0, np.inf, epsrel=1e-12)
        np.testing.assert_allclose(full, np.eye(2), rtol=0, atol=2e-13)
    assert s.yes(-1, 0.2, 4, 2) == s.yes(0, 0.2, 4, 2) == 0


def test_electronics_reference_and_independent_signs():
    # Fix the gain using reference superpositions, before the pulse comparison.
    y = 6
    mat, _ = quad_vec(lambda x: block(x, s.GAIN), 0, y)
    plus, minus = np.array([[1, 1], [1, -1]]) / sqrt(2)
    diff = plus @ mat @ plus - minus @ mat @ minus
    f, p, *_ = s.integrals(y)
    assert abs(diff - 2 * s.GAIN * sqrt(2) * s.SCALE * f) < 2e-14
    # Independent fair signs on two pairs at unit drive give diagonal
    # occupations, including the two-packet probability u².
    b = json.loads(s.m.OUT.read_text())["b"]
    u = b / (2 + b)
    mixed = (1 - u * u) * p + u * u * mat[1, 1]
    assert abs((s.yes(y, b, 2, 1) + s.yes(y, b, 2, 1, -s.GAIN)) / 2 - mixed) < 2e-14


def direct(k, b, t, y, gain):
    # Count pair occupations explicitly, with the common sign hidden.
    mat, _ = quad_vec(lambda x: block(x, gain), 0, y)
    vac = np.eye(1, 2**k)[0]
    two = np.array([float(j.bit_count() == 2) for j in range(2**k)])
    two /= np.linalg.norm(two)
    u = np.stack([vac, two])
    eff = mat[0, 0] * (np.eye(2**k) - u.T @ u) + u.T @ mat @ u
    rates = []
    for sign in (-1, 1):
        pair = np.array([1, -1j * sign * sqrt(t * b / k)]) / sqrt(1 + t * b / k)
        v = np.ones(1)
        for _ in range(k):
            v = np.kron(v, pair)
        rates.append(np.vdot(v, eff @ v).real)
    return sum(rates) / 2


def test_direct_finite_signed_product():
    b = json.loads(s.m.OUT.read_text())["b"]
    for k in (2, 5):
        for t in (0, 0.02, 1, 10):
            for y in (0.1, 6, 14):
                for gain in (s.GAIN, -s.GAIN):
                    assert (
                        abs(direct(k, b, t, y, gain) - s.yes(y, b, k, t, gain)) < 2e-14
                    )


def test_first_order_translation_and_controls():
    b = json.loads(s.m.OUT.read_text())["b"]
    for k in (1, 2, 5, s.m.N**4):
        d = s.delay(b, k)
        for y in (0.001, 0.01, 0.1, 1, 6, 12):
            f, p, *_ = s.integrals(y)
            slope = -d * f
            assert -slope <= b * (p + sqrt(2 * p * (1 - p)))
            step = 1e-5

            # Cancel the quadratic term in two right differences.
            def difference(t):
                return (s.yes(y, b, k, t) - s.integrals(y - d * t)[1]) / t

            assert abs(2 * difference(step) - difference(2 * step)) < 4e-10
            assert s.delay(b, k, -s.GAIN) == -d
            assert s.delay(b, k, 0) == 0
    assert s.delay(b, 1) == 0 and s.delay(b, 2) > 0


def test_receipt():
    run = s.report()
    reference = json.loads(s.OUT.read_text())
    for a, b in zip(run.pop("arms"), reference.pop("arms"), strict=True):
        for row, want in zip(a.pop("trials"), b.pop("trials"), strict=True):
            assert row.keys() == want.keys()
            for k, v in row.items():
                np.testing.assert_allclose(v, want[k], rtol=1e-11, atol=1e-15)
        assert a["pairs"] == b["pairs"]
        assert abs(a["delay_slope"] - b["delay_slope"]) < 1e-13
    assert abs(run.pop("b") - reference.pop("b")) < 1e-13
    assert run == reference
