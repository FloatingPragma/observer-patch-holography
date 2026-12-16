"""A positive terminal score on two separately analysed 404-site guides."""

from math import comb, pi, lcm
from functools import cache

from flint import fmpq as Q, fmpq_mat
import numpy as np
from scipy.linalg import schur

from ..row_26 import mark_dates as d


def even(n):
    n = abs(n)
    if n == 0:
        return Q(1)
    k = n // 2
    return -Q(comb(2 * k, k) ** 2, 2 * 16**k * (n + (1 if n % 2 else -1)))


@cache
def polynomial(h=84):
    w = [even(i) + (even(i - 1) + even(i + 1)) / 2 for i in range(2 * h + 1)]
    M = fmpq_mat(
        [[(w[abs(i - j)] + w[i + j]) / 2 for j in range(h + 1)] for i in range(h + 1)]
    )
    b = fmpq_mat(
        [[Q(1, 2) if i == 0 else Q(-1, 4) if i == 2 else Q(0)] for i in range(h + 1)]
    )
    p = M.solve(b)
    assert M * p == b
    coeff = [p[i, 0] for i in range(h + 1)]
    weights = coeff + [Q(0)]
    for j, a in enumerate(coeff):
        weights[j + 1] += a / 2
        weights[abs(j - 1)] += a / 2
    return coeff, weights


def test_exact_global_interval_and_lags():
    p, f = polynomial()
    assert p[0] - sum(map(abs, p[1:])) > Q(1, 200)
    assert sum(j * j * abs(a) for j, a in enumerate(f)) < 43
    # Exact Chebyshev recurrence on a mesh of step 1/256.
    norm = lcm(*(int(a.denominator) for a in f))
    coeff = [int(a * norm) for a in f]
    for i in range(-256, 257):
        last, now, total = 1, i, coeff[0]
        for a in coeff[1:]:
            total = 256 * total + a * now
            last, now = now, 2 * i * now - 256**2 * last
        assert 100 * total < 86 * norm * 256 ** (len(f) - 1)
    assert Q(86, 100) + Q(43, 512) < Q(95, 100)
    calibration = [even(n) for n in range(170)]
    denom = lcm(*(int(z.denominator) for z in calibration))
    w = [int(z * denom) for z in calibration]
    for n in range(85):
        value = sum(a * (w[n + j] + w[abs(n - j)]) for j, a in enumerate(coeff))
        assert 2 * value == norm * denom * {0: 2, 2: -1}.get(n, 0)


def test_independent_local_phase_records():
    n = d.SIZE
    _, F, _, _ = d.forms(n)
    diagonal, basis = schur(F, output="complex")
    # Every outcome is one local phase. The two paths share only the trial id.
    phases = diagonal.diagonal()
    np.testing.assert_allclose(diagonal, np.diag(phases), atol=2e-12, rtol=0)
    phases = phases / abs(phases)
    product = np.outer(phases, phases)
    _, f = polynomial()
    score = np.polynomial.chebyshev.chebval(product.real, [float(a) for a in f])
    assert np.min(score) > -1e-10 and np.max(score) < 0.95
    for stop in d.STOPS:
        idx, g = d.source(1 / 80, ((-30, 1), (30, -0.5)))
        waves = np.stack([d.evolution(stop)[j] for j in idx], axis=1)
        E, D = (basis.conj().T @ u for u in waves.transpose(2, 0, 1))

        def check(g):
            packet = np.sqrt(pi) * (E * g) @ D.T
            p = 1 / (1 + np.vdot(packet, packet).real)
            trials = p * abs(packet) ** 2
            assert abs(trials.sum() + p - 1) < 1e-12
            return (score * trials).sum() / p, -(product.imag * trials).sum() / p

        _, overlapping = d.source(1 / 80, ((0, 1), (6, -0.75)))
        for arm in (g, overlapping):
            expected = d.signs(idx, arm)[0] / d.N
            np.testing.assert_allclose(check(arm), expected, atol=2e-11, rtol=0)
        bad = np.zeros(len(g), complex)
        bad[:2] = np.array([1, 1j]) / np.sqrt(pi)
        yes, ordered = check(bad)
        assert yes > 0
        np.testing.assert_allclose(ordered, -1 / 8, atol=1e-11, rtol=0)
