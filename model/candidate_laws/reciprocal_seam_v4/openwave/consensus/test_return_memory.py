"""Finite checks of the two rank tests on the sharp reference experiment."""

from fractions import Fraction as Q
from math import comb

from flint import fmpq, fmpq_mat
import numpy as np

from . import screen_return as screen


def real(n):
    if n < 2:
        return (Q(1), Q(-1, 4))[n]
    j = n // 2
    return -(Q(comb(2 * j, j), 4**j) ** 2) / (2 * (n + 1 if n % 2 else n - 1))


def test_exact_moments_and_replay():
    # Independent beta moment recurrence on the entire horizon.
    a = b = Q(1)
    for j in range(385):
        assert -8 * real(2 * j + 2) == a * b
        a *= Q(2 * j + 1, 2 * j + 4)
        assert -8 * real(2 * j + 3) == a * b
        b *= Q(2 * j + 3, 2 * j + 4)
    for h, order in ((26, 14), (770, 386)):
        assert 2 * (order - 1) == h
        raw = screen.apparatus(h)
        w = screen.ordered(raw)
        np.testing.assert_allclose(
            w.real, [float(real(k)) for k in range(h + 1)], atol=1e-12, rtol=0
        )
        target = np.zeros(h + 1)
        target[1] = -0.5
        np.testing.assert_allclose(w.imag, target, atol=1e-12, rtol=0)
        assert abs(screen.ordered(screen.forget(raw))).max() < 1e-13


def test_robust_one_sided():
    for n, epsilon in ((6, "0.000016"), (14, "7.1e-12"), (15, "1.09e-12")):
        row = [fmpq(r.numerator, r.denominator) for r in map(real, range(2 * n - 1))]
        inverse = fmpq_mat([row[i : i + n] for i in range(n)]).inv()
        norm = max(sum(abs(inverse[i, j]) for j in range(n)) for i in range(n))
        err = Q(epsilon)
        assert n * norm * fmpq(err.numerator, err.denominator) < 1


def test_robust_ordered():
    for n, p, e in ((26, Q("5e-5"), Q(".00232")), (770, Q("6e-8"), Q("2.64e-6"))):
        # A rational lower bound for sin(pi/(2n+2)), and sqrt(53)<7.281.
        x = Q("3.14159") / (2 * n + 2)
        assert (n - 1) * e < x - x**3 / 6
        delta = Q("7.281") * p
        assert 6 * delta + 8 * delta**2 < e
    # At the short horizon compare all singular values to the sine-chain formula.
    w = screen.ordered(screen.apparatus(26))
    lag = np.subtract.outer(np.arange(26), np.arange(26))
    skew = np.sign(lag) * w[abs(lag)].imag
    values = np.linalg.svd(skew, compute_uv=False)
    prediction = np.sort(abs(np.cos(np.arange(1, 27) * np.pi / 27)))
    np.testing.assert_allclose(values[::-1], prediction, atol=1e-13, rtol=0)
