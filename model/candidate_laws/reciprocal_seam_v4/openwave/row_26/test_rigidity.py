"""Exact synthetic stations, cancellation controls and the between-station gap."""

from fractions import Fraction as F
from itertools import combinations

U = F(199, 20000)
Y = (F(99, 100), F(124, 125), F(497, 500))
X = tuple(2 * U / (1 - v * v) for v in Y)
N = tuple(v / Y[0] for v in Y)


def readings(y, n):
    return sum(1 / v for v in y), sum(
        1 / (Y[0] * v * z) for v, z in zip(y, n, strict=True)
    )


def test_clock_release_and_ray():
    assert X[0] == 1 < X[1] < X[2] < F(7, 4)
    for i, j in combinations(range(3), 2):
        a, b = X[i], X[j]
        assert (Y[j] ** 2 - Y[i] ** 2) / (2 * (b - a)) == U / (a * b) > 0
        assert Y[0] ** 2 * (N[j] ** 2 - N[i] ** 2) / (2 * (b - a)) == U / (a * b)
        assert (N[j] / N[i]) ** 2 == (1 - 2 * U / b) / (1 - 2 * U / a) > 1
        assert F(1, 2) * a / b < F(1, 2) * a * N[j] / (b * N[i]) < 1


def test_each_sign_matters():
    reference = readings(Y, N)
    eps = F(1, 1000)
    # Remove D≥0. Changes in reciprocal lapse cancel exactly.
    t = (0, eps, -eps)
    clocks = tuple(z / (1 + d * v * v) for z, v, d in zip(N, Y, t, strict=True))
    assert readings(Y, clocks) == reference and clocks[1] < N[1] < N[2] < clocks[2]
    # Remove the mass floor. Opposite changes in inverse y cancel in length,
    # and one positive log drift restores the optical sum at both outer samples.
    y = tuple(1 / (1 / v + d) for v, d in zip(Y, t, strict=True))
    gain = sum(1 / v**2 for v in y[1:]) / sum(1 / v**2 for v in Y[1:])
    assert gain > 1 and y[1] < Y[1] and y[2] > Y[2]
    n = (F(1), gain * y[1] / Y[0], gain * y[2] / Y[0])
    assert readings(y, n) == reference and n != N


def test_finite_samples_do_not_fix_a_release_between_them():
    # f=f0-c*t²(1-t)², t=(x-a)/(b-a). C¹ across the joins.
    a, b = X[:2]
    c = F(1, 10)

    def correction(x):
        t = (x - a) / (b - a)
        return c * t**2 * (1 - t) ** 2 if 0 <= t <= 1 else F(0)

    assert all(correction(x) == 0 for x in X)
    t = F(1, 4)
    x = a + t * (b - a)
    assert 1 - 2 * U - c / 16 > 0 and correction(x) > 0
    assert U / x**2 - c * t * (1 - t) * (1 - 2 * t) / (b - a) < 0
