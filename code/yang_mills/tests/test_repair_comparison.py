"""Exact four-record control for the physical gap comparison in Section 18."""

from fractions import Fraction as F

import pytest


def laplacian(f, eps, shortcut):
    weights = [1, eps, 1, eps]
    out = []
    for j, mass in enumerate(weights):
        current = eps * (2 * f[j] - f[j - 1] - f[(j + 1) % 4])
        if j in (0, 2):
            current += shortcut * (f[j] - f[2 - j])
        out.append(current / mass)
    return tuple(out)


@pytest.mark.parametrize("eps", [F(1), F(1, 10), F(1, 10000), F(1, 10**15)])
def test_same_histogram_and_different_gap(eps):
    weights = [1, eps, 1, eps]
    modes = [(1, 1, 1, 1), (1, 0, -1, 0), (0, 1, 0, -1), (eps, -1, eps, -1)]
    for j, x in enumerate(modes):
        for y in modes[:j]:
            assert sum(a * b * w for a, b, w in zip(x, y, weights, strict=True)) == 0
    for shortcut in (F(0), F(1), eps / 2):
        rates = (0, 2 * (eps + shortcut), 2, 2 + 2 * eps)
        for x, rate in zip(modes, rates, strict=True):
            actual = laplacian(x, eps, shortcut)
            assert actual == tuple(rate * a for a in x)
            assert sum(w * y for w, y in zip(weights, actual, strict=True)) == 0
        if shortcut == 1:
            assert min(rates[1:]) == 2
        elif shortcut == 0:
            assert min(rates[1:]) == 2 * eps
        else:
            assert min(rates[1:]) == min(2, 3 * eps)
            assert rates[1] <= 2 * (2 * eps)
