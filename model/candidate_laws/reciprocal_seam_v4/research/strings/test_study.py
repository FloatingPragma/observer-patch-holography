"""Sum all incoming alternatives for a specified final row of sites."""

from fractions import Fraction as F
from itertools import product
from math import prod, sqrt

import numpy as np
import pytest

from .study import amplitude, phases, examples, compactness


def layer(xs, parity, prior):
    """Full incoming gate row. Two occupied endpoints stay put with factor one."""
    alternatives = []
    for x in xs:
        other = x + 1 if x % 2 == parity else x - 1
        if other in xs:
            alternatives.append(((x, 1),))
        else:
            alternatives.append(((x, (1 - 1j) / 2), (other, (1 + 1j) / 2)))
    return sum(
        prod(b for _, b in choice) * prior(tuple(z for z, _ in choice))
        for choice in product(*alternatives)
    )


@pytest.mark.parametrize("n", [1, 2, 3, 4, 9])
@pytest.mark.parametrize("t", [-0.6, 0, 0.5, 1, 1.6])
def test_local_updates(n, t):
    z, mu, lam = phases(n, t)
    for xs in [
        tuple(range(-3, n - 3)),
        tuple(range(0, n)),
        tuple(range(-2, 2 * n - 2, 2)),
        tuple(3 * j + j % 2 - 7 for j in range(n)),
        tuple(j + j // 3 - 4 for j in range(n)),
    ]:

        def wave(ys):
            return amplitude(ys, t)

        def after_even(ys):
            return mu * wave(tuple(x - 1 for x in ys))

        assert abs(wave(tuple(x + 2 for x in xs)) - z * wave(xs)) < 1e-12
        assert abs(layer(xs, 0, wave) - after_even(xs)) < 1e-12
        assert abs(layer(xs, 1, after_even) - lam * wave(xs)) < 1e-12
        if n <= 4:
            assert (
                abs(layer(xs, 1, lambda ys: layer(ys, 0, wave)) - lam * wave(xs))
                < 1e-12
            )


@pytest.mark.parametrize("n", [2, 3, 9])
def test_normalization(n):
    # Sum the 2**n base configurations. Each extra pair of vacancies on
    # cut j generates a geometric sum with ratio |F(H+j)/F(H+n)|**2.
    for t in (-0.6, 0, 0.5, 1, 1.6, (1 + sqrt(n * n + 1)) / 2):
        h = -n / 2 + 1j * t

        def f(y):
            return y * (y - 1j)

        denominator = prod(1 - abs(f(h + j) / f(h + n)) ** 2 for j in range(1, n))
        a, b = abs(h) ** 2, abs(h - 1j) ** 2
        compact, width, tails = compactness(n, a + b, a * b)
        contiguous = sum(
            abs(amplitude(tuple(range(start, start + n)), t)) ** 2 for start in (0, 1)
        )
        assert abs(contiguous - compact) < 1e-12
        total = 0
        mean = 0
        for start, *extra in product(range(2), repeat=n):
            xs = np.cumsum([start] + [1 + k for k in extra]).tolist()
            mass = abs(amplitude(xs, t)) ** 2
            total += mass
            mean += mass * (n + sum(extra) + 2 * sum(r / (1 - r) for r in tails))
        assert abs(total / denominator - 1) < 1e-12
        assert abs(mean / denominator - width) < 1e-10


def test_compactness():
    for n, expected, width in (
        (3, F(16, 25), F(7, 2)),
        (9, F(416179814400, 7984925229121), F(33721, 2520)),
    ):
        record = examples(n)["stationary"]
        assert F(record["contiguous"]) == expected and F(record["mean_span"]) == width
        gaps = [F((n - 2 * j) ** 2 + 1, n * n + 1) for j in range(1, n)]
        xs = list(range(n))
        assert abs(2 * abs(amplitude(xs)) ** 2 - float(expected)) < 1e-12
        for j, q in enumerate(gaps, 1):
            for length in (1, 2, 5):
                ys = xs[:j] + [x + length for x in xs[j:]]
                assert (
                    abs(2 * abs(amplitude(ys)) ** 2 - float(expected * q**length))
                    < 1e-12
                )


def test_fastest():
    for n, p, w in (
        (3, F(8, 45), F(11, 2)),
        (9, F(321126400, 1501725251601), F(7129, 280)),
    ):
        report = examples(n)["fastest"]
        assert F(report["contiguous"]) == p and F(report["mean_span"]) == w
        t = (1 + sqrt(n * n + 1)) / 2
        z, _, lam = phases(n, t)
        assert abs(z + 1) < 1e-13
        eps = 1e-5
        dz, _, dl = np.array(phases(n, t + eps)) / np.array(phases(n, t - eps))
        assert abs(-2 * np.angle(dl) / np.angle(dz) - 2 / sqrt(n * n + 1)) < 1e-9
