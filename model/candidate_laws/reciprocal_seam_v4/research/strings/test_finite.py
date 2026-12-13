"""Compare the contractions with explicit amplitudes and local permutation words."""

from fractions import Fraction as F
from itertools import combinations
from math import prod

import numpy as np
import pytest

from . import finite


def swap(xs, j):
    if (j in xs) == (j + 1 in xs):
        return xs
    return xs.symmetric_difference((j, j + 1))


@pytest.mark.parametrize("n,size", [(3, 34), (9, 12)])
def test_direct_sum(n, size):
    w = finite.tables(n, size)

    def word(xs):
        return prod(
            complex(*row[sum(y < x for y in xs)][int(x in xs)]) / finite.UNIT
            for x, row in enumerate(w)
        )

    wave = {frozenset(xs): word(xs) for xs in combinations(range(size), n)}
    total = sum(abs(v) ** 2 for v in wave.values())
    energy = 0j
    for xs, v in wave.items():
        for j in {x - d for x in xs for d in range(3)}:
            a, b = swap(xs, j), swap(xs, j + 1)
            ab, ba = swap(a, j + 1), swap(b, j)
            aba = swap(ab, j)
            q = 3 * v - wave.get(a, 0) - wave.get(b, 0) - wave.get(aba, 0)
            q += 1j * (-1) ** j * (wave.get(ab, 0) - wave.get(ba, 0))
            energy += v.conjugate() * q / 2

    def overlap(d):
        return sum(
            v.conjugate() * wave.get(frozenset(x - d for x in xs), 0)
            for xs, v in wave.items()
        ).real

    np.testing.assert_allclose(
        [float(x) for x in finite.readings(w, n)],
        np.array([energy, overlap(2), overlap(4)]) / total,
        atol=1e-11,
        rtol=0,
    )


@pytest.mark.parametrize(
    "n,size,margin", [(3, 34, F("0.00553")), (9, 96, F("0.000566"))]
)
def test_separated_channels(n, size, margin):
    q, z, z4 = finite.readings(finite.tables(n, size), n)
    assert 2 * z * z - 1 <= z4 <= 1
    assert finite.split_lower(n, z) > q + margin
    error = F(1, 10000)
    assert finite.split_lower(n, z + error) > q + error
