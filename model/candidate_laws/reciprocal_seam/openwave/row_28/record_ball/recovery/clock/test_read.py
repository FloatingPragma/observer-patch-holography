"""Independent detector and phase controls on the actual all-open hand."""

from cmath import exp
from itertools import product
import json
from math import log, pi, sqrt

import numpy as np

from . import read
import pytest


def test_full_spectrum_and_linear_transfer():
    lap = 5 * np.eye(12)
    for i, j in read.CELL_SEAMS:
        lap[i, j] = lap[j, i] = -1
    levels = np.linalg.eigvalsh(lap / 2)
    expected = np.repeat(
        [(a + b * sqrt(5)) / 2 for a, b in read.levels()], [1, 3, 5, 3]
    )
    np.testing.assert_allclose(levels, expected, atol=1e-12, rtol=0)
    gaps = np.subtract.outer(levels, levels).ravel()
    for n in (1, 97, 181):
        phases = np.exp(1j * n * pi * gaps / 6)
        residual = min(
            max(min(abs(p**k - phases)) for k in (2, 3))
            for p in phases
            if abs(p - 1) > 1e-8
        )
        grid = read.scan(n, read.gaps()) / (2 * read.D)
        assert abs(residual - abs(exp(1j * pi * grid / 6) - 1)) < 1e-10


def test_product_hand_control():
    # Three independent preparations at one duty. Products of their two
    # calibrated complex contrasts give harmonics as expectations.
    d = (5 - sqrt(5)) / 2
    for n in (1, 97, 181):
        z = exp(1j * d * n * pi / 6)
        a, b = z.real, z.imag
        for k in (1, 2, 3):
            terms = product((a, 1j * b), repeat=k)
            assert abs(sum(np.prod(row) for row in terms) - z**k) < 1e-12
        sigma = d * n * pi / (6 * log(2))
        assert abs(exp(1j * sigma * log(8)) - z**3) < 1e-12
        assert abs(exp(1j * sigma * log(8 / 3)) - z**3) > 0.01


def test_five_independent_logs():
    # Exponent matrix of the four rational weights in primes 2,3,5,7.
    mat = np.array([[-1, 0, 0, 0], [-3, 1, 0, 0], [-3, 0, 0, 1], [-3, 0, 1, 0]])
    assert np.array_equal(
        2 ** mat[:, 0].astype(float) * 3 ** mat[:, 1] * 5 ** mat[:, 2] * 7 ** mat[:, 3],
        [1 / 2, 3 / 8, 7 / 8, 5 / 8],
    )
    assert abs(np.linalg.det(mat)) == 1
    # The fifth weight has a positive, different quadratic conjugate.
    p, q = (3 + sqrt(2)) / 24, (3 - sqrt(2)) / 24
    assert 0 < q < p < 1
    assert abs(p * q - 7 / 576) < 1e-15


@pytest.mark.xfail(strict=False, reason="eigh axes in a degenerate eigenspace depend on the LAPACK build; the receipt is reproduced on the authors' machines")
def test_receipt():
    assert read.read() == json.loads((read.HERE / "record.json").read_bytes())
