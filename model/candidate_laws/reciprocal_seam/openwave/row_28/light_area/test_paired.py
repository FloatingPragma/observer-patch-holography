"""Compare the exact local filters with their global and flat references."""

from fractions import Fraction as F
import json
from math import comb, pi

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_28.light_area import paired
from model.candidate_laws.reciprocal_seam.openwave.row_28.spectral_area import (
    read as sphere,
)


def test_receipt():
    data = json.loads(paired.PATH.read_bytes())
    assert paired.measure() == data
    for site in data["sites"]:
        intervals = []
        for result in site["windows"].values():
            lo, hi = map(F, result["interval_over_pi"])
            assert lo <= hi and hi - lo < 2 * F(result["simple_tail_over_pi"])
            intervals.append((lo, hi))
        assert intervals[1][1] < intervals[2][0]
    assert F(data["sites"][1]["windows"]["16"]["interval_over_pi"][1]) < 0


def test_equal_to_global_per_owner():
    z = np.array([0, 1 / 100, 1 / 13, 1 / 4, 1 / 2])
    reference = sphere.adjacent(sphere.spectral_area(z))
    assert tuple(sphere.WINDOWS[:-1]) == paired.WINDOWS
    for m, target in zip(paired.WINDOWS, reference, strict=True):
        for a in (F(1), F(5, 6), F(5)):
            coeff = np.array(list(map(float, paired.paired(m, a))))
            got = pi * np.polynomial.chebyshev.chebval(1 - 4 * z, coeff)
            np.testing.assert_allclose(
                got, target / (2 * float(a)), rtol=1e-11, atol=1e-11
            )


def test_regular_all_moments():
    # Exact return probability on the full triangular plane, using longer histories.
    q = [paired.read.regular(j) for j in range(132)]

    def full(m):
        return (
            8
            * comb(m + 4, 4)
            * sum((-1) ** i * comb(3, i) * q[m + i] for i in range(4))
        )

    moments = paired.read.chebyshev(q[:25])
    for m in paired.WINDOWS:
        lo, hi, _ = paired.enclose(paired.paired(m, F(1)), moments)
        exact = ((2 * m + 5) * full(2 * m) - (m + 5) * full(m)) / (2 * m)
        assert lo <= exact <= hi


def test_zero_phase_singular_fallback():
    lo, hi, _ = paired.enclose(paired.paired(16, F(1)), [F(1)] * 25)
    assert lo <= 0 <= hi
