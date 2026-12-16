"""Timing bins and filter rank. Check both the null and a minimal realization."""

import json
from itertools import permutations
from math import sqrt

import numpy as np
import pytest

from . import aperture_rank as a


def test_homes_and_bins():
    r = a.report()
    actual = json.loads(a.OUT.read_text())
    assert list(r["homes"].values()) == [1597177432, 1597177738, 1597177787, 1597177414]
    assert 0.33597 < r["length_contrast"] < 0.33599
    assert r["minimum"] > 0.0024
    assert r["pooled"] == [1, 1, 2, 2]
    assert r["all_distinct"] == {-3: 3, -2: 14, -1: 23, 0: 17, 1: 6, 2: 1}
    for record in (r, actual):
        p = {tuple(v["apertures"]): v for v in record["examples"]}
        assert p[a.CASES[0]]["contrast"] == -1
        assert p[a.CASES[1]]["contrast"] == 1
        assert p[a.CASES[2]]["bins"] == [-5, -1]
        assert p[a.CASES[3]]["bins"] == [0, 4]
        assert np.array_equal(record["first"], np.zeros((3, 3)))
    with pytest.raises(ValueError):
        a.times(np.zeros((4, 2)))


def test_direct_and_filters():
    d = a.report()
    matrix = np.array(d["second"])
    # Count common undirected links between incident faces.
    expected = np.array([[0, 1, 0], [1, 0, 1], [2, 1, 0]]) / 9
    expected = expected / np.sqrt(np.outer([1, 2, 2], [1, 1, 2]))
    np.testing.assert_allclose(matrix, expected, atol=1e-15, rtol=0)
    assert abs(np.linalg.det(matrix) - sqrt(2) / 1458) < 1e-15
    assert 0.0459 < d["singular_values"][-1] < 0.046
    for check in d["filtered"]:
        assert check["singular_values"][-1] > 0.11
    # A lag-dependent pair of shared inputs can reach rank 3 at a single lag.
    # Its first nonzero determinant coefficient must still vanish.
    rng = np.random.default_rng(71)
    left, right = rng.normal(size=(4, 3, 2)), rng.normal(size=(4, 2, 3))
    product = np.array(
        [sum(left[j] @ right[i - j] for j in range(i + 1)) for i in range(4)]
    )
    assert abs(np.linalg.det(product[1])) > 0.01
    assert abs(coefficient(product)) < 1e-10
    primary = a.kernel(np.array(json.loads(a.faces.OUT.read_text())["first_four"]))
    assert abs(coefficient(primary) - sqrt(2) / 1458) < 1e-15
    eps = 0.0012
    bound = 0.0
    for cols in permutations(range(3)):
        for i in range(4):
            for j in range(4 - i):
                factors = abs(primary[[i, j, 3 - i - j], [0, 1, 2], list(cols)])
                bound += np.prod(factors + eps) - np.prod(factors)
    assert 0 < bound < 0.000467
    assert coefficient(primary.transpose(0, 2, 1)) == pytest.approx(
        coefficient(primary)
    )


def coefficient(series):
    return sum(
        np.linalg.det(np.array([series[i, 0], series[j, 1], series[3 - i - j, 2]]))
        for i in range(4)
        for j in range(4 - i)
    )
