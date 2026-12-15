"""Check additive marks with colour words and a nested recording control."""

from fractions import Fraction as F
from itertools import combinations_with_replacement, permutations, product
import json

import numpy as np

from . import centre_test as c
from . import three_balance as t


def test_all_mark_collisions():
    saved = json.loads(c.OUT.read_bytes())
    assert json.loads(json.dumps(c.report())) == saved
    assert [row["modulus"] for row in saved["cases"] if row["matches"]] == [6, 4]
    for k in range(1, 19):
        for q in combinations_with_replacement(range(k), 3):
            expected = (
                len(set(q)) == 3
                and sum((2 * (x - y)) % k == 0 for x, y in permutations(q, 2)) == 2
            )
            assert c.matches(*c.sectors(q, k)) == expected
    assert saved["determinant_slopes"] == ["8/153", "-7/243", "4/153"]
    assert saved["required_area_ratios_if_all_volumes_fixed"] == ["-119/216", "1/2"]


def test_octet_blocks_and_pooled_marks():
    # Remove the symmetric and determinant sectors before counting the ranks.
    words = np.array(list(product((-1, 0, 1), repeat=3)))
    eye = np.eye(27, dtype=int)
    octets = 6 * eye
    for perm in permutations(range(3)):
        sign = (-1) ** sum(i > j for k, i in enumerate(perm) for j in perm[k + 1 :])
        octets -= (1 + sign) * eye.reshape(3, 3, 3, 27).transpose(*perm, 3).reshape(
            27, 27
        )
    assert np.array_equal(octets @ octets, 6 * octets)
    for k in range(4):
        flag = np.diag((words.sum(axis=1) % 4 == k).astype(int))
        assert np.array_equal(flag @ octets, octets @ flag)
        assert np.trace(flag @ octets) == 6 * 2 * 2  # two copies
    rays = t.ensembles()
    for p in (F(1, 17), F(1, 9)):
        rates = [F(0)] * 4
        pair = F(0)
        for (cols, div), weight in zip(rays[:2], (5 * p, 1 - 5 * p), strict=True):
            for i, word in enumerate(t.pair.WORDS):
                marks = [x - 2 for x in word]
                mass = weight * int(cols.row(i).dot(cols.row(i))) / div
                rates[sum(marks[:3]) % 4] += mass
                if sum(marks[:2]) % 4 == 2:
                    pair += mass
        assert rates == [p + (1 - p) / 4] + [(1 - p) / 4] * 3
        assert pair == (1 - p) / 6


def test_nested_measurement_changes_the_first_pair():
    det = np.array(
        [t.pair.det(w, (0, 1, 2)) for w in product((1, 2, 3), repeat=3)]
    ).reshape((3,) * 3)
    i, j, k = np.indices(det.shape)
    basis = np.exp(2j * np.pi * np.outer(range(3), range(3)) / 3) / np.sqrt(3)
    for labels, expected in (((i + j + k - 3) % 4, 0), ((j + k - 2) % 4, 1 / 3)):
        same = 0
        for value in range(4):
            arm = det * (labels == value)
            assert np.sum(arm[i == j] ** 2) == 0
            same += (
                np.linalg.norm(np.einsum("ai,aj,ijk->ak", basis, basis, arm)) ** 2 / 6
            )
        assert abs(same - expected) < 1e-14


def test_centre_entropy_and_fixed_volume_elimination():
    from math import log
    import pytest

    # Check central Shannon and remaining log dimension over the full half.
    def register(p):
        prob = np.array([p] + [(1 - p) / 8] * 8)
        entropy = -np.dot(prob, np.log(prob))
        return np.array([entropy, (1 - p) * log(2)])

    h = 1e-6
    assert sum(register(1 / 17)) == pytest.approx(log(17))
    slope = (register(1 / 17 + h) - register(1 / 17 - h)) / (2 * h)
    np.testing.assert_allclose(slope, [log(2), -log(2)], atol=1e-8, rtol=0)

    # A volume response can obscure a pure area response. Hold the last
    # variation out, then change it without changing either calibration.
    dp = list(map(F, c.report()["determinant_slopes"]))
    dv = [1, -1, 0]
    da = [F(3) * v - r / 2 for v, r in zip(dv, dp, strict=True)]

    def wedge(w, i):
        return w[0] * dv[i] - w[i] * dv[0]

    gain = -wedge(dp, 1) / wedge(da, 1)
    assert gain == 2 and gain * wedge(da, 2) == -wedge(dp, 2)
    da[2] += F(1, 30)
    assert gain * wedge(da, 2) != -wedge(dp, 2)


def test_nested_rank_certificate_and_larger_complement():
    cert = c.nested()
    assert cert["odd_irreducible"] == [((6,), (3,), (2, 2, 4))]
    assert cert["doublet_and_line"] == []
    assert cert["triple_count_ranks"] == [2, 2, 4]
    assert not c.matches([1, 2, 3], [1, 2], [1, 2, 2, 3])
    assert not c.matches([3, 3], [3], [2, 6])

    # Every triple count on four sites is obtained by relabelling one triple.
    counts = np.ones((4, 4), dtype=int) - np.eye(4, dtype=int)
    assert np.array_equal(
        (np.ones((4, 4), dtype=int) - 3 * np.eye(4, dtype=int)) @ counts, 3 * np.eye(4)
    )
    state = t.pair.initial((0, 2, 4))
    for colour in (1, 2):
        arm = [
            w
            for w, a in zip(t.pair.WORDS, state, strict=True)
            if a and w[0] == w[1] == colour
        ]
        assert len(arm) == 4 and state.dot(state) == 36
        assert all((1 in w[3:]) == (colour == 2) for w in arm)
