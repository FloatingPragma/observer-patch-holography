"""Audit the loop matching independently of measurement order."""

from itertools import permutations

import numpy as np
import pytest

from . import agreement


def test_all_three_by_three_assignments():
    # Exhaust every bipartite graph on these two banks and every bijection.
    for mask in range(512):
        shape = np.arange(9).reshape(3, 3)
        table = (mask & (1 << shape)) != 0
        allowed = np.zeros_like(table)
        for perm in permutations(range(3)):
            if table[np.arange(3), perm].all():
                allowed[np.arange(3), perm] = True
        np.testing.assert_array_equal(agreement.possible(table), allowed)


def test_anonymous_permutations_and_collisions():
    waves = np.zeros((162, 46, 4))
    waves.reshape(162, -1)[np.arange(162), np.arange(162)] = 100
    flip = np.random.default_rng(42).permutation(162)
    _, _, matches = agreement.compare(waves, waves[flip])
    assert np.all(matches.sum(axis=1) == 1)
    np.testing.assert_array_equal(matches.argmax(axis=1), flip.argsort())
    waves[15] = waves[25]
    _, edges, valid = agreement.compare(waves, waves[flip])
    assert edges.sum() == valid.sum() == 164
    assert valid[15].sum() == valid[25].sum() == 2
    broken = waves.copy()
    broken[0] += 100
    assert not agreement.compare(broken, waves[flip])[2].any()


def test_grouping_is_unordered_and_needs_complete_incidence():
    left = np.array([[0, 1], [1, 2], [2, 0]])
    right = np.array([[0, 2], [0, 1], [1, 2]])
    lookup = np.array([2, 1, 0])
    np.testing.assert_array_equal(agreement.grouping([left, right], lookup), [2, 1, 0])
    right[1] = right[2]
    with pytest.raises(ValueError):
        agreement.grouping([left, right], lookup)


def test_independent_residual_needs_the_expected_noise():
    good = np.full((91, 480), np.sqrt(1.5))
    assert agreement.residual(good)['passes']
    assert not agreement.residual(good*0)['passes']
    assert not agreement.residual(good*1.1)['passes']
