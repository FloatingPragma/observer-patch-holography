"""Exhaust the signed triples and check the response on a basis."""
from itertools import permutations, product

import numpy as np

from .constraint import sharp


def test_all_signed_actions():
    x = np.array(list(product((-1, 1), repeat=3)))
    allowed = []
    for order in permutations(range(3)):
        for signs in product((-1, 1), repeat=3):
            y = x[:, order]*signs
            _, split, missed, _, _, _, _, outside = sharp(x, y)
            if split+missed == 0:
                assert outside == 0
                allowed.append((order, signs))
            else:
                assert split+missed >= 2
    assert allowed == [((0, 1, 2), (-1,)*3), ((1, 2, 0), (1,)*3), ((2, 0, 1), (1,)*3)]
    mean5 = sum(w*np.eye(3, dtype=int)[:, order]*signs
                for w, (order, signs) in zip((1, 2, 2), allowed, strict=True))
    assert np.array_equal(mean5.T @ mean5, 9*np.eye(3))
    assert np.array_equal(mean5.sum(axis=1), [3, 3, 3])
    assert np.array_equal(mean5 @ np.array([1, 0, -1]), [-3, 0, 3])


def test_reader_does_not_assign_a_turn_on_uniform_inputs():
    x = np.array(list(product((-1, 1), repeat=3)))
    assert sharp(x, -x).tolist() == [2, 0, 0, 2, 6, 0, 0, 0]
    assert sharp(x, x).tolist() == [2, 0, 6, 0, 0, 0, 0, 6]
    assert sharp(x, x[:, [2, 0, 1]]).tolist() == [2, 0, 0, 0, 0, 6, 0, 0]
    assert sharp(x, x[:, [1, 2, 0]]).tolist() == [2, 0, 0, 0, 0, 0, 6, 0]
