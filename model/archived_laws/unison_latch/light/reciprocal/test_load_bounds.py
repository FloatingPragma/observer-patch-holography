"""Finite constraint checks on four addresses. No simulated observer evidence."""

from collections import defaultdict
from itertools import combinations, product
from types import SimpleNamespace

import numpy as np
import pytest

from .load_bounds import solve


PAIRS = list(combinations(range(4), 2))
MESH = SimpleNamespace(n=4, pair=np.array(PAIRS))
LAB = np.array([[j for j in range(4) if i != j] for i in range(4)])
VISITS = np.stack([LAB, LAB[:, ::-1]])


def candidates(signs):
    """Partition all 81 openings by direct integer division, in both orders."""
    classes = defaultdict(list)
    for x in product(range(3), repeat=4):
        loads = list(x)
        gains = np.empty_like(signs)
        for w, order in enumerate((range(6), reversed(range(6)))):
            for e in order:
                i, j = PAIRS[e]
                total = loads[i] + loads[j]
                left = (total + int(signs[w, e] > 0)) // 2
                gains[w, e] = left - loads[i]
                loads[i], loads[j] = left, total - left
        classes[tuple(gains.flat)].append(x)
    return classes


def test_extrema_against_exhaustive_openings():
    unique = ambiguous = 0
    for first in product((-1, 1), repeat=6):
        signs = np.array([first, first[::-1]])
        for observed, group in candidates(signs).items():
            gains = np.array(observed).reshape(2, 6)
            low, high = solve(MESH, VISITS, signs, gains)
            assert tuple(low) in group and tuple(high) in group
            np.testing.assert_array_equal(low, np.min(group, axis=0))
            np.testing.assert_array_equal(high, np.max(group, axis=0))
            if len(group) == 1:
                unique += 1
            else:
                ambiguous += 1
    assert unique > 0 and ambiguous > 0


def test_silent_transfers_allow_common_shifts():
    signs = np.ones((2, 6))
    low, high = solve(MESH, VISITS, signs, np.zeros_like(signs))
    np.testing.assert_array_equal(low, [0, 0, 0, 0])
    np.testing.assert_array_equal(high, [2, 2, 2, 2])


def test_reject_incompatible_records():
    signs = np.ones((2, 6))
    gains = np.zeros_like(signs)
    # Lower address loses one with a positive sign, hence the first pair
    # must have started (2,0). A second such loss immediately is impossible.
    gains[0, :2] = -1
    with pytest.raises(ValueError, match="no compatible opening"):
        solve(MESH, VISITS, signs, gains)
    with pytest.raises(ValueError, match="sign"):
        solve(MESH, VISITS, signs * 0, gains)
    with pytest.raises(ValueError, match="transfer"):
        solve(MESH, VISITS, signs, gains * 2)
    broken = VISITS.copy()
    broken[0, 0, 0] = 2
    with pytest.raises(ValueError):
        solve(MESH, broken, signs, np.zeros_like(gains))
