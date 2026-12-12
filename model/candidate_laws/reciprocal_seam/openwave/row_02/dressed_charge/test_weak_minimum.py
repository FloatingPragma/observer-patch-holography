"""Cross-check the universal floor by cutting cycles and joining distinct cycles."""

from itertools import combinations
from math import factorial

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import weak_minimum as m


def test_cut_and_join_all_permutations():
    shapes, cost = m.classes(12)
    assert len(shapes) == 77
    expected = 66*np.eye(len(shapes), dtype=np.int64)
    for i, shape in enumerate(shapes):
        for a, first in enumerate(shape):
            rest = list(shape)
            rest.pop(a)
            for k in range(1, first//2+1):
                dest = tuple(sorted([*rest, k, first-k], reverse=True))
                expected[i, shapes.index(dest)] -= first if 2*k != first else k
            for b in range(a+1, len(shape)):
                left = rest.copy()
                second = left.pop(b-1)
                dest = tuple(sorted([*left, first+second], reverse=True))
                expected[i, shapes.index(dest)] -= first*second
        for n in (2, 4):
            fixes = sum(sum(subset) == n for k in range(1, n+1)
                        for subset in combinations(shape, k))
            assert fixes == m.invariant_sets(shape, n)
    np.testing.assert_array_equal(cost, expected)
    # Check the class sizes without enumerating the 12! words.
    sizes = []
    for shape in shapes:
        count = factorial(12)
        for k in set(shape):
            count //= k**shape.count(k)*factorial(shape.count(k))
        sizes.append(count)
    assert sum(sizes) == factorial(12)
    assert np.array_equal(cost.T*sizes, (cost.T*sizes).T)
    result = m.universal()
    assert result["factors"] == m.angular.low_columns()
    assert len(result["roots"]) == 45


def test_all_charge_inventories_and_coherent_mix():
    data = m.run()
    assert data["labels"] == [(5, 6), (4, 5, 5)]
    x, y = data["calibrated"]
    assert abs(x/y-81/121) < 1e-14
    for rate, ops in ((x, m.delivery.currents()), (y, m.pair_currents())):
        for j in (0, 1, 2):
            np.testing.assert_allclose(ops[j].T@ops[j], rate*np.eye(4), atol=1e-14, rtol=0)
        assert np.linalg.norm(ops[0]@ops[1]+ops[1]@ops[0]) < 1e-14
    for row, value in zip(data["controls"].values(), (0, 1, .5), strict=True):
        assert sum(row["counts"]) == data["trials"]
        lo, hi = row["pair"]
        assert lo <= value <= hi and hi-lo < .014
    assert data["receiver"]["pair"][0] == 0 and data["receiver"]["pair"][1] < .01
    with pytest.raises(ValueError):
        m.infer([0, 0], (x, y))
    with pytest.raises(ValueError, match="excluded"):
        m.infer([0, data["trials"]], (x, y))
    # Half exchange gain at the same duration halves the odd-order flag probability.
    with pytest.raises(ValueError, match="excluded"):
        hit = round(data["trials"]*y/2)
        m.infer([data["trials"]-hit, hit], (x, y))
