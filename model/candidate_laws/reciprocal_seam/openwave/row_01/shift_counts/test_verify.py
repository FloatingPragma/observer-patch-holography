"""Check the distinctions between a transfer, a history, and a transmitted message."""

from fractions import Fraction as F
from itertools import combinations, product

from model.candidate_laws.reciprocal_seam.openwave.row_01.shift_counts import (
    verify as v,
)


def test_readable_sums_and_histories():
    whole, thirds = v.table(0), v.table(-1)
    for q, size in ((whole, 7), (thirds, 9)):
        answers = {
            (q[i] - q[j], q[k] - q[m]) for i, j, k, m in product(v.SITES, repeat=4)
        }
        assert len(answers) == size**2
        assert {a + b for a, b in answers} == set(range(-8, 9))
    # Reversing the same exchange immediately always restores the opening.
    assert {a - b + b - a for a, b in product(thirds, repeat=2)} == {0}


def test_orientation_code():
    # Only the flux change is available to the reader. The sender chooses
    # a quiet pair or a strict orientation, without choosing the product.
    for u in (0, -3, -1, 1, F(-3, 2), F(-3, 4), -99):
        q = v.table(u)
        supports = [
            {q[t.left] - q[a] for t in v.electric.repair_terms(a, b)}
            for a, b in ((1, 1), (6, 0), (0, 6))
        ]
        assert all(bool(a & b) == (u in (0, -3)) for a, b in combinations(supports, 2))


def test_weak_contacts():
    for u in (0, -3, -1, 1, F(-3, 2), F(-3, 4), -99):
        q = tuple(v.table(u)[i] for i in v.WEAK)
        for n in (1, 2, 3, 4):
            size = len(v.multiplicity(q, n))
            assert size >= n * (2 * len(set(q)) - 2) + 1
            assert (size == 2 * n + 1) == (u in (0, -3))
