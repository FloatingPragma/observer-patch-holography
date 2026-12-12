"""Exact sensitivity of additive stock energies to hypothetical work readings.

Grant a work difference on every branch after all other costs are known.
The rank is an upper bound on what this menu could identify, not a claim
that the archive contains these work readings.
"""

from collections import Counter
from itertools import product

from sympy import Matrix, eye, zeros

from model.candidate_laws.reciprocal_seam.electric import repair_terms, swap_term


def test_reference_rank():
    # The nullspace consists of differences between two energy assignments.
    unit = eye(7)
    basis = [unit.row(i) for i in range(7)]
    blank, red, green, blue, upper, lower, double = basis
    rows = [blank]  # fix vacancy to zero
    strict = Counter()
    for i, j in product(range(7), repeat=2):
        repairs = repair_terms(i, j)
        assert sum(t.amplitude**2 for t in repairs) == 1
        for t in (*repairs, swap_term(i, j), None):  # None withholds the comparison
            x, y = (i, j) if t is None else (t.left, t.right)
            change = basis[x] + basis[y] - basis[i] - basis[j]
            if t is not None and t.collar is not None:
                strict[i, j, x, y] += 1
                assert change == upper + lower - double - blank
            else:
                assert change == zeros(1, 7)
            rows.append(change)
    assert strict == Counter({(*a, *b): 2 for a in [(0, 6), (6, 0)] for b in [(4, 5), (5, 4)]})
    assert len(rows) == 1 + 55 + 49 + 49

    native = Matrix.vstack(*rows)
    assert native.rank() == 2
    reference = upper - blank
    # A neutral reference alone still allows the lower and double to shift together.
    assert native.col_join(reference) * (lower + double).T == zeros(len(rows) + 1, 1)

    within = Matrix.vstack(native, red - green, green - blue, upper - lower)
    colour = (red + green + blue).T
    weak = (upper + lower + 2 * double).T
    assert within.rank() == 5
    assert within * Matrix.hstack(colour, weak) == zeros(within.rows, 2)
    assert within.col_join(reference).nullspace() == [colour]

    # Grant every splitting between singles, including across the two blocks.
    singles = within.col_join(red - upper)
    assert singles.rank() == 6
    assert singles * (colour + weak) == zeros(singles.rows, 1)
    assert singles.col_join(reference).rank() == 7
