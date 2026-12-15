"""Even one steady slope needs four fixed assignments of two MUBs at launch.

Use the six_readings histogram protocol and the full six_way contrast budget.
The lower bound allows arbitrary processing of each complete label histogram.
It does not restrict direct measurements after the guide has evolved.
"""

from itertools import combinations, combinations_with_replacement

from sympy import Matrix, Rational, zeros

from . import six_readings as read, six_way as src


def test_three_settings_leave_each_target_ambiguous():
    a = src.steady()
    # Without a common basis, three settings cover at most nine of fifteen
    # coefficients. Every missing single coefficient changes every slope.
    assert all(a)
    assert all(len(read.active(pair)) == 3 for pair in src.EDGES)
    assert min(map(abs, a.row(0))) > Rational(88, 10**6)
    assert min(map(abs, a.row(3))) > Rational(978, 10**6)

    # Otherwise use a bipartition in which each of the two distinguished
    # pairs is internal. Incident pairs fit together, disjoint pairs apart.
    # The signed sum over the six cross matchings vanishes on any common
    # histogram by its zero Gram norm. No supported matching contains
    # either internal edge, so the split histograms also stay identical.
    cuts = Matrix.hstack(
        *(src.contrast((0, i, j)) / 6 for i, j in combinations(range(1, 6), 2))
    )
    assert src.gram(2) * cuts == zeros(15, 10)
    assert all(sum(map(abs, cuts.col(j))) == 1 for j in range(10))
    for e, f in combinations_with_replacement(src.EDGES, 2):
        ids = read.active(e) + read.active(f)
        assert any(all(cuts[i, j] == 0 for i in ids) for j in range(10))

    # Opposite arms at ±1/2048 have the same three input histograms.
    # Half their target separation is a minimax absolute error floor.
    change = a * cuts
    assert all(change)
    assert min(map(abs, change.row(0))) > Rational(88, 10**6)
    assert min(map(abs, change.row(3))) > Rational(978, 10**6)


def test_direct_target_weights_and_error_from_product_means():
    a = src.steady()
    for n, bounds in ((4, (4055, 25151)), (5, (2916, 24257))):
        observations = Matrix.vstack(
            *[
                Matrix(read.PRODUCTS[:, read.active(s)].T @ read.PRODUCTS)
                * Matrix.diag(*(int(i in read.active(s)) for i in range(15)))
                / 729
                for s in read.settings(n)
            ]
        )
        weights = a * read.decoder(n)
        assert weights * observations == a
        for i, b in zip((0, 3), bounds, strict=True):
            factor = 100000 * sum(map(abs, weights.row(i)))
            assert b - 1 < factor < b
