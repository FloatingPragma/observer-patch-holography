"""Exact directional clock and area comparisons, conditional on matched tetrads."""

from itertools import combinations, combinations_with_replacement

import sympy as s

from .. import panel
from . import constraints, pole

PLANES = list(combinations(range(4), 2))
ENTRIES = list(combinations_with_replacement(range(6), 2))
ETA = s.diag(-1, 1, 1, 1)
E = s.eye(4)
BASIS = [E[:, i] for i in range(4)]
BIANCHI = s.zeros(1, 21)
for pair, sign in [((0, 5), 1), ((1, 4), -1), ((2, 3), 1)]:
    BIANCHI[ENTRIES.index(pair)] = sign
FIVE = (0, 1, 4, 8, 9)


def wedge(x, y):
    return [x[i] * y[j] - x[j] * y[i] for i, j in PLANES]


def coefficients(x, y, u, v):
    a, b = wedge(x, y), wedge(u, v)
    return s.Matrix(
        [[a[i] * b[j] + (a[j] * b[i] if i != j else 0) for i, j in ENTRIES]]
    )


def ricci(u, v):
    return sum(
        (ETA[i, i] * coefficients(e, u, e, v) for i, e in enumerate(BASIS)),
        s.zeros(1, 21),
    )


def clocks(index):
    n = s.Matrix(panel.settings()[index].normal)
    w = n[1:, :]
    space = w.T.col_join(s.eye(3) + w * w.T / (1 + n[0]))
    frame = n.row_join(space)
    assert frame.T * ETA * frame == ETA
    axes = [space[:, i] for i in range(3)]
    rows = [coefficients(n, e, n, e) for e in axes]
    assert sum(rows, s.zeros(1, 21)) == ricci(n, n)
    rows += [coefficients(n, e + f, n, e + f) / 2 for e, f in combinations(axes, 2)]
    return s.Matrix.vstack(*rows)


def test_curvature_and_vacuum_reference():
    # Area at rest is half the intrinsic scalar there when extrinsic curvature vanishes.
    area = sum(
        (coefficients(a, b, a, b) for a, b in combinations(BASIS[1:], 2)),
        s.zeros(1, 21),
    )
    trace = sum(
        (ETA[i, i] * ricci(e, e) for i, e in enumerate(BASIS)),
        s.zeros(1, 21),
    )
    assert area - ricci(BASIS[0], BASIS[0]) == trace / 2
    spaceform = s.Matrix(
        [
            ETA[PLANES[i][0], PLANES[i][0]] * ETA[PLANES[i][1], PLANES[i][1]]
            if i == j
            else 0
            for i, j in ENTRIES
        ]
    )
    assert (area * spaceform)[0] == 3
    stack = s.Matrix.vstack(*(clocks(k) for k in FIVE))
    assert stack * spaceform == -s.ones(stack.rows, 1)
    assert BIANCHI * spaceform == s.zeros(1, 1)
    assert BIANCHI.col_join(stack[:24, :]).rank() == 19
    assert BIANCHI.col_join(stack).rank() == 21
    assert BIANCHI.col_join(area).col_join(stack[:24, :]).rank() <= 20
    sample = BIANCHI.col_join(area).col_join(stack)
    pivots = sample.T.rref()[1]
    slots = (0, 1, 2, 3, 4, 5, 7, 8, 9, 10, 11, 12, 14, 16, 17, 18, 19, 21, 24)
    assert pivots == (0, 1, *(i + 2 for i in slots))
    decoder = sample[list(pivots), :].inv()
    assert decoder * sample[list(pivots), :] == s.eye(21)
    assert max(sum(abs(x) for x in row[1:]) for row in decoder.tolist()) == s.Rational(
        1001, 18
    )


def test_weyl_only():
    known = s.Matrix.vstack(
        BIANCHI, *(ricci(a, b) for a, b in combinations_with_replacement(BASIS, 2))
    )
    assert known.rank() == 11
    for index, rank in zip((0, 1, 3), (16, 20, 21), strict=True):
        known = known.col_join(clocks(index))
        assert known.rank() == rank
    slots = (0, 1, 3, 4, 5, 7, 9, 10, 11, 16)
    assert known.T.rref()[1] == (*range(11), *(i + 11 for i in slots))


def test_spatial_conformal_jet():
    # Evaluate the spatial Ricci tensor by differentiating the actual round
    # metric graph times w^4. No conformal Ricci formula is used here.
    y = s.Matrix(s.symbols("y:3"))
    zero = dict.fromkeys(y, 0)
    z = y.dot(s.Matrix(pole.RAY))
    h = 1 - y.dot(y)
    w2 = sum(
        s.Rational(c) * z**i * h ** (j // 2)
        for (i, j), c in constraints.scalar_terms(1).items()
    )
    assert w2.subs(zero) == s.Rational(2, 1575)
    assert all(s.diff(w2, a).subs(zero) == 0 for a in y)
    q = s.symbols("q")
    # q = amplitude squared. First coordinate derivatives vanish at O.
    conformal = 1 + 4 * q * w2.subs(zero)
    hh = s.hessian(w2, list(y)).subs(zero)

    def dd(i, j, k, l):
        return 4 * q * hh[k, l] * int(i == j) + conformal * (
            int(i == k and j == l) + int(i == l and j == k)
        )

    def curvature(i, j):
        num = sum(
            dd(k, j, k, i) + dd(i, k, k, j) - dd(k, k, i, j) - dd(i, j, k, k)
            for k in range(3)
        )
        return s.simplify(num / (2 * conformal**2))

    ric = s.Matrix(3, 3, lambda i, j: s.diff(curvature(i, j), q).subs(q, 0))
    a = s.Matrix(pole.RAY)
    assert ric.trace() == 0
    assert ric == -s.Rational(8, 525) * (a * a.T - s.eye(3) / 3)


def test_mean_clock_cannot_exclude_anisotropy():
    # Product of a Lorentzian and a Riemannian two-space with curvature 3.
    # Both have Ric=3g, and mixed-plane components are zero.
    product = s.zeros(len(ENTRIES), 1)
    product[ENTRIES.index((0, 0))] = -3
    product[ENTRIES.index((5, 5))] = 3
    assert (BIANCHI * product)[0] == 0
    for i, j in combinations_with_replacement(range(4), 2):
        assert (ricci(BASIS[i], BASIS[j]) * product)[0] == 3 * ETA[i, j]
    assert (clocks(0) * product)[:3, :] == s.Matrix([-3, 0, 0])
    # Null-space control for two observers even when all Ricci entries are given.
    two = s.Matrix.vstack(
        BIANCHI,
        *(ricci(a, b) for a, b in combinations_with_replacement(BASIS, 2)),
        clocks(0),
        clocks(1),
    )
    (hidden,) = two.nullspace()
    assert two * hidden == s.zeros(two.rows, 1)
    assert (clocks(3) * hidden)[4] != 0
