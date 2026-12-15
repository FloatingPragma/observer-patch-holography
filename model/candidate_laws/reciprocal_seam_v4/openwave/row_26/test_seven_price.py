"""One real setting on a prepared, seven-holder, one-colour release."""

from itertools import combinations

import sympy as sp

SITES = "ABCDEFG"
LINKS = "BC CD BF DE AB DG".split()
EDGES = tuple(tuple(map(SITES.index, name)) for name in LINKS)
CHART = sp.Matrix(
    [[0, 1, 0, 1, 0, 3, 3], [-2, -1, 0, 1, 2, -1, 1], [0, 1, 0, 1, 0, 0, 0]]
)
ONE = sp.ones(1, 7)


def visits(*indices):
    u = sp.eye(7)
    for j in indices:
        x, y = EDGES[j]
        perm = sp.eye(7)
        perm.row_swap(x, y)
        u = ((u + sp.I * perm * u) / (1 + sp.I)).applyfunc(sp.expand)
    return u


U = visits(0, 1, 2, 3, 4, 5, 0)
FOLLOW = visits(1, 2, 3, 4)


def prob(u):
    return u.multiply_elementwise(u.conjugate()).applyfunc(sp.expand)


SIGHT = prob(U)
ODD = sp.Matrix.vstack(*(prob(U[i, :] - U[j, :]) / 2 for i, j in EDGES))
PLACE = CHART * SIGHT
SPEED = CHART * (prob(FOLLOW * U) - SIGHT) / 2


def predicts(rows):
    return rows.rank() == rows.col_join(SPEED).rank()


def gain(decoder, prices):
    # Normalization exact. Replace each odd probability by 1 - 3 match / 2.
    return tuple(
        sum(abs(x) for x in row[1:-prices])
        + sp.Rational(3, 2) * sum(abs(x) for x in row[-prices:])
        for row in decoder.tolist()
    )


def test_direct_real_match_and_blind_control():
    # Colour order 11,12,21,22. The third colour is absent.
    c, s = sp.symbols("c s", real=True)
    rot = sp.Matrix([[c, s], [-s, c]])
    same = sp.kronecker_product(rot, rot)[[0, 3], :]
    effect = same.T * same
    # The unmeasured other five registers distinguish the pair-count blocks.
    diagonal = effect[0, 0].expand()
    assert sp.expand(diagonal - (c**2 + s**2) ** 2 + 2 * c**2 * s**2) == 0
    assert effect[1:3, 1:3] == 2 * c**2 * s**2 * sp.ones(2)
    # Simultaneously calibrate every launch and pair directly from amplitudes.
    for k, (i, j) in enumerate(EDGES):
        outside = ONE - SIGHT[i, :] - SIGHT[j, :]
        together = prob(U[i, :] + U[j, :])
        assert (2 * outside + together) / 3 == 2 * (ONE - ODD[k, :]) / 3
    # With unrotated letters each observed record is a sighting or its sum.
    diff = sp.Matrix([0, -1, -1, 1, 0, 1, 0])
    assert SIGHT.nullspace() == [diff]
    assert ODD * diff == sp.Matrix([0, 1, -2, 0, 0, 0]) / 4
    assert SPEED * diff == -3 * sp.Matrix([1, 3, 1]) / 16


def test_same_copy_and_minimal_menus():
    mixed = []
    for k, ends in enumerate(EDGES):
        others = [i for i in range(7) if i not in ends]
        rows = ONE.col_join(SIGHT[others, :]).col_join(ODD[k, :])
        if predicts(rows):
            mixed.append(LINKS[k])
            assert rows.det() == sp.Rational(1, 1024)
            decoder = SPEED * rows.inv()
            assert 16 * decoder == sp.Matrix(
                [
                    [5, -5, 12, -1, -19, -10, -12],
                    [31, -31, -32, -35, -37, -46, -36],
                    [17, -17, -24, -13, -19, -34, -12],
                ]
            )
            assert tuple(16 * x for x in gain(decoder, 1)) == (65, 235, 125)
    assert mixed == ["CD"]

    prices = ONE.col_join(ODD)
    assert prices.det() == -sp.Rational(1, 4096)
    direct = SPEED * prices.inv()
    assert tuple(32 * x for x in gain(direct, 6)) == (498, 318, 267)
    # Every price contributes. Even removing just one destroys identification.
    assert all(direct[:, j] != sp.zeros(3, 1) for j in range(1, 7))

    # Position and velocity together have six independent mixture contrasts.
    current = ONE.col_join(PLACE)
    assert current.col_join(SPEED).rank() == 7
    triples = {}
    for keys in combinations(range(6), 3):
        rows = current.col_join(ODD[list(keys), :])
        if rows.det():
            triples[keys] = gain(SPEED * rows.inv(), 3)
    assert len(triples) == 14
    assert min(triples, key=lambda k: max(triples[k])) == (0, 2, 4)
    assert tuple(192 * x for x in triples[0, 2, 4]) == (403, 1583, 611)
    best = current.col_join(ODD[[0, 2, 4], :])
    assert 192 * SPEED * best.inv() == sp.Matrix(
        [
            [42, -71, 3, 122, -54, 72, 12],
            [30, 43, -39, -178, 126, 216, -540],
            [42, 1, 3, -166, 90, 72, -132],
        ]
    )
    assert 32 * direct == sp.Matrix(
        [
            [8, -33, 84, 54, -38, -72, -51],
            [-8, 69, -36, 18, -34, -8, 47],
            [8, 27, -60, -18, 34, -24, -15],
        ]
    )


def test_uniform_launch_and_signed_imaginary_control():
    assert (U.H * U).applyfunc(sp.expand) == sp.eye(7)
    assert ODD * ONE.T == sp.ones(6, 1)
    assert SIGHT * ONE.T == ONE.T
    assert SPEED * ONE.T == sp.zeros(3, 1)
    c, d = EDGES[1]
    for sign in (-1, 1):
        # Five basis launches and two copies of a coherent launch, all pulled
        # back to release. At write five only the CD phase differs from uniform.
        v = sp.eye(7)[:, c] - sign * sp.I * sp.eye(7)[:, d]
        rho = (sp.diag(1, 1, 0, 0, 1, 1, 1) + v * v.H) / 7
        launch = (U.H * rho * U).applyfunc(sp.expand)
        assert (U * launch * U.H).applyfunc(sp.expand) == rho
        assert rho.applyfunc(sp.re) == sp.eye(7) / 7
        delta = (FOLLOW * rho * FOLLOW.H - rho).applyfunc(sp.expand)
        assert CHART * delta.diagonal().T / 2 == -sign * sp.Matrix([1, 3, 1]) / 28


def test_no_five_single_sightings_or_matches_even_on_separate_copies():
    menu = SIGHT.col_join(ODD)
    for ids in combinations(range(13), 5):
        rows = ONE.col_join(menu[list(ids), :])
        # A zero-sum launch change. Small multiples preserve both signs
        # around uniform. At least one of the three velocities changes.
        assert any(SPEED * d != sp.zeros(3, 1) for d in rows.nullspace())
