"""Exact inverse for all seven cuts. Extremal offsets test the full box."""

from fractions import Fraction as Q
from itertools import combinations, product


TERMINALS = frozenset("GHIO")  # O is the exterior
ALL = frozenset("GHI")
SINGLES = tuple(frozenset(x) for x in "GHI")
PAIRS = tuple(map(frozenset, combinations("GHI", 2)))
REGIONS = (*SINGLES, *PAIRS, ALL)


def realize(area):
    def boundary(group):
        return area[frozenset(group) if "O" not in group else TERMINALS - group]

    margin = sum(area[g] for g in PAIRS) - sum(area[g] for g in SINGLES) - area[ALL]
    weights = {}
    for i, j in combinations("GHIO", 2):
        weights[i, j] = (boundary({i}) + boundary({j}) - boundary({i, j})) / 2
    for i in TERMINALS:
        weights[i, "*"] = margin / 2
    return weights


def cost(edges, inside):
    return sum(w for (i, j), w in edges.items() if (i in inside) != (j in inside))


def check(area):
    edges = realize(area)
    assert min(edges.values()) > 0
    for group in REGIONS:
        assert min(cost(edges, group), cost(edges, group | {"*"})) == area[group]
    return edges


def test_extreme_offsets():
    # L=4, every component allowed to change by one. All margins affine.
    for signs in product((-1, 1), repeat=7):
        area = {
            g: Q(24 if g in PAIRS else 16) + d
            for g, d in zip(REGIONS, signs, strict=True)
        }
        edges = check(area)
        assert min(edges.values()) >= Q(1, 2)
        assert min(w for (i, j), w in edges.items() if j != "*") >= Q(5, 2)


def test_only_triple_varies():
    # Trivial colour mark, in units of log(32/5)/(3 eta). Use the exact
    # two cycle slopes from the repeated preparation at t=±1/8.
    for c in (Q(-449, 9408), Q(-701, 9408)):
        ref = {g: Q(6 if g in PAIRS else 4) for g in REGIONS}
        for t in (Q(-1, 8), Q(1, 8)):
            delta = -c * t
            area = {**ref, ALL: ref[ALL] + delta}
            edges = check(area)
            for i in "GHI":
                assert edges[i, "O"] == 1 + delta / 2
                assert edges[i, "*"] == 1 - delta / 2
            # Fixing the hub on the exterior side for every union instead
            # makes the triple response vanish when singles and pairs are fixed.
            rigid = {g: cost(edges, g) for g in REGIONS}
            assert rigid[ALL] == 6  # also six for the rigid reference
            assert rigid[ALL] == sum(rigid[g] for g in PAIRS) - sum(
                rigid[g] for g in SINGLES
            )
