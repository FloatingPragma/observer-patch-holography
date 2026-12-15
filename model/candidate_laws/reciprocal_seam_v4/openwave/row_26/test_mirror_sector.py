"""Exact release, selection and independent physical marginal tests."""

from itertools import combinations, permutations
import json

import sympy as s

from . import mirror_sector as m

UNIT = m.EYE
F = s.Rational


def test_stationary_and_reorderings():
    v, g, odds, dets = m.maps()
    signs = m.sectors(odds)
    z = signs["111"]
    assert set(signs) == {"000", "011", "101", "110", "111"}
    assert sum(signs.values(), s.zeros(5)) == UNIT
    assert all(x.trace() == 1 for x in signs.values())
    mirror = UNIT
    for e in m.MIRROR:
        mirror = mirror * (UNIT - 2 * odds[e])
    assert mirror == UNIT - 2 * z
    raw = m.pair.initial((0, 1, 4)) - m.pair.initial((0, 2, 3))
    assert v * z * g.inv() * v.T == raw * raw.T / 48
    assert m.stationary(odds) == 2
    pa = [odds[i, i + 1] for i in range(5)]
    for layer in (pa[1::2], pa[::2]):
        u = m.pair.step(layer)
        assert m.pair.canon(u * z - z * u).is_zero_matrix
        assert m.pair.canon(u.H * g * u) == g
    for cut, d in dets.items():
        transversal = all(len(set(cut) & set(e)) == 1 for e in m.MIRROR)
        assert (d * z).trace() == (0 if transversal else F(1, 3))
    # Supplied mixed branch and heralded branch.
    mixed = sum(dets.values(), s.zeros(5)) / len(dets)
    assert mixed == UNIT / 5
    assert 3 * z * dets[0, 1, 4] * z == z
    assert (5 * mixed + 12 * z) / 17 == m.launches(odds)["selected"]


def marginal(full, cut):
    # Direct partial trace on six physical colours, including empty words.
    out = s.zeros(27)
    blocks = {}
    for j, w in enumerate(m.pair.WORDS):
        outside = tuple(w[k] for k in range(6) if k not in cut)
        address = sum((w[k] - 1) * 3 ** (2 - i) for i, k in enumerate(cut))
        blocks.setdefault(outside, []).append((j, address))
    for block in blocks.values():
        for i, a in block:
            for j, b in block:
                out[a, b] += full[i, j]
    return out


def test_reduced_operators_both_sides():
    v, g, odds, _ = m.maps()
    letters = list(range(27))

    def perm(i, order):
        abc = [i // 9, (i // 3) % 3, i % 3]
        return sum(abc[k] * 3 ** (2 - j) for j, k in enumerate(order))

    sym = (
        sum(
            (
                s.eye(27)[[perm(i, order) for i in letters], :]
                for order in permutations(range(3))
            ),
            s.zeros(27),
        )
        / 6
    )
    assert sym * sym == sym and sym.trace() == 10
    target = (s.eye(27) - sym) / 17
    for key, rho in m.launches(odds).items():
        full = v * rho * g.inv() * v.T
        assert full.T == full and full.trace() == 1
        for cut in combinations(range(6), 3):
            comp = tuple(sorted(set(range(6)) - set(cut)))
            name = m.name(cut if 0 in cut else comp)
            flat = {
                "selected": {"012", "013", "024", "034"},
                "sharp_bound": {"012", "013", "024", "034"},
                "two_only": {"012", "013"},
            }.get(key, set())
            assert (marginal(full, cut) == target) == (name in flat)


def test_three_bipartitions_and_stability():
    _, _, odds, _ = m.maps()
    signs = m.sectors(odds)
    assert sum(odds.values(), s.zeros(5)) == 9 * UNIT
    mirror_total = sum((odds[e] for e in m.MIRROR), s.zeros(5))
    assert mirror_total == 2 * UNIT + signs["111"] - 2 * signs["000"]
    covers = {}
    for c in m.CUTS:
        edges = {e for e in m.PAIRS if (e[0] in c) == (e[1] in c)}
        if not edges.intersection(m.MIRROR):
            covers[c] = edges
    assert len(covers) == 4
    for a, b, c in combinations(covers.values(), 3):
        assert a | b | c == set(m.PAIRS) - set(m.MIRROR)
    lower = 9 - 12 * F(9, 17) - 2
    assert lower == F(11, 17)
    assert (lower - F(1, 3)) / 12 == F(4, 153)
    assert (signs["111"] * m.launches(odds)["sharp_bound"]).trace() == lower


def test_receipt():
    data = json.loads(m.OUT.read_bytes())
    assert data == m.report()
    assert data["chart"] == json.loads(m.pair.six_radii.OUT.read_bytes())["chart"]
    sweep = data["pre_A_sweep"]
    even = sweep["even_determinant_with_Z"]
    assert set(even) == {"012", "013", "024", "034"}
    assert all(F(d) < 0 for d in even.values())
    for cut, ranks in sweep["ranks"].items():
        assert ranks == ([4, 4] if cut in even else [5, 6])
    assert len(sweep["joint_ranks"]) == 6
    assert all(ranks == [5, 5] for ranks in sweep["joint_ranks"].values())
