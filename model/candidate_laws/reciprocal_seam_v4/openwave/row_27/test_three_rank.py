"""Check the reciprocal-leg degeneracy and the restricted replacement search."""

from itertools import combinations
import json

import numpy as np
import sympy as sp

from . import three_rank as t


def test_checks_and_held_arrivals():
    actual = t.receipt()
    assert json.loads(json.dumps(actual)) == json.loads(t.OUT.read_text())
    assert actual["original"]["after_check"] == 5
    assert actual["replacement"]["after_check"] == 6
    assert actual["scalar"]["after_check"] == 3
    x, pairs = t.registration()
    raw = json.loads(t.homes.OUT.read_text())
    times = {}
    for i, j, u, v in raw["legs"]:
        for a, b, w in zip(pairs[i], pairs[j], (u, v), strict=True):
            assert times.setdefault(t.chord(a, b), w) == w
    for a, b, w, _ in actual["supplemental_taps"]:
        assert (a, b) not in times
        times[a, b] = w
    # Work directly on station tables, including coincident individual legs.
    q = np.array(
        [
            [
                sum(
                    times[t.chord(a, b)] ** 2
                    for a, b in zip(p, r, strict=True)
                    if a != b
                )
                if i != j and t.chord(i, j) in t.edges(t.BASE + t.NEW)
                else 0
                for j, r in enumerate(pairs)
            ]
            for i, p in enumerate(pairs)
        ]
    )
    np.testing.assert_array_equal(t.homes.curv.contrasts(q), raw["unit_speed_closures"])
    for a, b, p, h in t.BASE + t.NEW:
        for z, coeff in [(p, [1, -1, -1, 1]), (h, [-4, 1, 1, 2])]:
            assert np.all(np.array(coeff) @ x[[0, a, b, z]] == 0)
            d = q[np.ix_([0, a, b, z], [0, a, b, z])]
            if (a, b) == (8, 9):
                assert -(coeff @ d @ np.array(coeff)) // 2 == (3 if z == p else -5)


def test_minimal_one_replacement_preserving_scalar():
    x, pairs = t.registration()
    start = t.edges(t.BASE)
    legs = set(t.legs(pairs, start)[0])
    options = []
    for i, j in combinations(range(1, len(x)), 2):
        match = np.where(np.all(x == x[i] + x[j], axis=1))[0]
        other = np.where(np.all(-2 * x == x[i] + x[j], axis=1))[0]
        if len(match) != 1 or len(other) != 1:
            continue
        for k in (2, 4, 5):
            panel = t.BASE.copy()
            panel[k] = (i, j, int(match[0]), int(other[0]))
            if not t.wedge(x, [(a, b) for a, b, _, _ in panel]).det():
                continue
            es = t.edges(panel)
            keys, m = t.legs(pairs, es)
            comb = sp.Matrix([[row.get(e, 0) for e in es] for row in t.rows(panel)]) * m
            if comb.rank() - (comb[6:, :] + 2 * comb[:6, :]).rank() == 6:
                options.append((len(set(es) - set(start)), len(set(keys) - legs)))
    assert (
        options and min(a for a, _ in options) == 5 and min(b for _, b in options) == 6
    )


def test_full_chord_projection_and_constraints():
    x, pairs = t.registration()
    all_edges = list(combinations(range(17), 2))
    names, m = t.legs(pairs, all_edges)
    w = t.wedge(x, all_edges)
    c = sp.Matrix(t.compatibility(x, m, all_edges))
    assert c.rank() == 4
    ref = sp.Matrix([[0, 1, 1, 0, 0, 1], [0, 1, 1, 0, 0, -1]]).T
    assert c * ref == sp.zeros(4, 2)
    # Both coordinate projections produce a consistent value per leg.
    # Their plane determinants are wz ± wy, up to a common factor.
    for slot, sgn in enumerate((-1, 1)):
        plane = np.column_stack([x[:, 0], x[:, 1] + sgn * x[:, 2]])
        values = {}
        for i, r in enumerate(pairs):
            assert np.array_equal(values.setdefault(r[slot], plane[i]), plane[i])

        def square(a, b):
            if a not in values or b not in values:
                return 0
            v, u = values[a], values[b]
            return int(v[0] * u[1] - v[1] * u[0]) ** 2

        assert m * sp.Matrix([square(a, b) for a, b in names]) == w * ref[:, slot]


def test_repeat_identity_and_held_corner():
    x, pairs = t.registration()
    es = t.edges(t.BASE)
    _, m = t.legs(pairs, es)
    residual = sp.Matrix([[row.get(e, 0) for e in es] for row in t.rows(t.BASE)]) * m
    v = sp.Matrix([[1, -1, 0, 0, -1, 1]])
    assert (v * residual[:6, :]).is_zero_matrix and (v * residual[6:, :]).is_zero_matrix
    assert t.compatibility(x, m, es) == [[0, 0, 0, 1, -1, 0]]
    together = sorted(set(es) | set(t.edges(t.NEW)))
    assert t.compatibility(x, t.legs(pairs, together)[1], together) == [
        [0, 0, 0, 1, -1, 0]
    ]
    # Rank-one positive curvature in a plane that challenges the held law.
    k = sp.Matrix([1, 1, 0, 1, 0, 0])
    assert (v * t.wedge(x, t.homes.curv.PAIRS) * k)[0] / 16 == -2


def test_directional_metric_is_a_different_question():
    """A symmetric direction form has six columns, different from the wedge form."""

    def readings(q):
        x, y, z = q.T
        return sp.Matrix(np.stack([x * x, y * y, z * z, x * y, x * z, y * z], axis=1))

    data = t.homes.screen_inputs.read()
    sites, _ = t.homes.screen_area.lattice(data)
    points = dict(zip(data["ids"], sites, strict=True))
    rank = t.homes.field.rank_table()
    for i in (2388, 30, 1500, 3663, 2382, 2415):
        assert all(rank[mark] == 2 for mark in data["pairs"][data["ids"].index(i)])
    ordinary = np.stack([points[k] for k in t.homes.curv.PLUS])
    m = readings(ordinary)
    assert m.rank() == 5 and m * sp.Matrix([-3, -3, 2, 6, -1, -1]) == sp.zeros(6, 1)
    assert np.array_equal(points[2388], -points[30])
    assert readings(np.vstack([ordinary, points[2388]])).rank() == 6

    q, _ = t.registration()
    assert readings(q[5:11]).det() == -65536
    chosen = q[[p for _, _, p, _ in t.NEW]]
    assert readings(chosen).rank() == 5
    for a, b in [(1500, 3663), (2382, 2415)]:
        v = points[a] - points[2381]
        np.testing.assert_array_equal(v, points[2381] - points[b])
        assert readings(np.vstack([chosen, v])).rank() == 6
