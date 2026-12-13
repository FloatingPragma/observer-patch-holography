"""Check matched translations, the adverse stop and the exact recapture ratio."""

import json
from pathlib import Path

import numpy as np
import sympy as sp

from ...runner import check
from . import retention_sign as r


DATA = json.loads(Path(r.__file__).with_suffix(".json").read_bytes())


def test_replay():
    check(r.read(), DATA)
    assert DATA["layers"] == [[8, 4, 0], [9, 3, 7, 1], [6, 10, 2], [5]]
    assert DATA["bonds"] == [3, 4, 5, 6]
    data, spaces, ids = r.e.m.sector(12)
    assert np.array_equal(spaces[-1] - spaces[0], np.full(10, 2))
    for shift, base in [(0, 0), (-1, 2)]:
        for k, companion in enumerate((4, 5)):
            w = data[0][ids[shift, k]].reshape(81, 12)
            ten = w[:, base : base + 10]
            assert np.all(ten[:, -1] == companion)
            assert np.all((ten[:, :9].reshape(-1, 3) == 1).sum(1) == 2)


def test_displaced_controls():
    def above(v, bound):
        r.e.certify(v.tolist(), bound)

    for i, label in enumerate(("N", "P")):
        sl = slice(3 * i, 3 * (i + 1))
        row = DATA["trials"]["40"]
        w = [np.array(row[label + "_" + name]) for name in ("outer", "three")]
        a, b = [reconstruct(x)[sl, sl] for x in w]
        for m, n in [
            (a, [69000, 116000]),
            (b, [40000, 71000]),
            (100 * b - 53 * a, [200000, 620000]),
        ]:
            h = m - 2 * n[i] * sp.eye(3)
            assert all(h[:j, :j].det() > 0 for j in range(1, 4))
        row = DATA["trials"]["36"]
        if label == "P":
            a, b = [
                reconstruct(row[label + "_" + name])[sl, sl]
                for name in ("outer", "three")
            ]
            assert (2 * b - a).det() < 0
    # Sharp terminal class kept, but no requirement that it equal a source class.
    a, b = [
        sum(np.array(DATA["trials"]["40"][label + "_" + name]) for label in ("N", "P"))
        for name in ("outer", "three")
    ]
    above(2 * b - a, 4500)


def reconstruct(bank):
    from itertools import combinations

    v = list(map(int, bank))
    m = sp.diag(*[2 * x for x in v[:6]])
    for k, (i, j) in enumerate(combinations(range(6), 2)):
        midpoint = v[i] + v[j]
        m[i, j] = 2 * v[6 + 2 * k] - midpoint + sp.I * (midpoint - 2 * v[7 + 2 * k])
        m[j, i] = sp.conjugate(m[i, j])
    return m


def test_reset():
    from itertools import permutations
    from ...research.repair_geometry.colour import determinant

    # Label order is by positive rank. Work with the integer tensor 6D.
    names = sorted(set(permutations([0, 0, 1, 1, 2, 2])))
    d = sp.Matrix([determinant(x[:3]) * determinant(x[3:]) for x in names])
    assert d.dot(d) == 36

    def swap(x, k):
        return x[
            [names.index(t[:k] + t[k : k + 2][::-1] + t[k + 2 :]) for t in names], :
        ]

    def odd(x, k):
        return (x - swap(x, k)) / 2

    def turn(x, k):
        return x - (1 + sp.I) * odd(x, k)

    def mass(x):
        return sp.simplify((x.conjugate().T @ x)[0] / 36)

    z = turn(turn(d, 2), 1)
    z = odd(odd(z, 0), 4)
    assert mass(z) == sp.Rational(5, 6)
    assert mass(odd(z, 2)) == sp.Rational(2, 3)
    assert mass(odd(d, 2)) == sp.Rational(1, 3)
    y = DATA["control"]
    assert np.min(y["launch_probability"]) > 5e-7
    assert np.min(y["all_three"]) > 1e-5
    np.testing.assert_allclose(
        np.divide(y["all_three"], y["outer"]), 0.8, atol=1e-13, rtol=0
    )
    np.testing.assert_allclose(
        np.divide(y["outer"], y["reset_outer"]), 5 / 6, atol=1e-13, rtol=0
    )
    np.testing.assert_allclose(
        np.divide(y["reset_three"], y["reset_outer"]), 1 / 3, atol=1e-13, rtol=0
    )
