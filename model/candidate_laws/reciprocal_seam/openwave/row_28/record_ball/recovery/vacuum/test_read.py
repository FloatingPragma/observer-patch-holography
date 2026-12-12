"""Independent checks on the tetrahedron, null focusing and finite colour reports."""

from itertools import combinations
import json
from math import log

import numpy as np
import sympy as sp

from . import read


def test_records_and_clock_ratios():
    saved = json.loads((read.HERE / "record.json").read_bytes())
    assert read.read() == saved
    for key, loss in (("centre_all_positive", 1 / 2), ("centre_two_reversed", 1 / 8)):
        for n, r in enumerate(saved[key], 1):
            p = (1 - loss) ** n
            for t in r["transitions"].values():
                assert abs(t["to_reference"] - p * t["from_reference"]) < 1e-10
                assert abs(t["gap"] + log(p)) < 1e-10
            for w in r["rejected"]:
                assert abs(w - (1 - loss) ** (n - 1) * loss / 3) < 1e-10
    for sheet in ("start", "end"):
        rows = saved[sheet]["directions"]
        values = [(1 - np.dot(r["x"], r["x"])) / r["hand"] ** 2 for r in rows]
        np.testing.assert_allclose(values, np.ones(4), atol=1e-9, rtol=0)
        assert all(r["erased"] == 0 for r in rows)
        assert (
            abs(saved[sheet]["j_reference"] - 2 * saved[sheet]["active_fraction"] / 3)
            < 1e-10
        )


def test_four_directions():
    n = sp.Matrix(read.DIRS)
    assert n.T * sp.ones(4, 1) == sp.zeros(3, 1) and n.rank() == 3
    assert n * n.T == 4 * sp.eye(4) - sp.ones(4)
    for row in range(4):
        assert -n.row(row) == sum(
            (n.row(i) for i in range(4) if i != row), sp.zeros(1, 3)
        )
    # With three probes a nonzero affine perturbation preserves all
    # readings on a plane through the centre. A fourth resolves it.
    assert all(1 + x[2] / 4 == 1 for x in ((1, 0, 0), (0, 1, 0), (-1, -1, 0)))
    assert all(1 + x[2] / 4 != 1 for x in read.DIRS)


def test_null_focus_and_curvature():
    # Compute the full Ricci tensor at a point from the conformal Christoffels.
    s = (-1, 1, 1, 1)
    f = sp.symbols("F", positive=True)
    p = sp.symbols("p:4")
    h = sp.Matrix(4, 4, lambda i, j: sp.Symbol(f"H{min(i, j)}{max(i, j)}"))

    def numerator(a, b, c, v):
        return (
            -int(a == b) * v[c] - int(a == c) * v[b] + s[a] * s[b] * int(b == c) * v[a]
        )

    def gamma(a, b, c):
        return numerator(a, b, c, p) / f

    def derivative(a, b, c, d):
        return numerator(a, b, c, h[:, d]) / f - gamma(a, b, c) * p[d] / f

    trace = sum(s[i] * h[i, i] for i in range(4))
    norm = sum(s[i] * p[i] ** 2 for i in range(4))
    for i, j in combinations(range(4), 2):
        assert h[i, j] == h[j, i]
    for i in range(4):
        for j in range(4):
            rij = sum(
                derivative(a, i, j, a)
                - derivative(a, i, a, j)
                + sum(
                    gamma(a, a, b) * gamma(b, i, j) - gamma(a, j, b) * gamma(b, i, a)
                    for b in range(4)
                )
                for a in range(4)
            )
            formula = 2 * h[i, j] / f + (trace / f - 3 * norm / f**2) * s[i] * int(
                i == j
            )
            assert sp.expand(rij - formula) == 0
    # Along arbitrary straight lines (1,n) the perspective identity holds.
    u, t = sp.symbols("u t", positive=True)
    x = sp.Matrix(sp.symbols("x:3"))
    n = sp.Matrix(sp.symbols("n:3"))
    z = (u * x + t * n) / (u + t)
    a = h[1:, 1:]
    test = (u + t) * ((z.T * a * z)[0] / 2 + (sp.Matrix(p[1:]).T * z)[0] + 1)
    assert sp.expand(test.diff(t, 2).subs(t, 0) - ((n - x).T * a * (n - x))[0] / u) == 0


def test_flat_and_precision_controls():
    # Positive affine factor on this tetrahedron. Unit gradient has flat curvature.
    points = np.array(read.DIRS) * 3 / (5 * np.sqrt(3))
    f = 1 + points[:, 0]
    assert np.min(f) > 0
    assert abs(f.mean() - 1) < 1e-14 and abs((f * f).mean() - 1.12) < 1e-14
    # Small value error does not bound pointwise curvature at the centre.
    eps = 1e-5
    width = 1e-9
    g = 1 + eps * (np.sqrt((points * points).sum(axis=1) + width**2) - width)
    assert (g * g).mean() < 1.000013 and eps / width > 9999
