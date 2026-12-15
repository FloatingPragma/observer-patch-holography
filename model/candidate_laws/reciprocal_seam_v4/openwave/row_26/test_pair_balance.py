"""Reproduce on the native sector and verify equal-sector and tangent claims."""

from itertools import pairwise
import json
import numpy as np
import sympy as s

from ...dynamics import Sector
from . import pair_balance as m


def test_certificate():
    d = json.loads(m.OUT.read_bytes())
    assert json.loads(json.dumps(m.receipt())) == d
    assert [[row[0] for row in stop] for stop in d["stops"]] == [
        ["1/3"] * 5,
        ["2/3", "1/3", "5/6", "1/3", "2/3"],
        ["2/3", "13/24", "5/6", "13/24", "2/3"],
    ]


def test_native_basis():
    d = m.six_radii.chart()
    path = d["holders"]
    seq = np.argsort(d["priorities"])
    edges = list(pairwise(path))
    sector = Sector(
        [edges[j] for j in seq],
        dict(zip(path, m.WORDS[0], strict=True)),
        [d["field"][j] for j in seq],
    )
    assert [set(seq[list(h)]) for h in sector.layers] == [{1, 3}, {0, 2, 4}]
    k = [sector.owners.index(i) for i in path]
    perm = [m.WORDS.index(tuple(w[i] for i in k)) for w in sector.words]
    assert sorted(perm) == list(range(90))
    v, g, ps = m.panel()
    a, b = [m.step(ps[i::2]) for i in [1, 0]]
    for n, t in enumerate([a, b * a, a * b * a], 1):
        for j in range(5):
            x = np.array(v[:, j], complex).ravel()[perm] / 6
            y = np.array(v * t[:, j], complex).ravel()[perm] / 6
            np.testing.assert_allclose(
                sector.evolve(n, x), np.exp(-1j * 31 * n / 108) * y, atol=2e-13, rtol=0
            )


def test_odd_on_other_side_and_nonzero_derivative():
    v, _, ps = m.panel()
    for i, p in enumerate(ps):
        other = sorted(set(range(6)) - {i, i + 1})
        total = sum(
            ((v - m.swap(v, lhs, r)) / 2 for lhs, r in m.combinations(other, 2)),
            s.zeros(*v.shape),
        )
        assert total == v * (3 * s.eye(5) + p)
    x = m.initial(m.ALT)
    u = s.Symbol("u", real=True)
    prob = m.frequency(x + u * (x - m.swap(x, 2, 3)) / 2, 2, 3)
    assert s.cancel(prob - (1 + u) ** 2 / (2 + (1 + u) ** 2)) == 0
    assert prob.diff(u).subs(u, 0) == s.Rational(4, 9)
    h = -prob * s.log(prob) - (1 - prob) * s.log(1 - prob)
    z = (1 - prob) * s.log(6) + prob * s.log(3)
    assert s.expand_log(h.diff(u).subs(u, 0)) == 4 * s.log(2) / 9
    assert s.simplify((h + z).diff(u).subs(u, 0)) == 0
