"""Pair entropy on the six-holder colour singlets, in an integer tensor basis."""

from itertools import combinations, permutations
import json
from pathlib import Path

import sympy as s

from . import six_radii

OUT = Path(__file__).with_suffix(".json")
WORDS = sorted(set(permutations((1, 1, 2, 2, 3, 3))))
ALT = (0, 2, 4)


def det(word, sites):
    a, b, c = (word[k] for k in sorted(sites))
    return (b - a) * (c - b) * (c - a) // 2


def initial(sites):
    return s.Matrix([det(w, sites) * det(w, set(range(6)) - set(sites)) for w in WORDS])


def swap(v, i, j):
    dest = []
    for w in WORDS:
        a = list(w)
        a[i], a[j] = a[j], a[i]
        dest.append(WORDS.index(tuple(a)))
    return v[dest, :]


def panel():
    tensors = s.Matrix.hstack(*(initial((0, *t)) for t in combinations(range(1, 6), 2)))
    cols = tensors.rref()[1]
    assert len(cols) == 5
    v = tensors[:, cols]
    g = v.T * v
    left = g.inv() * v.T
    ps = []
    for i in range(5):
        odd = (v - swap(v, i, i + 1)) / 2
        p = left * odd
        assert v * p == odd and p * p == p and g * p == p.T * g
        ps.append(p)
    return v, g, ps


def canon(m):
    return m.applyfunc(s.expand)


def step(ps):
    a = s.eye(5)
    for p in ps:
        a = canon((s.eye(5) - (1 + s.I) * p) * a)
    return a


def frequency(v, i, j):
    w = v - swap(v, i, j)
    return s.simplify(w.dot(w, hermitian=True) / (4 * v.dot(v, hermitian=True)))


def read(v):
    rows = []
    for i in range(5):
        p = frequency(v, i, i + 1)
        equal = s.simplify(
            sum(
                s.expand(abs(v[k]) ** 2)
                for k, w in enumerate(WORDS)
                if w[i] == w[i + 1]
            )
            / v.dot(v, hermitian=True)
        )
        other = sorted(set(range(6)) - {i, i + 1})
        total = sum(frequency(v, lhs, r) for lhs, r in combinations(other, 2))
        assert s.simplify(total - 3 - p) == 0 and s.simplify(1 - 2 * equal - p) == 0
        rows.append([str(p), str(equal), str(total)])
    return rows


def certificate(g, ps):
    a, b = step(ps[1::2]), step(ps[::2])
    assert canon(a.H * g * a) == canon(b.H * g * b) == g
    f = canon(b * a)

    def pull(u, k):
        return canon(g.inv() * u.H * g * k * u)

    sa = ps[1] + ps[3]
    sb = ps[0] + ps[2] + ps[4]
    four = sa + ps[2] + pull(a, ps[2])
    seven = sa + pull(a, sb) + pull(f, sa)
    factors = []
    x = s.Symbol("x")
    for h, target in [
        (four, (x - 3) * (2 * x - 3) * (2 * x - 5) * (2 * x**2 - 10 * x + 11) / 8),
        (seven, (x - 3) ** 2 * (x - 4) * (x - 5) * (x - 6)),
    ]:
        assert g * h == h.H * g
        p = h.charpoly(x).as_expr()
        assert s.expand(p - target) == 0
        factors.append(str(s.factor(p)))
    return factors


def receipt():
    chart = six_radii.chart()
    assert chart == json.loads(six_radii.OUT.read_bytes())["chart"]
    v, g, ps = panel()
    ket = initial(ALT)
    y = g.inv() * v.T * ket
    assert v * y == ket
    stops = []
    for layer in ([], ps[1::2], ps[::2]):
        y = canon(step(layer) * y)
        stops.append(read(canon(v * y)))
    return dict(
        chart=chart,
        determinant_sites=ALT,
        columns=["odd", "equal names", "exterior odd sum"],
        stops=stops,
        characteristic_polynomials=certificate(g, ps),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(receipt(), indent=2) + "\n")
