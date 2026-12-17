"""Exact survey of the vacancy witness, its finite memory test and contact score."""

from collections import Counter
from fractions import Fraction

import sympy as sp

from . import vacancy as v


def guarded():
    """Use just opening loads, enrolled local orders and post-pass double reports."""
    homes, edges = v.read()
    names = sorted(homes)
    index = names.index
    weights = Counter({tuple(bytes.fromhex(homes[x][3])[0] for x in names): 1})
    for _, i, j in edges:
        later = Counter()
        a, b = index(i), index(j)
        for word, mass in weights.items():
            total = word[a] + word[b]
            for toss in (0, 1):
                out = list(word)
                out[a] = (total + toss) // 2
                out[b] = total - out[a]
                later[tuple(out)] += mass
        weights = later
    accepted = Counter()
    for word, mass in weights.items():
        if all(word[index(x)] == 2 for x in v.WALLS):
            accepted[tuple(word[index(x)] for x in v.LINE)] += mass
    assert len(edges) == 14 and sum(weights.values()) == 16384
    assert accepted == {(1, 1, 0): 192, (1, 0, 1): 192}
    return Fraction(sum(accepted.values()), 16384)


def operators():
    """Construct from two successive swaps, in L,C,R order of the empty home."""
    unit = sp.eye(3)

    def first(i):
        swap = unit.copy()
        swap.row_swap(i, i + 1)
        odd = (unit - swap) / 2
        return unit - (1 + sp.I) * odd, odd

    a, p = first(0)
    b, q = first(1)
    f = sp.expand(b * a)
    price = sp.expand(p + a.H * q * a)
    return f, price


def audit():
    success = guarded()
    f, g = operators()
    z = sp.Symbol("z")
    assert (
        sp.expand(f.charpoly(z).as_expr() - (z - 1) * (z**2 + 3 * sp.I * z / 2 - 1))
        == 0
    )
    poly = (4 * z**4 + z**2 + 4) * (4 * z**2 - z + 4) * (1 + z)
    weights = sp.Poly(poly, z).all_coeffs()
    assert min(weights) > 0 and sum(weights) == 126

    def mean(effect):
        out = sp.zeros(3)
        for c in weights:
            out += c * effect
            effect = sp.expand(f.H * effect * f)
        out = sp.expand(out / 126)
        assert sp.expand(f.H * out * f) == out
        return out

    left = sp.diag(1, 0, 0)
    rho = (sp.eye(3) - left) / 2
    filtered = mean(left)
    assert filtered == mean(sp.diag(0, 0, 1))
    assert mean(g) + 3 * filtered + sp.ones(3) / 3 == 2 * sp.eye(3)
    assert sp.trace(filtered * rho) == sp.Rational(20, 63)
    assert sp.trace(mean(g) * rho) == sp.Rational(5, 7)
    rates = []
    for n in range(13):
        rates.append(rho[0, 0])
        assert rates[-1] == sp.Rational(v.vacancy(n))
        rho = sp.expand(f * rho * f.H)
    h = sp.Matrix(7, 7, lambda i, j: rates[i + j])
    norm = max(sum(abs(x) for x in row) for row in h.inv().tolist())
    assert h.det() == sp.Rational(-2657205, 4294967296) and norm == sp.Rational(
        7789, 360
    )
    assert 7 * norm * sp.Rational(66, 10000) < 1
    return {
        "pass": success,
        "eight_weights": weights,
        "rank": h.rank(),
        "inverse_norm": norm,
    }


if __name__ == "__main__":
    print(audit())
