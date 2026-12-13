"""Check which distant comparisons constrain the additive price on this exact chart."""

from collections import Counter
from math import comb

import sympy as sp

from ...research.free_records.box import cli
from ...source import check_chart
from .patch import PATCH
from .reach import matrices

SCALE = 976140
PRIME = 331
HOME = ((6, 20), (0, 3))


def polynomial(chart):
    c = sp.zeros(len(chart.seams), chart.faces)
    for j, face in enumerate(chart.curl):
        for i, sign in face.items():
            c[i, j] = sign
    w = sp.diag(*[sp.Rational(SCALE, 9) / a for a in chart.areas])
    f = (w * c.T * c).charpoly().as_poly()
    assert f.domain == sp.ZZ and f.degree() == 27
    x = f.gens[0]
    f = f.exquo(sp.Poly(x, x))
    assert f.degree() == 26 and f.TC() and f.LC() == 1
    reduced = f.set_modulus(PRIME)
    assert sp.isprime(PRIME) and reduced.is_irreducible
    return [int(x) % PRIME for x in reduced.all_coeffs()]


def first_crossings(chart, k):
    # Integer powers, no rounding of either a zero or a small coefficient.
    a = k * SCALE
    assert a.applyfunc(sp.floor) == a
    live = [i for i in range(a.rows) if a[i, i]]
    remaining = {(i, j) for i in live for j in live if i != j}
    reports = {}
    count = Counter()
    z = sp.eye(a.rows)
    for d in range(1, 27):
        z = z * a
        found = {(i, j) for i, j in remaining if z[i, j]}
        count[d] = len(found)
        for r in HOME:
            for b in PATCH:
                i, j = chart.index[r], chart.index[b]
                if (i, j) in found:
                    h = z[i, j] / SCALE**d
                    coefficient = h / (-2) ** d
                    reports[r, b] = dict(
                        reader=list(r),
                        source=list(b),
                        distance=d,
                        power=str(h),
                        first=str(coefficient),
                        free=str(2 * coefficient),
                    )
        remaining -= found
        if not remaining:
            break
    assert not remaining and len(reports) == 4
    return dict(
        live=len(live),
        bridges=[list(s) for i, s in enumerate(chart.seams) if i not in live],
        counts=[count[i] for i in range(1, d + 1)],
        cases=list(reports.values()),
    )


def leading():
    # Top-left blocks of the n-th commutator and its once-advanced comparison.
    x = sp.Symbol("k")
    g = x - x**2 / 4
    a, m = sp.Matrix([[-x / 2, 1], [-x, x / 2]]), sp.Matrix([[1 - x, 1], [-x, 1]])
    assert (a * m - m * a).expand().is_zero_matrix
    assert (a * a + sp.eye(2) * g).expand().is_zero_matrix
    assert m == (1 - x / 2) * sp.eye(2) + a
    for n in range(27):
        u = (-g) ** (n // 2) * (-x / 2 if n % 2 else 1)
        v = (-g) ** (n // 2) * (x**2 / 2 - 3 * x / 2 if n % 2 else 1 - x)
        assert sp.Poly(u, x).LC() == sp.Rational(-1, 2) ** n
        assert sp.Poly(v, x).LC() == 2 * sp.Rational(-1, 2) ** (n + 1)
    return 26


def read(mounted=False):
    info = check_chart(mounted)
    c, _, k, _ = matrices()
    assert k.rows == 105
    result = first_crossings(c, k)
    assert sum(result["counts"]) == 2 * comb(101, 2)
    return dict(
        manifest=info["manifest_sha256"],
        scale=SCALE,
        prime=PRIME,
        polynomial=polynomial(c),
        degree_checked=leading(),
        **result,
    )


if __name__ == "__main__":
    cli(read, __file__)
