"""Certify a common normalized survey of the strongest observed contrast."""

from functools import lru_cache
from itertools import combinations
import sympy as sp

x, t = sp.symbols("x t")


def bounds(poly, interval):
    # Horner interval evaluation with exact rational endpoints
    a = b = 0
    u, v = interval
    for c in poly.all_coeffs():
        values = (a * u, a * v, b * u, b * v)
        a, b = min(values) + c, max(values) + c
    return a, b


def spectrum(d, *, other=False):
    D = sp.Matrix(d)
    m, n = D.shape
    weights = D * sp.ones(n, 1)
    C = n * D * D.T - weights * weights.T
    pol = sp.Poly(C.charpoly(x).as_expr(), x, domain=sp.QQ)
    roots = pol.intervals(eps=sp.Rational(1, 10**40))
    assert sum(k for _, k in roots) == m
    # One zero eigenvalue gives centred rank m - 1 before any selection.
    assert roots[0] == ((0, 0), 1)
    interval, rank = roots[-1]
    assert interval[0] > roots[-2][0][1] and interval[0] > 0
    if other:
        assert n == 20
        interval, rank = roots[1]
    factors = [p for p, k in pol.factor_list()[1] if p.count_roots(*interval) == 1]
    assert len(factors) == 1
    f = factors[0].set_domain(sp.QQ)
    smooth = pol.sqf_part()
    assert bounds(smooth.diff(), interval)[0] > 0
    powers = [sp.eye(m)]
    for _ in range(smooth.degree() - 1):
        powers.append(C * powers[-1])

    # Divide the square-free polynomial by X minus the selected root.
    quotient = []
    acc = sp.Poly(0, x, domain=sp.QQ)
    for coeff in smooth.all_coeffs()[:-1]:
        acc = (acc * x + coeff).rem(f)
        quotient.append(acc)

    assert (acc * x + smooth.nth(0)).rem(f).is_zero
    quotient.reverse()

    @lru_cache(None)
    def score(coefs):
        return sum(
            (a * p for a, p in zip(coefs, quotient, strict=True)),
            sp.Poly(0, x, domain=sp.QQ),
        )

    def entry(i, j):
        return score(tuple(p[i, j] for p in powers))

    @lru_cache(None)
    def exact(a, b, c):
        assert bounds(b, interval)[0] > 0 and bounds(c, interval)[0] > 0
        if a.is_zero:
            return 0
        alo, ahi = bounds(a, interval)
        assert alo > 0 or ahi < 0
        sign = 1 if alo > 0 else -1
        sq = (a * a * (b * c).invert(f)).rem(f)
        if sq.degree() <= 0:
            return sign, sp.Rational(sq.nth(0))
        minimal = (
            sp.Poly(sp.resultant(f.as_expr(), t - sq.as_expr(), x), t, domain=sp.QQ)
            .sqf_part()
            .monic()
        )
        lo, hi = bounds(sq, interval)
        possibles = minimal.intervals(eps=sp.Rational(1, 10**18))
        identified = [
            i for i, ((u, v), _) in enumerate(possibles) if max(u, lo) <= min(v, hi)
        ]
        assert len(identified) == 1
        return sign, tuple(minimal.all_coeffs()), identified[0]

    gram = [
        [exact(entry(i, j), entry(i, i), entry(j, j)) for j in range(m)]
        for i in range(m)
    ]
    assert all(
        gram[i][i] == (1, 1) and row.count((-1, 1)) == 1 for i, row in enumerate(gram)
    )
    # Ratios of diagonal entries do not need the common derivative.
    diagonal = [bounds(entry(i, i), interval) for i in range(m)]
    return rank, gram, diagonal, interval, roots[-2][0]


def anchors(gram, rows):
    # Opposite rows cancel. The first difference is the mean minus the reference.
    poles = [i for i, row in enumerate(rows) if sum(row) == 5]
    assert len(poles) == 12
    c2 = sp.Rational(1, 5)
    for r in poles:
        candidates = [i for i in poles if gram[r][i] == (-1, c2)]
        assert len(candidates) == 5
        choices = [
            (b, j) for b, j in combinations(candidates, 2) if gram[b][j] == (-1, c2)
        ]
        assert len(choices) == 5
    return poles
