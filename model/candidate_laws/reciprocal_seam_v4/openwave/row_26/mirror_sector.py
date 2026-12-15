"""Mirror parity, stationary colour singlets and independent triple cuts."""

import json
from itertools import combinations, product
from pathlib import Path

import sympy as s

from . import pair_balance as pair

OUT = Path(__file__).with_suffix(".json")
EYE = s.eye(5)
PAIRS = tuple(combinations(range(6), 2))
CUTS = tuple((0, i, j) for i, j in combinations(range(1, 6), 2))
MIRROR = ((0, 5), (1, 4), (2, 3))


def maps():
    v, g, _ = pair.panel()
    left = g.inv() * v.T
    odds = {e: (EYE - left * pair.swap(v, *e)) / 2 for e in PAIRS}
    dets = {}
    for cut in CUTS:
        x = left * pair.initial(cut)
        assert x.T * g * x == s.Matrix([[36]])
        dets[cut] = x * x.T * g / 36
    return v, g, odds, dets


def sectors(odds):
    bank = {}
    for bits in product((0, 1), repeat=3):
        proj = EYE
        for e, bit in zip(MIRROR, bits, strict=True):
            proj = proj * (odds[e] if bit else EYE - odds[e])
        key = "".join(map(str, bits))
        assert proj * proj == proj
        if proj.trace():
            bank[key] = proj
    return bank


def stationary(odds):
    def ad(m):
        return s.kronecker_product(m, EYE) - s.kronecker_product(EYE, m.T)

    # Active sums have integer spectra in [0,3], so their turns separate them.
    p = [odds[i, i + 1] for i in range(5)]
    a, b = sum(p[1::2], s.zeros(5)), sum(p[::2], s.zeros(5))
    return 25 - ad(a).col_join(ad(b)).rank()


def launches(odds):
    signs = sectors(odds)
    z = signs["111"]
    two = signs["011"] + signs["101"]
    low = 2 * (two - two * odds[0, 1] * two)
    assert low * low == low and low.trace() == 1
    return {
        "selected": (EYE + 12 * z) / 17,
        "mixed_singlet": EYE / 5,
        "even_average": (EYE - z) / 4,
        "sharp_bound": (2 * (EYE - signs["000"]) + 9 * z) / 17,
        "two_only": (2 * signs["000"] + 15 * low) / 17,
    }


def name(cut):
    return "".join(map(str, cut))


def sweep(g, odds):
    """Flat equal-colour constraints on the time average before A."""
    p = [odds[i, i + 1] for i in range(5)]
    f = pair.canon(pair.step(p[::2]) * pair.step(p[1::2]))
    x = s.Symbol("x")
    char = (x - s.I) * (4 * x**4 - x**3 - x + 4) / 4
    assert s.expand(f.charpoly(x).as_expr() - char) == 0
    assert s.discriminant(char, x) != 0
    z = sectors(odds)["111"]
    assert pair.canon(f * z) == s.I * z
    # Hermitian basis of the simple-spectrum sweep commutant.
    basis = [EYE]
    for u in (f, pair.canon(f * f)):
        adj = pair.canon(g.inv() * u.H * g)
        basis.extend([pair.canon((u + adj) / 2), pair.canon((u - adj) / (2 * s.I))])

    def row(op, val):
        return s.Matrix([[*(s.expand((op * h).trace()) for h in basis), val]])

    def density(coeff):
        return pair.canon(
            sum((a * h for a, h in zip(coeff, basis, strict=True)), s.zeros(5))
        )

    tests = {}
    for c in CUTS:
        edges = [e for e in PAIRS if (e[0] in c) == (e[1] in c)]
        tests[c] = s.Matrix.vstack(
            row(EYE, 1), *(row(odds[e], s.Rational(9, 17)) for e in edges)
        )

    def ranks(a):
        return [a[:, :5].rank(), a.rank()]

    trans = [c for c in CUTS if all(len(set(c) & set(e)) == 1 for e in MIRROR)]
    determinants = {}
    for c in trans:
        a = tests[c].col_join(row(z, 0))
        assert ranks(a) == [5, 5]
        rho = density(a.rref()[0][:5, 5])
        determinants[name(c)] = str(s.factor((rho + z).det(method="domain-ge")))
    joint = {}
    for c, d in combinations(trans, 2):
        a = tests[c].col_join(tests[d])
        joint[name(c) + "/" + name(d)] = ranks(a)
        assert density(a.rref()[0][:5, 5]) == (EYE + 12 * z) / 17
    return {
        "ranks": {name(c): ranks(a) for c, a in tests.items()},
        "joint_ranks": joint,
        "even_determinant_with_Z": determinants,
    }


def report():
    _, g, odds, dets = maps()
    signs = sectors(odds)
    z = signs["111"]
    return {
        "chart": pair.six_radii.chart(),
        "commutant_dimension": stationary(odds),
        "mirror_pairs": [name(e) for e in MIRROR],
        "mirror_sector_ranks": {k: int(x.trace()) for k, x in signs.items()},
        "pre_A_sweep": sweep(g, odds),
        "mirror_odd_on_products": {
            name(k): str((z * d).trace()) for k, d in dets.items()
        },
        "preparations": {
            key: {
                "mirror_odd": str((rho * z).trace()),
                "pair_odd": {name(e): str((rho * p).trace()) for e, p in odds.items()},
                "triple_determinant": {
                    name(c): str((rho * d).trace()) for c, d in dets.items()
                },
            }
            for key, rho in launches(odds).items()
        },
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
