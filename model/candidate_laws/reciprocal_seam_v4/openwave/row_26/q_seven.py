"""Sharp scalar AB pulse cost from signed field responses."""

import json
from collections import defaultdict
from fractions import Fraction as F
from itertools import pairwise, product
from math import lcm
from pathlib import Path

from flint import arb, arb_mat, ctx, fmpq, fmpq_mat, fmpq_poly, fmpz_mat

from . import q_action as qa
from . import q_release as q

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**14


def readings():
    p, h, s, ids = q.apparatus()
    edge = s.edges[1]
    g = p.chart
    start = q.sharp(h, s, ids[0], False)
    # A walk of length at most seven stays within three steps of an end.
    faces = {g.index[d] for d, v in start.items() if v} | {
        g.index[edge],
        g.index[edge[::-1]],
    }
    for _ in range(3):
        faces |= {g.index[v, u] for i in faces for u, v in g.boundary[i]}

    def trial(angle):
        z = [F()] * len(g.area)
        for dart, sign in ((edge, -1), (edge[::-1], 1)):
            i = g.index[dart]
            z[i] = sign * angle * 18 / (3 * g.area[i])
        r = []
        state = (start, z)
        for _ in range(8):
            state = q.fb.step(g, state)
            r.append(state[0][edge])
        return r

    lo, hi = map(trial, (-qa.PHASE, qa.PHASE))
    k = [(a - b) / (2 * qa.PHASE) for a, b in zip(lo, hi, strict=True)]
    return p.faces["runs"]["level202-r3000"], edge, lo, hi, k


def ninth():
    # Only the difference is needed. Both ends are AB, so four layers suffice.
    p, _, s, _ = q.apparatus()
    g = p.chart
    d = s.edges[1]
    faces = {g.index[d], g.index[d[::-1]]}
    for _ in range(4):
        faces |= {g.index[v, u] for i in faces for u, v in g.boundary[i]}
    z = [F()] * len(g.area)
    for edge, sign in ((d, 1), (d[::-1], -1)):
        i = g.index[edge]
        z[i] = F(6 * sign, g.area[i])
    state = (defaultdict(F), z)
    for _ in range(9):
        state = q.fb.step(g, state)
    return state[0][d]


def transform(n):
    # x sin(j theta) = 2 sin(j theta) - sin((j+1) theta) - sin((j-1) theta)
    t = [[1] + [0] * (n - 1)]
    for _ in range(n - 1):
        v = [0, *t[-1], 0]
        t.append([2 * v[j] - v[j - 1] - v[j + 1] for j in range(1, n + 1)])
    return t


def roots(poly):
    out = []
    for i in range(100):
        lo, r = fmpq(i, 50), fmpq(i + 1, 50)
        if poly(lo) * poly(r) >= 0:
            continue
        for _ in range(155):
            m = (lo + r) / 2
            if poly(lo) * poly(m) < 0:
                r = m
            else:
                lo = m
        assert poly(lo) * poly(r) < 0 and 0 < lo < r < 2
        out.append(arb(lo).union(arb(r)))
    assert len(out) == poly.degree()
    return out


def lower(x):
    # Integer n certifies n/UNIT < x < (n+1)/UNIT.
    n = int((UNIT * x).floor().unique_fmpz())
    assert UNIT * x > n and UNIT * x < n + 1
    return n


def certificate(k):
    n = len(k)
    r, s = divmod(n, 2)
    T = transform(n)
    mu = [
        sum(a * fmpq(b.numerator, b.denominator) for a, b in zip(row, k, strict=True))
        for row in T
    ]
    A = fmpq_mat([mu[i + s : i + s + r] for i in range(r)])
    coeff = A.solve(fmpq_mat([[-v] for v in mu[r + s :]])).entries()
    poly = fmpq_poly(coeff + [1])
    with ctx.workprec(224):
        b = roots(poly)
        nodes = [arb(0)] * s + b
        mass = (
            arb_mat([[z**i for z in nodes] for i in range(len(nodes))])
            .solve(arb_mat([[arb(x)] for x in mu[: len(nodes)]]))
            .entries()
        )
        assert all(v > 0 for v in mass)
        for j, x in enumerate(mu):
            assert sum(v * z**j for v, z in zip(mass, nodes, strict=True)).contains(
                arb(x)
            )
        # Hermite polynomial in x, then its sine coefficients at lags 1..n.
        H = [[1] + [0] * (n - 1)] * s
        val = [[1]] * s
        values = [arb(1)] * s
        for x in b:
            y = x * (1 - x / 4)
            f = (1 - x / 2).acos() / y.sqrt()
            values.append(f)
            H.extend(
                [
                    [x**j for j in range(n)],
                    [0] + [j * x ** (j - 1) for j in range(1, n)],
                ]
            )
            val.extend([[f], [(1 - (1 - x / 2) * f) / (2 * y)]])
        dual = arb_mat(T).transpose() * arb_mat(H).solve(arb_mat(val))
        cost = sum(v * f for v, f in zip(mass, values, strict=True))
        check = sum(
            c * arb(fmpq(x.numerator, x.denominator))
            for c, x in zip(dual.entries(), k, strict=True)
        )
        assert lower(cost) == lower(check)
        result = {
            "moments": list(map(str, mu)),
            "monic_low_first": list(map(str, coeff + [1])),
            "positive_nodes": list(map(lower, b)),
            "masses": list(map(lower, mass)),
            "dual": list(map(lower, dual.entries())),
            "gain": lower(sum(abs(v) for v in dual.entries())),
            "cost": lower(cost),
        }
        last = -sum(c * x for c, x in zip(coeff, mu[r + s :], strict=True))
        row = transform(n + 1)[-1]
        result["limiting_next"] = str(
            (F(str(last)) - sum(a * b for a, b in zip(row[:-1], k, strict=True)))
            * row[-1]
        )
        return result


def stability(k):
    """Enclose the smallest common signed-mean error permitting four nodes."""
    lo, hi = F(904458, 10**15), F(904460, 10**15)
    den = lcm(*(x.denominator for x in k), lo.denominator, hi.denominator)
    T = transform(9)

    def moments(eps, signs):
        z = [int(den * (v + 6 * eps * t)) for v, t in zip(k, signs, strict=True)]
        return [sum(a * b for a, b in zip(row, z, strict=True)) for row in T]

    def minor(v, n):
        return int(fmpz_mat([v[i : i + n] for i in range(n)]).det())

    def positive(v, n):
        return all(minor(v, j) > 0 for j in range(1, n + 1))

    for signs in product((-1, 1), repeat=9):
        assert positive(moments(lo, signs), 5)
    # Alternating errors cross the rank boundary inside (lo,hi).
    for eps in (lo, hi):
        v = moments(eps, [-1, 1] * 4 + [-1])
        assert positive(v[1:], 4)
        assert positive([2 * a - b for a, b in pairwise(v)], 4)
        assert (1 if eps == lo else -1) * minor(v, 5) > 0
    return [lo, hi]


def report():
    manifest, edge, lo, hi, k = readings()
    seven, eight = certificate(k[:7]), certificate(k)
    held = ninth()
    return {
        "manifest": manifest,
        "AB": edge,
        "phase": qa.PHASE,
        "negative": lo,
        "positive": hi,
        "K": k,
        "unit": UNIT,
        "seven": seven,
        "eight": eight,
        "ninth": held,
        "nine": certificate(k + [held]),
        "signed_error_threshold": stability(k + [held]),
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, default=str) + "\n")
