"""Exact check of the area price over all common binary visibilities."""

from itertools import product

import json
from pathlib import Path

import sympy as sp

p, c, x, t = sp.symbols("p c x t", real=True)
axes = ((1, -1, 0, 0), (1, 1, -2, 0), (1, 1, 1, -3))


def scalar(g):
    words = []
    for w in product((-1, 1), repeat=4):
        a = sp.prod(1 + c * v for v in w[: 2 + g])
        b = sp.prod(1 + c * v for v in w[2 + g :])
        z = tuple(sum(i * j for i, j in zip(e, w, strict=True)) for e in axes)
        words.append(((a * (1 - p) + p * b) / 16, z))

    def avg(f):
        return sp.expand(sum(prob * f(z) for prob, z in words))

    ix = range(3)
    mu = [avg(lambda z: z[i]) for i in ix]
    G = [avg(lambda z: z[i] ** 2) - mu[i] ** 2 for i in ix]
    assert all(
        avg(lambda z: z[i] * z[j]) - mu[i] * mu[j] == 0 for i in ix for j in range(i)
    )
    D = {}

    def cubic(i, j, k):
        key = tuple(sorted((i, j, k)))
        if key not in D:
            raw = avg(lambda z: z[i] * z[j] * z[k])
            centered = raw - mu[i] * mu[j] * mu[k]
            if i == j:
                centered -= mu[k] * G[i]
            if j == k:
                centered -= mu[i] * G[j]
            if i == k:
                centered -= mu[j] * G[i]
            D[key] = sp.factor(centered)
        return D[key]

    R = (
        sum(
            (cubic(i, j, k) ** 2 - cubic(i, i, k) * cubic(j, j, k))
            / (G[i] * G[j] * G[k])
            for i, j, k in product(ix, repeat=3)
            if i != j
        )
        / 4
    )
    return sp.factor(sp.together(R))


def slopes():
    out = []
    for g in (1, 2):
        R = scalar(g)
        v = sp.Rational(4**g, 1 + 4**g)
        numer, denom = sp.fraction(sp.cancel(-R.diff(p).subs(p, v) / g))
        out.append(sp.cancel(numer.subs(c, sp.sqrt(x)) / denom.subs(c, sp.sqrt(x))))
    return out


def positive(poly):
    # Positive Bernstein coefficients, given without binomial normalization.
    poly = sp.Poly(
        sp.cancel(poly.subs(x, t / (1 + t)) * (1 + t) ** sp.degree(poly, x)), t
    )
    assert poly.domain == sp.ZZ
    return [int(z) for z in poly.all_coeffs()[::-1]]


def certificate():
    A, B = slopes()
    diff = sp.cancel((2 * A - 17 * B) / x**2)
    num, den = sp.fraction(diff)
    if den.subs(x, 0) < 0:
        num, den = -num, -den
    a, b = positive(num), positive(den)
    assert min(a + b) > 0
    assert sp.cancel(B - 867 * x * (1 - x) ** 2 * (34 + x) / (4 * (17 - x) ** 4)) == 0
    return dict(
        A=str(sp.factor(A)),
        B=str(sp.factor(B)),
        numerator_bernstein=a,
        denominator_bernstein=b,
    )


if __name__ == "__main__":
    result = certificate()
    Path(__file__).with_name("exact.json").write_text(
        json.dumps(result, indent=1) + "\n"
    )
    print(result)
