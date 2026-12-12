"""Compare equal second moments and enclose a many-line threshold."""

import json
from fractions import Fraction as F

import numpy as np
import sympy as sp
from scipy.sparse import eye
from scipy.sparse.linalg import spsolve

from ..charged_sectors import certificate as c
from . import read


def counterexample():
    prior = json.loads((read.HERE.parent / "birth_line/records.json").read_bytes())
    x = [1 / (1 + ((F(k["pre"]) - F(3, 2)) / 3) ** 2) for k in prior["cases"]]
    original, balanced, low = x
    p = (original - low) / (balanced - low)
    assert p == F(727124, 893349)
    assert original == p * balanced + (1 - p) * low
    spread = p * balanced**2 + (1 - p) * low**2 - original**2
    assert spread > 0
    rate = F("1.029")

    def fraction(vals):
        return sum(w * r**2 / (1 + r * rate**2) for w, r in vals) / sum(
            w * r**2 for w, r in vals
        )

    a = fraction([(1, original)])
    b = fraction([(p, balanced), (1 - p, low)])
    assert a > F(1, 2) > b
    # Independently mix the finite prices before normalizing, including blanks.
    _, work = read.records()
    gain = {}
    for k in work["banks"]:
        if k["rate"] != 1:
            continue
        g = {}
        for h, s, d, _, price in k["comparisons"]:
            if h == 1 / 32:
                g[s, d] = F(9 * d * (price - k["blank"]), work["work_unit"]) - 1
        for s in (0, float(rate)):
            gain[k["name"], s] = (
                sum(w * g[s, d] for d, w in zip(read.D, (1, -6, 8))) / 3
            )

    def finite(w):
        direct, driven = [
            sum(t * gain[name, s] for name, t in w) for s in (0, float(rate))
        ]
        return driven / direct

    aa = finite([("original", 1)])
    bb = finite([("matched", p), ("low", 1 - p)])
    assert aa > F(1, 2) > bb
    return dict(
        p=str(p),
        mean_x=str(original),
        extra_mean_x2=str(spread),
        ideal=[round(float(t), 8) for t in (a, b)],
        finite=[round(float(t), 8) for t in (aa, bb)],
    )


def mixed():
    c.cluster()
    d, e, vec = c.witness(True)
    n = c.UNIT
    zero = [0] * len(d.states)
    for i, v in enumerate(vec):
        assert abs(c.sqnorm(v) - n * n) < n * n // 10**11
        assert all(v[r] == (-1) ** i * v[k] for k, r in enumerate(d.reverse))
        assert c.squared_error(d, e[i], v, zero, F(0), zero) < c.EPS**2
    assert 0 < e[0] < e[1] < 17.25 * n
    f = F(e[1] - e[0], n)
    lo, hi = F(".02624607"), F(".02624608")
    assert lo < f - 4 * c.EPS < f + 4 * c.EPS < hi
    u = vec[0]
    x = [a * b for a, b in zip(d.axis, u)]
    mu = abs(F(sum(a * b for a, b in zip(x, vec[1])), n * n))
    strength_low, r = F(".03723447"), F(".03723679")
    assert strength_low < (mu - F(".000003")) ** 2 < (mu + F(".000003")) ** 2 < r
    assert F("3.458467") < F(c.sqnorm(x), n * n) < F("3.458468")
    # Exact exterior extension for [H,S]u. Leaking endpoints follow apply18.
    from ..charged_sectors.operator import fields

    labels = d.axis + [sum(fields(t)[1]) for t in d.leaking]
    comm = [
        i - j * k for i, j, k in zip(d.apply18(x), labels, d.apply18(u), strict=True)
    ]
    assert F("6.946808") < F(c.sqnorm(comm), (18 * n) ** 2) < F("6.946809")
    # One metric on the source ray. Only its norm enters, with no measured gain.
    h = d.h + eye(len(u), format="csc") * (1e-7j - e[0] / n)
    y = spsolve(h, np.array(x, dtype=float) / n).real
    a = c.integer((y - y[d.reverse]) / 2)
    assert all(a[j] == -a[k] for j, k in enumerate(d.reverse))
    assert c.squared_error(d, e[0], a, zero, F(0), x) < F(1, 10**16)
    metric = F(c.sqnorm(a), n * n)
    assert metric < 64
    assert metric + F(".001") - strength_low / hi**2 < F("3.14")
    # Universal rational envelopes. Check signs on the whole positive axis.
    t = sp.Symbol("t")
    for pol in (
        301 * t * (t**2 + 1) - 1000 * (t**2 - 1),
        (23 * t**4 - 178 * t**2 + 46) * (4 * t**2 + 1) + 200 * t * (4 * t**2 - 1),
    ):
        assert pol.subs(t, 0) > 0 and sp.Poly(pol, t).count_roots(0, sp.oo) == 0

    def first(s):
        return (hi**2 - s**2) / hi / (hi**2 + s**2) * strength_low

    cap = F(".73")
    assert F(".301") * (F("3.458473") - strength_low) / cap + first(cap) < 0
    assert (
        F(".89") * (F("3.458462") - r)
        - F(".115") * F("6.948")
        - F(".23") * F("3.14")
        - r / lo
        > 0
    )
    return dict(
        moment0=[3.458462, 3.458473],
        moment2=[6.9468, 6.94682],
        metric=c.band(metric - F(".001"), metric + F(".001"), 4),
        half=[0.5, 0.73],
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    pred = mixed()
    measured = json.loads(
        (read.HERE.parent / "charged_sectors/comparison.json").read_bytes()
    )["both"]
    assert pred["half"][0] < measured["half"][0] < measured["half"][1] < pred["half"][1]
    print(json.dumps(dict(mixed=pred, control=counterexample()), indent=2))
