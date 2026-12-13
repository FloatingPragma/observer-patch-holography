"""First live response and first dark test in a local history algebra."""

import argparse
from fractions import Fraction as Q
import json
from math import isqrt
from pathlib import Path
import sympy as sy

from ..transfer.ground import read as ground

HERE = Path(__file__).resolve().parent
SCALE = 10**42


def frequency(g, f):
    x = sy.Symbol("x")
    p = sy.Poly(g.charpoly(x).as_expr(), x)
    p = p.exquo(sy.Poly((x - 6) * (x - 7), x))
    k = [sy.eye(g.rows)[:, f]]
    r = k[0]
    for h in p.all_coeffs()[1:]:
        k.append(g * k[-1])
        r = g * r + h * k[0]
    assert r.is_zero_matrix
    b = sy.Matrix.hstack(*k[:-1])
    assert (b.T * b).det(method="domain-ge") > 0
    return p


def polynomial(p):
    # Enclose the monic polynomial vanishing on the positive phases.
    D = 18 * SCALE
    a, b = [1], [0]
    for (lo, hi), n in p.intervals(eps=sy.Rational(1, SCALE)):
        assert n == 1 and 2 < lo <= hi < 9
        x = int(SCALE * lo)
        y = isqrt(x * (36 * SCALE - x))
        re, im = D - x, y
        # Multiply by D z - (re + i im), in ascending powers.
        r, s = [0] * (len(a) + 1), [0] * (len(b) + 1)
        for i, (u, v) in enumerate(zip(a, b, strict=True)):
            r[i] -= u * re - v * im
            s[i] -= u * im + v * re
            r[i + 1] += D * u
            s[i + 1] += D * v
        a, b = r, s
    n = p.degree()
    assert len(a) == n + 1
    err = Q(n * 3 ** (n - 1), SCALE)
    # Dropping the common scale is safe in the displacement ratio.
    return sy.Matrix(a), sy.Matrix(b), D**n, err


def lab(c, edges, loops, owner, f, j, n):
    incident = [i for i, e in enumerate(edges) if owner in e]
    assert [k for k, L in enumerate(loops) if owner in L] == [f]
    assert j in incident and abs(c[j, f]) == 1
    assert set(incident).isdisjoint(ground.SOURCES)
    for i in incident:
        assert all(c[i, k] == 0 for k in range(c.cols) if k != f)
    # Difference of the live and blank readings, using integers.
    e = sy.zeros(c.rows, 1)
    e[71] = -3
    b = sy.zeros(c.cols, 1)
    delta = [0]
    for t in range(n):
        assert all(c[i, f] * c[j, f] * e[j] == e[i] for i in incident)
        delta.append(c[j, f] * e[j] / sy.Integer(9) ** t)
        assert b[f] / (3 * sy.Integer(9) ** t) == delta[-1] - delta[-2]
        b = 9 * b - 3 * c.T * e
        e = 9 * e + c * b / 3
    first = next(t for t, change in enumerate(delta[1:]) if change)
    return incident, first, sy.Matrix(delta)


def brackets(g, f, n):
    # Commutator divided by 18i, on rows corresponding to times -1 through n-1.
    i = sy.eye(g.rows)
    u = i.row(f)
    a = u.row_join(sy.zeros(1, g.rows))
    b = sy.zeros(1, g.rows).row_join(u)
    rows = [a - b / 3, a]
    update = (i - g / 9).row_join(i / 3).col_join((-g / 3).row_join(i))
    for _ in range(1, n):
        rows.append(rows[-1] * update)
    m = sy.Matrix.vstack(*rows)
    z = sy.zeros(g.rows, g.rows)
    return m * z.row_join(i).col_join((-i).row_join(z)) * m.T


def witness(g, f, d, p):
    a, b, s, eps = p
    j = brackets(g, f, len(d) - 1)
    assert max(map(abs, j)) < 10 and max(map(abs, d)) < 10
    signal = (d.dot(a) ** 2 + d.dot(b) ** 2) / s**2
    norm = 36 * a.dot(j * b) / s**2
    # Width from perturbing one coefficient vector at a time.
    assert sum(map(abs, a)) + sum(map(abs, b)) < 2**27 * s
    margin = 10**12 * eps
    assert margin < Q(1, 10**15) and min(signal, norm) > 1
    low, high = [(signal + r) / (norm - r) for r in (-margin, margin)]
    assert 0 < low < high < Q(1, 100)
    unit = 10**8
    L = int(unit * (low - low**2 / 2))
    U = int(unit * (high - high**2 / 2 + high**3 / 6)) + 1
    # The optional online Gaussian apparatus. Each tail leaves a meter
    # bracket equal to C minus the bracket of that tail.
    V = a.row_join(b).T / s
    C = norm / 36
    for k in range(3, len(d) + 1):
        tail = V[:, k:]
        assert abs(C - (tail * j[k:, k:] * tail.T)[0, 1]) > 430001
    W = V * j[:, :2] * j[:2, :2].inv()
    assert W.det() / 3 > 36000001
    # Projection multiplies the l1 error by at most 60. Entries of W
    # are bounded by 30 * 2**27. A unit of slack covers all errors.
    assert 10**13 * eps < 1
    return [L / unit, U / unit]


def record(root=None):
    ray = ground.ray
    if root:
        assert ray.marker.acquire(root) == json.loads(ray.marker.SOURCE.read_bytes())
    chart = ray.marker.FIELD / "manifest.json"
    cat = json.loads(ray.marker.CAT.read_bytes())
    assert ray.marker.digest(chart) == cat["chart_sha256"]
    edges, loops, incidence = ground.setup()
    c = sy.Matrix(incidence.tolist())
    g = c.T * c
    p = frequency(g, 6)
    assert p == frequency(g, 0)
    poly = polynomial(p)
    receivers = []
    for owner, f, j in [(1597173411, 6, 51), (1597173328, 0, 1)]:
        incident, t, d = lab(c, edges, loops, owner, f, j, p.degree())
        receivers.append(
            dict(
                owner=owner,
                face=f,
                contacts=incident,
                seam=j,
                first=t,
                oriented_change=str(d[t + 1] * c[j, f]),
                first_possible_dark=p.degree() - 1,
                ideal_click_interval=witness(g, f, d, poly),
            )
        )
    return dict(
        release=cat["release"],
        manifest_sha256=cat["manifest_sha256"],
        chart_sha256=cat["chart_sha256"],
        visible=p.degree(),
        polynomial=list(map(int, p.all_coeffs())),
        receivers=receivers,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    ap = argparse.ArgumentParser()
    ap.add_argument("--mounted", type=Path)
    args = ap.parse_args()
    print(json.dumps(record(args.mounted), indent=2))
