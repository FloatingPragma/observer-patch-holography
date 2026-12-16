"""Bracket the unique short-branch inverse for every admissible rate error."""

import json

from flint import acb, acb_mat, arb, ctx

from . import spatial_gap as guide
from . import wait_meter as meter


def returns(e):
    """Exact price numerators after dropping a scalar common even on waits."""
    turns = []
    for first in (0, 1):
        h = acb_mat(8, 8)
        for i, price in enumerate(e):
            h[i, i] = arb(price) / 108
        for i in range(first, 7, 2):
            for a in (i, i + 1):
                for b in (i, i + 1):
                    h[a, b] += (1 if a == b else -1) * arb.pi() / 4
        turns.append((h * acb(0, -1)).exp())
    a, b = turns
    triple = a * b * a
    return abs(a[1, 0]) ** 2, abs(triple[0, 0]) ** 2, abs(triple[7, 7]) ** 2


def angle_box(p, rate, eps):
    def cosine(t, x):
        r = 1 - t
        return (r**2 + t**2 * r - x) / (2 * t * r * r.sqrt())

    # Both partials of the cosine are negative throughout the rectangle.
    t = p + eps.union(-eps)
    r = 1 - t
    c = cosine(t, rate + eps.union(-eps))
    scale = 2 * t * r * r.sqrt()
    assert scale > 0 and abs(c) < 1
    assert (-2 * r + 2 * t * r - t**2) / scale - c * (1 / t - 3 / (2 * r)) < 0
    return cosine(p - eps, rate - eps).acos().union(cosine(p + eps, rate + eps).acos())


def certify(e):
    p, left, right = returns(e)
    s = e[7] // e[1]
    assert s in (-1, 1) and e[5] == e[1] and e[7] == s * e[1]
    answer = meter.decode(float(p), float(left), float(right), s)
    nominal = arb(answer["theta"])
    b = arb(e[1]) / 216
    target = arb.pi() / 4 + b - ((arb.pi() / 4) ** 2 + b**2).sqrt()
    assert abs(arb(answer["K"]) - target) < arb("1e-12")

    eps = arb("1e-8")
    alpha = angle_box(p, left, eps)
    beta = angle_box(p, right, eps)
    q = (1 - p + eps.union(-eps)).sqrt()
    assert 0 < q < 1

    def residual(t):
        omega = (q * t.cos()).acos()
        detuning = omega * q * t.sin() / omega.sin()
        return (2 + s) * t + s * detuning - (alpha - beta) / 2

    # b' = w'^2 + w cot(w)(1-w'^2) lies in (0,1) on |theta| < pi/2.
    # Hence 3 theta + b and theta - b are strictly increasing for every p.
    width = arb("2.8e-8" if s == 1 else "4.4e-7")
    lo, hi = nominal - width, nominal + width
    assert -1.5 < lo < hi < 1.5
    assert residual(lo) < 0 < residual(hi)
    theta = lo.union(hi)
    omega = (q * theta.cos()).acos()
    recovered = alpha - 3 * theta - omega
    assert abs(recovered - target) < arb("2e-7" if s == 1 else "1.5e-6")


def test_wait_inverse():
    data = json.loads(guide.INPUT.read_text())
    assert data["manifest"] == guide.PIN and data["packet_sha256"] == guide.SOURCE
    seen = set()
    assert len(data["sources"]) == 9
    with ctx.workprec(128):
        for src in data["sources"]:
            assert len(src["settings"]) == 12
            for row in src["settings"]:
                sector, order = guide.guide(src, row)
                values = [sum(x * x for x in sector.fluxes[i]) for i in order]
                e = tuple(v - values[0] for v in values)
                assert e[::2] == (0, 0, 0, 0)
                if e not in seen:
                    certify(e)
                    seen.add(e)
    assert len(seen) == 12
