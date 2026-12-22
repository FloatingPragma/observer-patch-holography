"""Outward interval check from labelled golden coordinates, independent of candidate.py."""

import json
import math
from decimal import Decimal
from mpmath import iv
from common import HERE, result

iv.dps = 48
one = iv.mpf(1)
two = iv.mpf(2)
IDENTITY = iv.eye(3)
X = iv.diag([1, 0, 0])
Y = iv.diag([0, 1, 0])
PERPENDICULAR = IDENTITY - X


def turn(phi):
    u = iv.matrix([0, 1, phi])
    v = iv.matrix([1, phi, 0])
    cross = iv.matrix(
        [
            u[1] * v[2] - u[2] * v[1],
            u[2] * v[0] - u[0] * v[2],
            u[0] * v[1] - u[1] * v[0],
        ]
    )
    w = -(iv.pi / 5) * (iv.sqrt(two) * (u + v) / 4 + cross / 4)
    norm = iv.sqrt(sum(z * z for z in w))
    a, b, c = w
    skew = iv.matrix([[0, -c, b], [c, 0, -a], [-b, a, 0]])
    return IDENTITY + skew * (iv.sin(norm) / norm) + skew * skew * (
        (one - iv.cos(norm)) / norm**2
    ), norm


def interval(value):
    k = math.floor(float(value.mid) * 1e10)
    lo = Decimal(k - 1) / Decimal(10**10)
    hi = Decimal(k + 2) / Decimal(10**10)
    assert value.a >= iv.mpf(str(lo)).a and value.b <= iv.mpf(str(hi)).b
    return [float(lo), float(hi)]


def trace_product(a, b):
    return sum(a[i, j] * b[j, i] for i in range(3) for j in range(3))


def distribution(n, marked, matched, powers):
    half = n // 2
    total = [iv.mpf(0) for _ in range(4)]
    a0 = Y if matched else X
    br = 0 if matched else 1
    for h in range(half + 1):
        a = powers[0][h] * a0 * powers[0][h].T
        b = powers[br][h] * X * powers[br][h].T
        if marked:
            a = X * a * X + PERPENDICULAR * a * PERPENDICULAR
        prob = (one - trace_product(a, b)) / 2 if matched else one / 2
        for k in range(half + 1):
            weight = iv.mpf(math.comb(half, h) * math.comb(half, k)) / 2**half
            weight *= prob**k * (one - prob) ** (half - k)
            pa = (powers[0][k] * a * powers[0][k].T)[0, 0]
            pb = (powers[br][k] * b * powers[br][k].T)[0, 0]
            for j, v in enumerate(
                (pa * pb, pa * (1 - pb), (1 - pa) * pb, (1 - pa) * (1 - pb))
            ):
                total[j] += weight * v
    return total


def modular(d, s):
    row = [d[0] + d[1], d[2] + d[3]]
    col = [d[0] + d[2], d[1] + d[3]]
    return sum((s[k] - d[k]) * iv.ln(row[k // 2] * col[k % 2] / d[k]) for k in range(4))


def run():
    phi = (one + iv.sqrt(5)) / 2
    forms = [turn(phi), turn(one - phi)]
    powers = [[IDENTITY] for _ in forms]
    for k, (r, gamma) in enumerate(forms):
        for _ in range(16):
            powers[k].append(r * powers[k][-1])
    original = json.loads((HERE / "overlap.json").read_text())["midpoint"]
    same = json.loads((HERE / "material.json").read_text())["panels"]
    rows = []
    for j, n in enumerate([2, 4, 8, 16]):
        for matched in (False, True):
            d = distribution(n, True, matched, powers)
            s = distribution(n, False, matched, powers)
            q = interval(modular(d, s))
            remote = interval(s[1] + s[3] - d[1] - d[3])
            v = (
                same[j]["signed_at_dense_reference"]
                if matched
                else original[j]["signed_sparse_minus_dense"]
            )
            assert q[0] <= v <= q[1]
            rows.append(
                dict(
                    bookings=n,
                    same_sector=matched,
                    charge_enclosure=q,
                    remote_change_enclosure=remote,
                )
            )
    g, h = forms[0][1], forms[1][1]
    rates = [
        abs(iv.cos(w / 2))
        for j in (1, 2)
        for k in (1, 2)
        for w in (j * g, k * h, j * g + k * h, j * g - k * h)
    ]
    assert all(v.b < iv.mpf(".995").a for v in rates)
    return dict(
        precision_digits=iv.dps, midpoint=rows, verified_fourier_rate_below=0.995
    )


if __name__ == "__main__":
    result("interval-check", run())
