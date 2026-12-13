"""Enclose entropy slopes on one and two nested pairs, retaining the pure component."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

from flint import acb, acb_mat, arb, ctx
import numpy as np

from .. import read as source

HERE = Path(__file__).resolve().parent
N = 20
LOOP = ((1, 0, 0),)
SUM = ((1, 1, 0),)
PAIR = (*SUM, (1, -1, 0))


def real(x):
    return arb(int(x.numerator)) / int(x.denominator)


def apparatus(row):
    length = sum(x * x for x in row)
    overlap = arb(sum(row) ** 2) / (3 * length)
    x = y = m = arb(0)
    for k, w in ((4, overlap), (7, 1 - overlap)):
        f = (arb(36 * k) / (36 - k)).sqrt()
        x += 9 * w * k * f
        y += 9 * w * (36 - k) * f / 36
        m += w * k
    nu = (x * y).sqrt() / (9 * m)
    if sum(row) == 0:
        assert nu.contains(1)
        nu = arb(1)
    else:
        assert 1 < nu < 1.014
    return (
        (nu - 1) / 2,
        nu.sqrt() / (2 * (length * x).sqrt()),
        nu.sqrt() / (2 * (length * y).sqrt()),
    )


def thermal(d, n):
    # Exact principal block via the generating kernel, with all tails
    # still present in each entry. No finite displacement exponentiation.
    z = d / (1 + n)
    r = n / (1 + n)
    a = acb_mat(N, N)
    a[0, 0] = (-(abs(d) ** 2) / (1 + n)).exp() / (1 + n)
    for j in range(1, N):
        a[0, j] = a[0, j - 1] * z.conjugate() / arb(j).sqrt()
    for i in range(1, N):
        for j in range(N):
            u = z * a[i - 1, j]
            if j:
                u += r * arb(j).sqrt() * a[i - 1, j - 1]
            a[i, j] = u / arb(i).sqrt()
    return a


def ensemble(C, k, rows):
    pulse = source.pulse(C, k)[2]
    cases = [(1 - source.LIVE[k], source.zeros(18, 1)), *pulse]
    calibrated = [apparatus(row) for row in rows]
    for w, v in cases:
        operators = []
        moment = arb(1)
        for row, (n, g, h) in zip(rows, calibrated, strict=True):
            vec = source.Matrix(row)
            x = vec.dot(C.T * v[:15, :])
            y = vec.dot(v[15:, :]) - x / 6
            d = acb(real(x) * g, real(y) * h)
            assert 59 * n < 1
            moment *= (59 * abs(d) ** 2 / (1 - 59 * n)).exp() / (1 - 59 * n)
            operators.append(thermal(d, n))
        assert moment < 1000000
        yield real(w), operators


def block(cases, pairs):
    # Opposite signs annihilate entries between the even and odd blocks.
    a = acb_mat(len(pairs), len(pairs))
    for w, ops in cases:
        for i, (u, v) in enumerate(pairs):
            for j, (x, y) in enumerate(pairs):
                term = ops[0][u, x]
                if len(ops) > 1:
                    term *= ops[1][v, y]
                a[i, j] += w * term
    return a


def adj(x):
    return x.conjugate().transpose()


def norm(x):
    return sum(abs(v) ** 2 for v in x.entries()).sqrt()


def diagonal(entries):
    a = acb_mat(len(entries), len(entries))
    for i, x in enumerate(entries):
        a[i, i] = x
    return a


def estimate(a, b, eps):
    # Use numpy only to propose eigenvectors. Check both matrix residuals
    # with ball arithmetic, then compare with the exact polar unitary.
    n = b.nrows()
    vals, vecs = np.linalg.eigh(np.array(b.tolist(), dtype=complex))
    vals = [arb(max(0.0, float(x))) for x in vals]
    u = acb_mat(vecs.tolist())
    d = diagonal(vals)
    unit_error = norm(adj(u) * u - diagonal([1] * n))
    reconstruction = norm(u * d * adj(u) - b)
    assert unit_error < arb("5e-14") and reconstruction < arb("5e-14")
    assert all(x < 2 for x in vals)
    log = diagonal([(x + eps).log() for x in vals])
    cost = u * log * adj(u)
    slope = ((b - a) * cost).trace().real
    entropy = -(b * cost).trace().real
    return slope, entropy


def fmt(v):
    assert v.rad() < arb("1e-14")
    return round(float(v.mid()), 12)


def finite(cases):
    bins = None
    for w, ops in cases:
        row = [arb(1)]
        for a in ops:
            split = [a[0, 0].real, 1 - a[0, 0].real]
            row = [p * q for p in row for q in split]
        if bins is None:
            bins = [arb(0)] * len(row)
        bins = [p + w * q for p, q in zip(bins, row, strict=True)]
    return bins


def bracket(x, bounds):
    lo, hi = map(arb, bounds)
    assert lo < x < hi, (x, bounds)
    return lo.union(hi)


def cross(left, right):
    # The slope sign survives this per-entry probability error in
    # normalized trial banks. This is a required precision, not a sample.
    err = arb("1e-5")
    bmin = min(p.lower() for p in right)
    assert bmin > err
    n = len(right)
    centered = max(abs((n * p).log()).upper() for p in right)
    variation = sum(abs(q - p) for p, q in zip(left, right, strict=True))
    slope = sum((q - p) * q.log() for p, q in zip(left, right, strict=True))
    assert 2 * n * err * centered + (variation + 2 * n * err) * err / (
        bmin - err
    ) < abs(slope)
    return slope


def full(C, rows, band):
    a0 = list(ensemble(C, 4, rows))
    b0 = list(ensemble(C, 7, rows))
    n = apparatus(rows[0])[0]
    eps = arb("1e-12")
    weight = (1 - real(source.LIVE[7])) / (1 + n)
    ratio = n / (1 + n)
    assert weight > arb("0.7") and ratio > arb("0.004")
    slope = before = after = small = arb(0)
    for parity in (0, 1):
        pairs = [
            (i, j)
            for i in range(N)
            for j in range(N - i if len(rows) == 2 else 1)
            if (i + j) % 2 == parity
        ]
        a = block(a0, pairs)
        b = block(b0, pairs)
        d, h = estimate(a, b, eps)
        slope += d
        before += h
        after += estimate(b, a, eps)[1]
        for i, (m, j) in enumerate(pairs):
            if not j:
                small += a[i, i].real * (1 + 2 * eps / (weight * ratio**m)).log()
    # The verified polar factor and probability bounds leave <1e-10
    # numerical and tail error. The entropy corrections are separate.
    assert small < arb("2.2e-8")
    bracket(slope + arb("0", "2.4e-8"), band)
    initial = round(float(before.mid()), 6)
    terminal = round(float(after.mid()), 6)
    assert abs(before - initial) < arb("9e-7") and abs(after - terminal) < arb("9e-7")
    a, b = map(finite, (a0, b0))
    return dict(
        blank_photons=[fmt(apparatus(row)[0]) for row in rows],
        entropy_B=initial,
        entropy_A=terminal,
        full_slope=band,
        binary_A=list(map(fmt, a)),
        binary_B=list(map(fmt, b)),
        binary_slope=fmt(cross(a, b)),
    )


def sender(start, links, C, count):
    # Both faces in the larger aperture have consistent orientations.
    v = source.Matrix([int(i < count) for i in range(3)])
    rim = C * v
    path = {
        i if z > 0 else j: j if z > 0 else i
        for (i, j), z in zip(links, rim, strict=True)
        if z
    }
    # Start on 968 -> 644, orient the receiver with the signed rim.
    assert path[968] == 644
    cycle = [968, 644]
    while cycle[-1] != 968:
        cycle.append(path[cycle[-1]])
        assert len(cycle) <= len(path) + 1
    assert len(cycle) == len(path) + 1
    edges = list(zip(cycle, cycle[1:]))
    route = edges + edges[-2:0:-1]
    for label in (1, 5):
        test = {**start, 644: label}
        stocks = test.copy()
        tags = {x: x for x in stocks}
        u = source.zeros(15, 1)
        for a, b in route:
            term = source.lead.m.t.swap_term(stocks[a], stocks[b])
            stocks[a], stocks[b] = term.left, term.right
            tags[a], tags[b] = tags[b], tags[a]
            u[links.index(tuple(sorted((a, b))))] += (1 if a < b else -1) * term.flux
        assert stocks == test and all(x == tags[x] for x in tags)
        assert u == (1 if label == 1 else -3) * rim
    h = rim.dot(rim)
    assert h == count * (7 - count)
    variance = (1 / (2 * apparatus(tuple(map(int, v)))[1] * int(h))) ** 2 * (
        2 * apparatus(tuple(map(int, v)))[0] + 1
    )
    assert variance > 2

    def code(x):
        row = []
        for j in range(4):
            value = arb("0.25", "1e-30")
            for k in range(1, 7):
                w = arb.pi() * k / 2
                value += (
                    2
                    * (w / 2).sin()
                    / (arb.pi() * k)
                    * (-variance * w**2 / 2).exp()
                    * (w * (j - x)).cos()
                )
            row.append(value)
        return row

    def collect(k):
        output = [p * (1 - real(source.LIVE[k])) for p in code(arb(0))]
        for w, z in source.pulse(C, k)[2]:
            x = real(rim.dot(z[:15, :]) / h)
            output = [
                p + real(w) * (a + b) / 2
                for p, a, b in zip(output, code(x), code(-x), strict=True)
            ]
        return output

    a, b = collect(4), collect(7)
    loss = cross(a, b)
    assert all(x > 0 for x in a + b)
    return dict(
        cycle=cycle,
        variance=fmt(variance),
        A=list(map(fmt, a)),
        B=list(map(fmt, b)),
        loss_slope=fmt(loss),
    ), loss


def check():
    parent = (source.HERE / "readings.json").read_bytes()
    assert source.run() == json.loads(parent)
    fixture, start, links, _, _, C = source.fixture()
    assert start[968] == 4 and start[644] == 1
    assert C.T * C == 7 * source.eye(3) - source.ones(3)
    one = full(C, LOOP, ["-0.0094551", "-0.0094548"])
    two = full(C, PAIR, ["0.0041821", "0.0041825"])
    pooled = full(C, SUM, ["0.0733525", "0.0733530"])
    s, t = [arb(v["full_slope"][0]).union(arb(v["full_slope"][1])) for v in (one, two)]
    rim1, loss1 = sender(start, links, C, 1)
    rim2, r = sender(start, links, C, 2)
    assert 4600 < s / loss1 < 4700 and 12 < t / r < 13

    def price(k):
        theta = (1 - arb(k) / 18).acos()
        return real(source.pulse(C, k)[1]) * theta / theta.sin()

    scale = arb.pi() * (price(4) - price(7)) / 6
    x, y = -s / scale, t / scale
    assert 5.6954 < x < 5.6958 and 2.5191 < y < 2.5196
    # Any two integer durations n,n+d require d strictly between
    # y and (x+y)/2. Solve for the shorter count in each case.
    for d, a, b in ((3, 0, 1), (4, 27, 28)):
        assert a < d * (d - y) / (x + y - 2 * d) < b
    return dict(
        release=fixture["release"],
        run=fixture["run"],
        manifest_sha256=fixture["manifest_sha256"],
        source_sha256=sha256(parent).hexdigest(),
        single=one,
        both=two,
        pooled=pooled,
        first_channel=rim1,
        second_channel=rim2,
        unit=fmt(scale),
    )


def run():
    old = ctx.prec
    try:
        ctx.prec = 130
        return check()
    finally:
        ctx.prec = old


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = run()
    if args.verify:
        assert result == json.loads((HERE / "readings.json").read_bytes())
        print("Verified both restrictions and both independently driven rims.")
    else:
        print(json.dumps(result, indent=2))
