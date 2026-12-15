"""Two free visits on N. Certify the supplied waves and their price bounds."""

from math import floor
from pathlib import Path
import json

from flint import acb, acb_mat, arb, ctx
import numpy as np

from . import first_opening as f

OUT = Path(__file__).with_suffix(".json")
PHASE = (3890972, 3909354)
BRANCHES = ((129, 199, 131), (74, 203, 395))
MILLIONTHS = ((246563, 258870, 494567), (267810, 279482, 452708))
CHARGES = (1, -3, 1, 1, 1, 1, -3, 1)
UNIT = 10**9


def regions(k, slots):
    cuts = [0] + [j + 1 for j, v in enumerate(slots) if v > 2] + [456]
    mid = cuts.index(k + 1)
    return [list(range(cuts[i], cuts[i + 1])) for i in range(mid - 4, mid + 4)]


def prices(region, slope, k, slots, rank):
    """One rank's price on A, and on B after free A, in the launch domain."""
    n = len(region)
    rates = []
    for turn in (1, 2):
        h = acb_mat(n, n)
        for i, site in enumerate(region):
            h[i, i] = arb(slope * (site - k)) / 108
        for i, site in enumerate(region[:-1]):
            if slots[site] == turn:
                for x in (i, i + 1):
                    h[x, x] += arb.pi() / 4
                    h[x, 2 * i + 1 - x] -= arb.pi() / 4
        rates.append(h)
    a, b = rates
    u = (a * acb(0, -1)).exp()
    b = u.conjugate().transpose() * b * u
    if rank in (3, 4):
        j = n - 1 if rank == 3 else 0
        return acb_mat([[a[j, j]]]), acb_mat([[b[j, j]]])
    return a, b


def local(a, b, t):
    """Use a floating proposal, then certify with leading principal minors."""
    h = a * t + b * (1 - t)
    n = h.nrows()
    ev, v = np.linalg.eigh(np.array(h.tolist(), complex))
    lo = arb(floor(ev[0] * 10**10) - 1) / 10**10
    for m in range(1, n + 1):
        minor = acb_mat(
            [[h[i, j] - (lo if i == j else 0) for j in range(m)] for i in range(m)]
        )
        assert minor.det().real > 0
    first = v[:, 0] * (np.conj(v[0, 0]) / abs(v[0, 0]))
    x = acb_mat([[round(z.real * 10**8) + 1j * round(z.imag * 10**8)] for z in first])
    flat = acb_mat([[1]] * n)

    def mean(form, y):
        z = y.conjugate().transpose()
        return ((z * form * y)[0, 0] / (z * y)[0, 0]).real

    entries = [(a[i, i] + b[i, i]).real / 2 for i in range(n)]
    diag = arb(floor(min(map(float, entries)) * 10**10) - 1) / 10**10
    assert all(x > diag for x in entries)
    return [lo, diag, mean(a, flat), mean(b, flat), mean(a, x), mean(b, x)]


def branch(k, t, slots):
    rows = []
    q = 0
    for rank, region in enumerate(regions(k, slots)):
        nxt = q + CHARGES[rank]
        a, b = prices(region, q**2 - nxt**2, k, slots, rank)
        rows.append(local(a, b, t))
        q = nxt
    assert q == 0
    return [sum(col) for col in zip(*rows, strict=True)]


def rounded(v):
    r = round(float(v) * UNIT)
    assert abs(v * UNIT - r) < 1
    return r


def column(i, slots):
    t = arb(PHASE[i]) / 10**7
    ks = BRANCHES[i]
    rows = [branch(k, t, slots) for k in ks]
    for row in rows:
        assert row[1] > arb("0.998")
    g = arb.pi() / 4
    w = (g**2 + 1 / arb(216) ** 2).sqrt()
    p = (g * w.sin() / w) ** 2
    cap = arb(86) / 100
    single = min(rows[0][0], rows[1][0])
    assert rows[2][0] > cap > single
    upper = p + p * (1 - p) * (cap - single) / (rows[2][0] - single)

    def combine(weights, offset):
        a, b, d = weights
        assert a + b + d == 10**6
        price = [
            sum(weight * row[j] for weight, row in zip(weights, rows, strict=True))
            / 10**6
            for j in (offset, offset + 1)
        ]
        assert max(price) < cap
        gap_a = p * (a + d) / 10**6
        gap_b = p + p * (1 - p) * d / 10**6
        tags_c = 1 - 4 * (b * (1 - p) + d * (1 - p) ** 2) / (9 * 10**6)
        return list(map(rounded, [*price, gap_a, gap_b, p * p * d / 10**6, tags_c]))

    simple = combine([300000, 300000, 400000], 2)
    tuned = combine(MILLIONTHS[i], 4)
    assert upper * UNIT < tuned[3] + 1000
    return dict(
        settings=list(ks),
        arms=[list(map(rounded, row)) for row in rows],
        simple=simple,
        tuned=tuned,
        upper=rounded(upper),
    )


def report():
    holders, slots = f.n.chart()
    with ctx.workprec(128):
        return dict(
            manifest=json.loads(f.OUT.read_bytes())["manifest"],
            appointments=[
                [k, holders[k], holders[k + 1], int(slots[k])]
                for ks in BRANCHES
                for k in ks
            ],
            unit=UNIT,
            arm_order=[
                "weighted_floor",
                "diagonal_floor",
                "A",
                "B",
                "tuned_A",
                "tuned_B",
            ],
            order=["price_A", "price_B", "gap_A", "gap_B", "double_B", "tags_C"],
            lines=[column(i, slots) for i in range(2)],
        )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
