"""Three ordinary visits, a disjoint charge in each chosen interval on N."""

from functools import lru_cache
from itertools import product
from math import floor
from pathlib import Path
import json

from flint import acb, acb_mat, arb, ctx
import numpy as np

from . import first_opening as f

OUT = Path(__file__).with_suffix(".json")
CENTRES = (204, 205, 217)
WEIGHTS = (927067, 3622828, 5450105)
DUAL = (3978082, 36465556, 29715717)
TRIAL = (3978182, *DUAL[1:])
SCALE = 10**8
UNIT = 10**9
BOUND = 10**10


def cuts(slots):
    return [0] + [i + 1 for i, s in enumerate(slots) if s > 3] + [456]


def slopes(a, b):
    labels = [1] * 8
    labels[a] = labels[b] = -3
    q = 0
    out = []
    for label in labels:
        out.append(q**2 - (q + label) ** 2)
        q += label
    assert q == 0
    return out


@lru_cache(maxsize=None)
def local(slope, edges, end):
    """Prices at the common origin, with an optional fixed starting position."""
    n = len(edges) + 1
    u = acb_mat(np.eye(n, dtype=int).tolist())
    scores = []
    for turn in (1, 2, 3):
        h = acb_mat(n, n)
        for j in range(n):
            h[j, j] = arb(j * slope) / 108
        for j, slot in enumerate(edges):
            if turn == slot:
                for x in (j, j + 1):
                    h[x, x] += arb.pi() / 4
                    h[x, 2 * j + 1 - x] -= arb.pi() / 4
        price = u.conjugate().transpose() * h * u
        if end:
            i = 0 if end == 1 else n - 1
            price = acb_mat([[price[i, i]]])
        scores.append(price)
        if turn < 3:
            u = (h * acb(0, -1)).exp() * u
    return scores


def pooled(scores, weights):
    a, b, c = (form * (arb(w) / SCALE) for form, w in zip(scores, weights, strict=True))
    return a + b + c


@lru_cache(maxsize=None)
def bound(slope, edges, end):
    h = pooled(local(slope, edges, end), DUAL)
    ev = np.linalg.eigvalsh(np.array(h.tolist(), complex))[0]
    price = floor(ev * BOUND) - 1
    lo = arb(price) / BOUND
    for m in range(1, h.nrows() + 1):
        corner = acb_mat(
            [[h[i, j] - (lo if i == j else 0) for j in range(m)] for i in range(m)]
        )
        assert corner.det().real > 0
    return 108 * price


def advance(rows, reverse=False):
    """Minima for three ordered intervals strictly before each possible join."""
    order = range(len(rows[0]))
    if reverse:
        order = reversed(order)
    prev = [0, 10**18, 10**18, 10**18]
    out = {}
    for i in order:
        out[i] = prev[3]
        for j in (2, 1, 0):
            prev[j + 1] = min(prev[j + 1], prev[j] + rows[j][i])
    return out


def certificate(regs, slots):
    """All choices of distinct intervals, all lower positions and both ends."""
    minima = {}
    checked = 0
    for left, right in product(range(4), range(4, 8)):
        fees = []
        for rank, z in enumerate(slopes(left, right)):
            end = {3: -1, 4: 1}.get(rank, 0)
            fees.append(
                [
                    bound(z, edges, end) + start * z * sum(DUAL) * (BOUND // SCALE)
                    for start, edges in regs
                ]
            )
        prefix = advance(fees[:3])
        suffix = advance(fees[7:4:-1], True)
        for i in range(3, len(regs) - 4):
            low = prefix[i] + fees[3][i] + fees[4][i + 1] + suffix[i + 1]
            k = regs[i + 1][0] - 1
            count = int(slots[k - 1] <= 3) + int(slots[k + 1] <= 3)
            if count == 2:
                assert slots[k] == 4
            key = "lower" if count == 2 and (left == 3 or right == 4) else str(count)
            minima[key] = min(minima.get(key, low), low)
            checked += 1
    assert checked == 944
    assert minima["0"] > 0
    assert minima["1"] >= 46711730 * 108 * 100
    assert minima["2"] >= 71711730 * 108 * 100
    assert minima["lower"] >= 9769 * 108 * 10**6
    return dict(cases=checked, denominator=108 * BOUND, floors=minima)


def trial(scores):
    # Integer coefficients up to normalization.
    h = pooled(scores, TRIAL)
    y = np.linalg.eigh(np.array(h.tolist(), complex))[1][:, 0]
    y = y * np.conj(y[0]) / abs(y[0])
    x = acb_mat([[round(v.real * 10**8) + 1j * round(v.imag * 10**8)] for v in y])
    row = x.conjugate().transpose()
    return [((row * a * x)[0, 0] / (row * x)[0, 0]).real for a in scores]


def branch(regs, k):
    i = next(j for j, (a, _) in enumerate(regs) if a == k + 1) - 4
    charge = slopes(1, 5)
    assert charge == slopes(2, 5) == slopes(1, 6) == slopes(2, 6)
    result = [arb(0)] * 3
    for rank, z in enumerate(charge):
        a, edges = regs[i + rank]
        h = local(z, edges, {3: -1, 4: 1}.get(rank, 0))
        scores = trial(h)
        for j in range(3):
            result[j] += scores[j] + arb((a - k) * z) / 108
    return result


def rounded(x):
    r = round(float(x) * UNIT)
    assert abs(x * UNIT - r) < 1
    return r


def report():
    holders, slots = f.n.chart()
    endpoints = cuts(slots)
    regs = [(i, tuple(slots[i : j - 1])) for i, j in zip(endpoints, endpoints[1:])]
    assert len(regs) == 66 and sum(WEIGHTS) == 10**7
    with ctx.workprec(128):
        proof = certificate(regs, slots)
        prices = [branch(regs, k) for k in CENTRES]
        means = [
            sum(w * x for w, x in zip(WEIGHTS, v, strict=True)) / 10**7
            for v in zip(*prices, strict=True)
        ]
        assert all(z < arb("0.86") for z in means)
        g = arb.pi() / 4
        r = (g * g + arb(1) / 216**2).sqrt()
        p = (g * r.sin() / r) ** 2
        first, second, both = [arb(v) / 10**7 for v in WEIGHTS]
        hits = [second * p, (second + both) * p, p + both * p * (1 - p)]
        loss = 4 * (first * (1 - p) + both * (1 - p) ** 2) / 9
        assert hits[-1] > arb(".6362488")
        return dict(
            manifest=json.loads(f.OUT.read_bytes())["manifest"],
            unit=UNIT,
            appointments=[
                [k, holders[k], holders[k + 1], int(slots[k])] for k in CENTRES
            ],
            proof=proof,
            branch_prices=[list(map(rounded, v)) for v in prices],
            prices=list(map(rounded, means)),
            open=list(map(rounded, hits)),
            tags_D=rounded(1 - loss),
        )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
