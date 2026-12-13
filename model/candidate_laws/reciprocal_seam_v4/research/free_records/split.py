"""Variational test against independently bounded fragment energies on a clean path."""

from collections import Counter
from fractions import Fraction as F
from functools import cache
from math import ceil, factorial

import numpy as np
from scipy.sparse import coo_matrix, diags

from ..tie_code.path import patterns, prefix
from .box import DEN, G, cli, minimum, receipt

LO = F(785398, 10**6)
HI = F(785399, 10**6)
EXAMPLES = ((1, 5, 1, 1, 1, 4, 1, 5, 1), (1, 4, 1, 5, 1, 1, 1, 4, 1, 5))


def zero_cuts(w):
    f = prefix(w)
    assert f[-1] == 0
    return [i for i in range(1, len(w)) if f[i] == 0]


def scan(p):
    tally = Counter()
    cuts = Counter()
    for w, a in patterns(p).items():
        full = w + (5,) * p
        zeros = zero_cuts(full)
        tally[len(zeros)] += a * a
        for j in zeros:
            adj = int(full[j - 1] != 4) + int(full[j] != 4)
            cuts[adj] += 1
    assert sum(tally.values()) == 162 and cuts[0] == 0
    return dict(
        weight_by_zero_cuts={str(k): v for k, v in sorted(tally.items())},
        cuts_by_charged_neighbours={str(k): v for k, v in sorted(cuts.items())},
    )


def gaps(c, limit):
    if not c:
        yield ()
        return
    for k in range(limit // c[0] + 1):
        for rest in gaps(c[1:], limit - k * c[0]):
            yield (k, *rest)


def moves(m):
    for i in range(len(m) + 1):
        for d in (-1, 1):
            y = list(m)
            if i > 0:
                y[i - 1] += d
            if i < len(m):
                y[i] -= d
            if min(y) >= 0:
                yield tuple(y)


def graph(c, limit):
    ms = list(gaps(c, limit))
    ids = {m: i for i, m in enumerate(ms)}
    k = len(ms)
    inside = [[] for _ in ms]
    degree = [0] * k
    for i, m in enumerate(ms):
        for y in moves(m):
            degree[i] += 1
            if y in ids:
                inside[i].append(ids[y])
    cost = list(map(int, np.asarray(ms) @ np.array(c)))
    return ms, ids, inside, degree, cost


def trial(adjacency, degrees, cost, scale):
    rows = [i for i, ns in enumerate(adjacency) for _ in ns]
    cols = [j for ns in adjacency for j in ns]
    a = coo_matrix((np.ones(len(rows)), (rows, cols)), shape=(len(cost),) * 2).tocsr()
    assert (a - a.T).nnz == 0
    d = np.array(cost) / DEN + G * np.array(degrees)
    e, z = minimum(diags(d) - G * a)
    return e, [int(round(x)) for x in z * (scale / max(z))]


def lower(inside, cost, z, limit):
    assert min(z) > 0
    # Ground-state transform. Every row comparison is an exact integer inequality.
    a, b = LO.numerator, LO.denominator
    return min(
        F(limit + 1, DEN),
        min(
            F(b * v * x + DEN * a * (len(ns) * x - sum(z[j] for j in ns)), b * DEN * x)
            for v, x, ns in zip(cost, z, inside, strict=True)
        ),
    )


@cache
def fragment(w, limit):
    c = tuple(f * f for f in prefix(w)[1:-1])
    assert min(c) > 0 and prefix(w)[-1] == 0
    ms, ids, inside, degree, cost = graph(c, limit)
    _, u = trial(inside, list(map(len, inside)), cost, 10**14)
    proved = lower(inside, cost, u, limit)
    # Use common conservative thresholds so small changes to the trial
    # from floating point eigensolvers cannot affect the reported margins.
    floor = {
        (1, 4, 1): F(13447, 100000),
        (1, 1, 4, 1): F(14463, 100000),
        (1, 4, 4, 9): F(2525, 10000),
    }[c]
    assert proved >= floor
    _, z = trial(inside, degree, cost, 10**10)
    norm = sum(x * x for x in z)
    potential = F(sum(v * x * x for v, x in zip(cost, z, strict=True)), DEN * norm)
    lap = F(
        sum(
            x * (d * x - sum(z[j] for j in ns))
            for x, d, ns in zip(z, degree, inside, strict=True)
        ),
        norm,
    )

    def overlap(i):
        total = 0
        for m, x in zip(ms, z, strict=True):
            if m[i]:
                t = list(m)
                t[i] -= 1
                total += x * z[ids[tuple(t)]]
        return F(total, norm)

    return dict(
        count=len(ms),
        base=F(sum(c), DEN),
        lower=floor,
        upper=potential + HI * lap,
        left=overlap(0),
        right=overlap(-1),
        lap=lap,
        potential=potential,
    )


def taper(length):
    return sum(i * i for i in range(1, length + 1))


def gain(a, b, length):
    return ((2 - a - b) * length**2 - (a + b) * length) / taper(length)


def inspect(p):
    w = EXAMPLES[p]
    assert w[:9] in patterns(p)
    (j,) = zero_cuts(w)
    limits = (36, 56 if p else 36)
    left = fragment(w[:j], limits[0])
    right = fragment(w[j:], limits[1])
    base = left["base"] + right["base"]
    floor = left["lower"] + right["lower"]
    high = left["upper"] + right["upper"]
    a, b = left["right"], right["left"]
    # w(m) = 10 - m, and a triangle in first occupied position.
    length = 10
    width = 64
    front = 2 * left["left"] * F(width, 2 * taper(width) - width**2)
    saving = gain(a, b, length)
    # Shift taper right by one. Loss of the zero-gap discount is 2 p(0).
    control = (
        high
        + LO * (front - saving + 2 * F(length**2, taper(length)))
        - (HI - LO) * (left["lap"] + right["lap"])
    )
    assert control > high
    assert saving > front > 0
    price = base + high - HI * (saving - front)
    assert price < base + floor
    span = len(w) + sum(limits) + length - 1
    size = 2 * width - 2 + span
    guard = (456 - size) // 2
    assert guard >= 100
    # Duhamel bound on reaching an end from any occupied address.
    t = 32
    error = 4 * (HI * t) ** (guard + 1) / factorial(guard + 1)
    # Two partitions in the neutral gap and the total charged gaps.
    k = ceil(DEN * floor)
    m = 22
    n = 96 - len(w) - k - m + 2
    loss = HI * F(355, 226) ** 2 * (F(2, m * m) + F(4, n * n))
    chance = (floor - price + base - loss) / floor - error
    assert chance > 0

    def down(f):
        return (f * 10**7 // 1) / 10**7

    def up(f):
        return -down(-f)

    return dict(
        order=list(w),
        cut=j,
        weighted_caps=list(limits),
        dimensions=[left["count"], right["count"]],
        occupied_support=size,
        empty_guard=guard,
        free_floor=down(base + floor),
        independent_trial=up(base + high),
        joined_trial=up(price),
        shifted_trial_min=down(base + control),
        margin=down(base + floor - price),
        apertures=[m, k, n],
        localization_error=up(loss),
        stop=t,
        boundary_error=float(error),
        in_96_min=down(chance),
    )


def run(mounted=False):
    return dict(
        path=receipt(mounted, 0, 456),
        population=[scan(p) for p in (0, 1)],
        trials=[inspect(p) for p in (0, 1)],
    )


if __name__ == "__main__":
    cli(run, __file__)
