"""Bounds and a quantum table for three independent sources. See THREE_SOURCES.md."""

from fractions import Fraction as F
from functools import cache
from itertools import product
from math import prod
from pathlib import Path
from runpy import run_path

STAR = run_path(str(Path(__file__).with_name("star.py")))
WORDS = STAR["words"](3)
LABELS = STAR["signs"](3)
ZERO = (0, 0, 0)
GEN = ((0, 1, 1), (1, 0, 1), (1, 1, 0))


@cache
def logs(x):
    """Lower and upper bounds, using the positive atanh series above one."""
    x = F(x)
    if x < 1:
        a, b = logs(1 / x)
        return -b, -a
    z = (x - 1) / (x + 1)
    n = 48
    lower = 2 * sum(z**j / j for j in range(1, 2 * n, 2))
    return lower, lower + 2 * z ** (2 * n + 1) / ((2 * n + 1) * (1 - z * z))


def term(multiplier, x):
    return multiplier * logs(x)[int(multiplier < 0)]


def entropy(k, x):
    return term(-k * x, x) + term(-k * (1 - x), 1 - x)


def inequalities():
    cut = F(2, 11)
    left = F(3, 50)
    half = F(1, 2)
    slope = F(9, 2)
    assert entropy(1, cut) + term(-1, F(128, 81)) > 0
    assert term(1, F(81, 64)) + entropy(-1, left) > 0
    assert (2 * F(81, 64) - 1) ** 2 > 2
    assert term(1, left) + entropy(-slope, left) + 4 > 0
    x = F(1, 3)
    for end in cut, half:
        dx = end - x
        assert (
            4
            + term(1, x)
            + entropy(-slope, x)
            + dx / x
            + term(-slope * dx, (1 - x) / x)
        ) > F(17, 1000)
    x = F(1, 12)
    for end in 0, cut:
        dx = end - x
        assert (
            term(10, F(9, 4))
            - 14
            + term(3, 2)
            + term(-1, x)
            + x
            + entropy(slope, x)
            + dx * (1 - 1 / x)
            + term(slope * dx, (1 - x) / x)
        ) > F(27, 1000)


def act(op, index):
    # -1,0,1 denote I,X,Z. Return the new basis index and the sign.
    return (
        tuple(x ^ (s == 0) for s, x in zip(op, index, strict=True)),
        (-1) ** sum(x for s, x in zip(op, index, strict=True) if s == 1),
    )


def moment(raw, op):
    # Trace the product of the three commuting sign projections against op.
    trace = 0
    for mask in WORDS:
        for index in WORDS:
            row, sign = act(op, index)
            for take, y, g in zip(mask, raw, GEN, strict=True):
                if take:
                    row, val = act(g, row)
                    sign *= y * val
            if row == index:
                trace += sign
    return F(trace, 8)


def projections():
    for first, second, index in product(GEN, GEN, WORDS):
        j, a = act(first, index)
        k, b = act(second, j)
        via_second, c = act(second, index)
        m, d = act(first, via_second)
        assert (k, a * b) == (m, c * d)
    out = {}
    for raw in LABELS:
        for op in product((-1, 0, 1), repeat=3):
            value = moment(raw, op)
            if -1 in op:
                assert value == int(op == (-1, -1, -1))
            else:
                out[raw, op] = value
                assert value == (
                    raw[GEN.index(op)] if op in GEN else -prod(raw) if op == ZERO else 0
                )
    return out


def quantum(p, moments, reverse=True):
    # Z coefficients here omit sqrt(3), restored in nonzero products.
    c = (F(1, 2), F(73, 74))
    s = (F(1, 2), F(7, 74))
    assert all(x * x + 3 * y * y == 1 for x, y in zip(c, s, strict=True))
    mass = dict.fromkeys(LABELS, F(0))
    h = {y: dict.fromkeys(WORDS, F(0)) for y in LABELS}
    for types in WORDS:
        weight = prod((p, 1 - p)[r] for r in types)
        factors = [(c[r], s[r]) for r in types]
        sizes = {
            t: STAR["tensor"](factors, t) * 3 ** (sum(t) // 2)
            for t in WORDS
            if sum(t) % 2 == 0
        }
        least = min(sizes[t] for t in GEN)
        flip = (
            [i for i, t in enumerate(GEN) if sizes[t] == least]
            if reverse and any(types)
            else [None]
        )
        for raw, i in product(LABELS, flip):
            y = tuple(-v if j == i else v for j, v in enumerate(raw))
            w = weight / (8 * len(flip))
            mass[y] += w
            for t in WORDS:
                if moments[raw, t]:
                    h[y][t] += w * sizes[t] * moments[raw, t]
    return mass, h


def verify():
    inequalities()
    moments = projections()
    p = F(2223, 2500)
    mass, h = quantum(p, moments)
    assert not STAR["per_label"](*quantum(p, moments, False))
    assert STAR["per_label"](mass, h)
    a, u, b, v, z = F(1, 2), F(1, 2), F(73, 74), F(7, 74), 1 - p
    t = 3 * (
        3 * p**3 * a * u * u
        + 3 * p * p * z * b * u * u
        + 3 * p * z * z * (2 * b * u * v - a * v * v)
        + z**3 * b * v * v
    )
    d = 2 * (p * a) ** 3 - (p * a + z * b) ** 3
    assert F(994, 1000) < t < F(995, 1000)
    assert 0 < d < F(6, 1000)
    assert F(999995, 10**6) < t + d < 1
    for y in LABELS:
        assert mass[y] == F(1, 8) and h[y][ZERO] == -prod(y) * d / 8
        assert [h[y][g] for g in GEN] == [i * t / 24 for i in y]
    loads, mean = STAR["loads"](h, 3)
    assert sum(loads.values()) == t + d and not any(mean.values())
    rate = 4 / (9 * t)
    assert F(44705080, 10**8) < rate < F(44705081, 10**8)
    assert rate - F(4, 9) < F(261, 100000)
    assert rate * d < F(1, 27)
    data = STAR["lossy"](3, mass, h, rate)
    table = STAR["unbiased"](3, *data)
    assert len(table) == 576 and STAR["full"](3, table, data[0]) == data
    for x in WORDS:
        assert sum(table[x, r, y] for r, y in product(LABELS, data[0])) == 1
        assert all(table[x, r, STAR["FAIL"]] == (1 - rate) / 8 for r in LABELS)
    types = [(F(1, 3), F(2, 3))] * 3
    sim = STAR["model"](3, *data, types)
    assert STAR["same"](STAR["observe"](3, sim), table)
    above = F(44705081, 10**8)
    assert (above * t / 3) ** 3 > F(4, 27) ** 3
    print("576 all-attempt probabilities matched at critical success", rate)
    print("Universal interval from 4/9 to below 0.447051")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    verify()
