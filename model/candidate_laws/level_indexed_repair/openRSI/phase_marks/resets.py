"""Bracket complete payments and price parity changes with up to two hidden switches."""

from collections import Counter
from fractions import Fraction as Q
from itertools import groupby
from math import factorial
from pathlib import Path
from runpy import run_path

F = run_path(str(Path(__file__).with_name("fall.py")))
E, T = F["E"], F["T"]
ENDS = {
    10: (21, 29, 32, 48, 56, 59, 75, 90, 98, 106, 117, 125, 136, 148, 175),
    3: (25, 44, 52, 63, 71, 90, 102, 113, 121, 129, 132, 140, 148, 156, 167, 179),
}


def pairs(w, path, i, j):
    left, right = E["window"](w, path, i, j)
    signed = w[path[-1]]
    posts = E["read"](signed)
    assert signed[left - 1] > 0 and signed[right - 1] < 0
    ends = []
    k = left - 1
    for debit, group in groupby(signed[left - 1 : right], key=lambda v: v < 0):
        chunk = tuple(group)
        if debit:
            assert k > 0 and signed[k - 1] > 0
            for pos in range(k + 6, k + len(chunk) + 1, 3):
                before = posts[pos - 7][0]
                a, b = posts[pos - 4][0], posts[pos - 1][0]
                assert (before, a) == (b + 6, b + 3) and b >= 1
                assert a % 2 != b % 2 and pos < right
                ends.append(pos)
        k += len(chunk)
    assert k == right
    return tuple(ends)


def books():
    panel = T["load"](T["EX"] / "two_readings.json.gz", T["PANEL"])
    drives = T["load"](E["SKY"] / "drives.json.gz", T["DRIVES"])
    seen = Counter()
    for r, q in zip(panel, drives, strict=True):
        w = T["decode"](r, q[3])
        u = 10 if r[2] == r[3] else 3
        seen[u, int(r[0])] += 1
        for v, word in w.items():
            assert sum(1 if x < 0 else -1 for x in word) == 103 * int(v == u)
            for y in w:
                assert word.count(-y) == w[y].count(v)
        path = (40, 23, 10) if u == 10 else (40, 23, 10, 3)
        j = 7 if u == 10 else 3
        assert pairs(w, path, 1, 1 + 3 * j) == ENDS[u]
        windows = [pairs(w, path, i, i + 3) for i in range(1, 3 * j, 3)]
        if u == 10:
            assert w[10][176:179] == (-3, -23, -42)
            assert w[10][183:185] == (23, -42)
            assert w[10][175] > 0
            assert windows == [(21,), (48,), (75,), (98,), (117, 125), (148,), (175,)]
            assert pairs(w, path, 1, 10) == (21, 29, 32, 48, 56, 59, 75)
        else:
            assert windows == [
                (25, 44, 52, 63),
                (90, 102, 113, 121),
                (140, 148, 156, 167, 179),
            ]
    assert seen == {(u, pr): 72 for u in (10, 3) for pr in (0, 1)}
    print("Enclosures on each paid preparation", seen)


def switched(cos2, lower, pieces=2, x=Q(1263, 500)):
    """One supporting line per piece. Rational Taylor enclosures."""

    def bounds(k):
        terms = [(-1) ** i * x ** (2 * i + k) / factorial(2 * i + k) for i in range(14)]
        return sum(terms), sum(terms[:-1])

    s, S = bounds(1)
    c, C = bounds(0)
    a, A = (s - x * C) / (1 - c), (S - x * c) / (1 - C)
    d, D = x * s / (1 - c) - 1, x * S / (1 - C) - 1
    assert 0 < a < A and -1 < d < D < 0
    # The angle per piece is the total endpoint angle divided by pieces.
    gap = a - lower / pieces
    assert gap > 0 and gap**2 > (A * A + d * d) * cos2


def check():
    books()
    switched(Q(1, 2), Q(8325, 10000))
    switched(Q(51, 100), Q(8118, 10000))
    switched(Q(3, 4), Q(5618, 10000), pieces=3, x=Q(24171, 10000))
    pi = F["LOW"]
    for price, loss, t10, g10, t3, g3 in [
        (pi / 2, Q(0), 428, 11083, 343, 3308),
        (Q(8325, 10000), Q(0), 311, 5874, 250, 1753),
        (Q(5618, 10000), Q(0), 256, 3964, 205, 1183),
        (Q(8118, 10000), Q(3, 100), 289, 5728, 232, 1709),
    ]:
        c = F["optical"](loss)
        assert 484 * c * price > Q(t10, 10) ** 2 and 18 * 49 * 8 * price > g10
        assert 312 * c * price > Q(t3, 10) ** 2 and 18 * 9 * 13 * price > g3
        print(
            "Price, lower tenths of T and integer release bounds",
            price,
            t10,
            g10,
            t3,
            g3,
        )
    # A two-level trial at each of r steps, with excited weight
    # sin²(pi/(4r)) < (pi/(4r))² and excited phase pi.
    for r in (2, 20, 200):
        assert F["HIGH"] ** 3 / (16 * r) < Q(2, r)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
