"""Fixed-volume area mixtures and a second inside pair on 33's same marks."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
B = run_path(str(HERE / "budgets.py"))
R = range(1, 19)
SCALE = 10**9
VOLUME = tuple(n for n in range(1, 15) if n != 9)
BASIS = tuple(n for n in R if n not in (3, 6, 9, 18))


def rotate(v):
    x, y, z, t, u, w = v
    return z, x, y, u, w, t


def determinant(v):
    # Doubled Gram matrix of the three radial displacements, scaled by 3n.
    x, y, z, t, u, w = v
    a, b, c = x + y - t, x + z - u, y + z - w
    d = 8 * x * y * z + 2 * a * b * c - 2 * (x * c * c + y * b * b + z * a * a)
    assert d > 0
    return d


def root(n):
    return F(isqrt(n * SCALE**2), SCALE)


def inverse(a, bound):
    """Invert the rounded matrix over Q. Bound the true inverse by perturbation."""
    n = len(a)
    assert n == 14 and all(len(row) == n for row in a)
    m = [
        list(row) + [F(i == j) for j in range(n)]
        for i, row in enumerate(a)
    ]
    for j in range(n):
        i = next(i for i in range(j, n) if m[i][j])
        m[i], m[j] = m[j], m[i]
        p = m[j][j]
        m[j] = [z / p for z in m[j]]
        for i in range(n):
            if i != j:
                m[i] = [z - m[i][j] * y for z, y in zip(m[i], m[j], strict=True)]
    h = [r[n:] for r in m]
    # Each entry error is at most 1/SCALE, also for a difference of two floors.
    k = max(sum(map(abs, row)) for row in h)
    assert k < bound and k * n < SCALE
    return h


def certify(prices, weights):
    groups = defaultdict(list)
    for s in sorted(weights):
        u = tuple(prices[s, n] for n in R)
        w = tuple(map(rotate, u))
        groups[s[2], min(u, w, tuple(map(rotate, w)))].append(s)
    for c in (1, 2):
        reps = [g[0] for (door, _), g in groups.items() if door == c]
        assert len(reps) == 14
        volume = [[F(1)] * len(reps)] + [
            [root(determinant(prices[s, n])) for s in reps] for n in VOLUME
        ]
        inverse(volume, 50000)

    edges = [(g[0], s) for g in groups.values() for s in g[1:]]
    assert len(edges) == 14

    def column(n):
        a = {s: root(B["area"](prices[s, n])) for s in weights}
        return [a[y] - a[x] for x, y in edges]

    m = list(zip(*(column(n) for n in BASIS), strict=True))
    h = inverse(m, 30)
    b = column(3)
    w = [-sum(x * y for x, y in zip(row, b, strict=True)) for row in h]
    assert all(F(70, 100) < x < 3 for x in w)
    # True solution of M w = -b differs by less than 1/100 in max norm.
    assert F(30 * (1 + 14 * 3), SCALE - 14 * 30) < F(1, 100)
    print("14 volume classes per outlet. 15 budgets positively span all 14 differences.")


def compare(panel, banks, weights, prices):
    # Both inside pairs on exactly the same marked records, after warm-up.
    books = [list(B["W"]["G"]["routes"](panel, bank))[6:] for bank in banks]
    for c in (0, 1):
        triple = B["triple"](c)
        assert [weights[s] for s in triple] == [2, 3, 7]
        for slot, expected in ((1, [2, 3, 7]), (3, [3, 2, 7])):
            def code(s):
                return (s[0] - 1) % 3, (s[slot] - 1) % 3

            labels = list(map(code, triple))
            tables = [
                Counter((last[0], last[slot]) for _, end, last in rows if end == (33, c))
                for rows in books
            ]
            ref = tables[0]
            assert ref.total() == 108 and len(ref) == 8
            assert [ref[x] for x in labels] == [3 * n for n in expected]
            for j, t in enumerate(tables[1:]):
                check = ref.copy()
                if j // 4 == c:
                    i = (j % 4) // 2
                    step = 1 if j % 2 == 0 else -1
                    check[labels[i]] -= step
                    check[labels[i + 1]] += step
                assert t == check

        for n in R:
            a, b, d = [prices[s, n] for s in triple]
            assert (rotate(a), rotate(b), rotate(d)) == (b, d, a)
            assert determinant(a) == determinant(b) == determinant(d)
            for u, v in ((a, b), (b, d), (d, a)):
                x, y, z, t, h, w = u
                assert 4 * z * t - (x + w - y - h) ** 2 == B["area"](v)
        assert [
            [B["area"](prices[s, n]) for s in triple] for n in (3, 5, 14)
        ] == [
            [95, 95, 120],
            [360, 360, 360] if c == 0 else [280, 288, 280],
            [2464, 2484, 2464] if c == 0 else [2688, 2688, 2688],
        ]
    print("Both outlets. Same area change, opposite entropy signs for the two inside pairs.")


def main():
    raw = decompress((HERE / "budgets.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == B["DIGEST"]
    banks, purchases = json.loads(raw)
    panel = B["Q"]["census"]()[0]
    assert list(panel["sites"]) == [0, 7, 33, 65]
    weights = B["registered"](panel, banks)
    prices = B["surveys"](panel, purchases)
    assert len(weights) == 42 and set(prices) == {(s, n) for s in weights for n in R}
    certify(prices, weights)
    compare(panel, banks, weights, prices)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        raise SystemExit("Run with assertions enabled, no arguments.")
    main()
