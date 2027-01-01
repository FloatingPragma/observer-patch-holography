"""Least maximum budget for a common midpoint mixture on the C=1 records."""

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
INSIDE = run_path(str(HERE / "inside.py"))
M, B = INSIDE["M"], INSIDE["B"]
BIDS = (3, 5, 10, 12, 17, 22, 24, 25, 26, 29, 31, 32, 33, 34, 37, 38)
SCALE = 10**16


def root(n):
    return F(isqrt(n * SCALE**2), SCALE)


def inverse(cols):
    n = len(cols)
    rows = [
        list(row) + [F(i == j) for j in range(n)]
        for i, row in enumerate(zip(*cols, strict=True))
    ]
    assert n == len(rows) == 16
    for k in range(n):
        i = next(i for i in range(k, n) if rows[i][k])
        rows[i], rows[k] = rows[k], rows[i]
        rows[k] = [x / rows[k][k] for x in rows[k]]
        for i in range(n):
            if i != k:
                rows[i] = [
                    x - rows[i][k] * y for x, y in zip(rows[i], rows[k], strict=True)
                ]
    out = [row[n:] for row in rows]
    assert max(sum(map(abs, r)) for r in out) < 16000
    return out


def main():
    raw = decompress((HERE / "budgets.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == B["DIGEST"]
    banks, purchases = json.loads(raw)
    panel = B["Q"]["census"]()[0]
    weights = B["registered"](panel, banks)
    prices = B["surveys"](panel, purchases)
    marks = INSIDE["read"](panel, banks[0], B["plans"]()[0][0])[0]
    INSIDE["census"](panel, marks, weights)
    M["certify"](prices, weights)
    rot = M["rotate"]
    leaves = INSIDE["LEAVES"]
    assert leaves == (7, 65, 33)
    groups = defaultdict(list)
    payee = {}
    for s in sorted(weights):
        v = INSIDE["flags"](panel, s)
        if 0 in v[1:]:
            continue
        payee[s] = v[0]
        p = tuple(prices[s, n] for n in M["R"])
        q = tuple(map(rot, p))
        groups[s[2], min(p, q, tuple(map(rot, q)))].append(s)
    assert len(payee) == 24 and Counter(map(len, groups.values())) == {1: 6, 2: 6, 3: 2}
    # Retain two cut comparisons between the first two members of each class.
    rows = []
    for g in groups.values():
        if len(g) == 1:
            continue
        x, y = g[:2]
        rows.extend((x, y, j) for j in leaves[:2])
        for s in g:
            v = tuple(prices[s, n] for n in M["R"])
            for _ in range(3):
                if v == tuple(prices[x, n] for n in M["R"]):
                    break
                v = tuple(map(rot, v))
            else:
                raise AssertionError
        if len(g) == 3:
            assert set(g) == set(B["triple"](x[2] - 1))
            assert [payee[t] for t in B["triple"](x[2] - 1)] == [65, 7, 33]
            a, b, c = B["triple"](x[2] - 1)
            for n in M["R"]:
                assert (
                    rot(prices[a, n]) == prices[b, n]
                    and rot(prices[b, n]) == prices[c, n]
                )

    def numerator(s, j, n):
        k, r = divmod(n - 1, 18)
        v = tuple(
            u + k * w for u, w in zip(prices[s, r + 1], prices[s, 18], strict=True)
        )
        for _ in range(leaves.index(j)):
            v = rot(v)
        return B["area"](v)

    cols = {}
    for n in range(1, 39):
        cols[n] = [
            root(numerator(x, j, n)) - root(numerator(y, j, n)) for x, y, j in rows
        ]
        if n % 9 == 0:
            assert all(numerator(x, j, n) == numerator(y, j, n) for x, y, j in rows)
    rhs = [int(payee[y] == j) - int(payee[x] == j) for x, y, j in rows]
    inv = inverse([cols[n] for n in BIDS])

    def solve(v):
        z = [sum(x * y for x, y in zip(row, v, strict=True)) for row in inv]
        assert max(map(abs, z)) < 10000
        assert F(16000 * (1 + 16 * 10000), SCALE - 16 * 16000) < F(1, 100)
        return z

    fit = solve(rhs)
    assert min(fit) > 6 and max(fit) < 45 and fit[-1] > 29
    for n in range(1, 38):
        if n == 30:
            # The 30 column is an exact positive multiple of the 12 column.
            assert all(
                (numerator(t, j, 12), numerator(t, j, 30))
                in {(1823, 11759), (1920, 12000)}
                for x, y, j in rows
                for t in (x, y)
            )
        elif n not in BIDS and n % 9:
            assert solve(cols[n])[-1] < F(-2, 5)
    print("Minimum largest budget 38. Positive coefficients on", BIDS)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        raise SystemExit("Enable assertions. No options.")
    main()
