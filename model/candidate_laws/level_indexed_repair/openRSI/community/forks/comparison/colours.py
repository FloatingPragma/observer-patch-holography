"""Can the same clock ratio at 96 and 38 fit two views at 33?"""

from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
from math import isqrt
from pathlib import Path
from runpy import run_path
import json
import sys

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE / "calls.py"))
PERIODS = (123, 703, 8)
RATES = (F(1, 3), F(13, 20), F(0))


def policy(name):
    assert name == "D0"
    rows = C["policy"]("D2")
    rows[7] = [0, 0]
    return rows


def acquire():
    return C["acquire"](("D0",), (PERIODS,), policy)


DIGEST = "42b10fc2c6374c717af48ebc5a562f3bf6ccb554b4e6056af6150366550ba673"
SCALE = 10**20


def read(repeat):
    old = decompress((C["HERE"] / "calls.gz").read_bytes())
    assert sha256(old).hexdigest() == C["DIGEST"]
    raw = decompress((HERE / "colours.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    if repeat:
        assert acquire() == raw
    index = C["NAMES"].index("D2")
    both = []
    assert C["ARMS"] == (96, 38, 0)
    for (books, peers, first, _), earlier, (row,) in zip(
        C["SRC"]["captures"](), json.loads(old), json.loads(raw), strict=True
    ):
        start = {
            u: (first[u] + sum(w.count(i) for i in range(3))) % 3
            for u, w in books.items()
        }
        original = earlier[index]
        d2 = C["read"]("D2", C["PERIODS"][index], start, peers, original)
        d0 = C["read"]("D0", PERIODS, start, peers, row, policy, rates=RATES)
        assert d0[:2] == d2[:2] and d0[2] == bytes([1, 0, 1, 0, 0, 1, 0, 0])
        assert tuple(map(sum, d0)) == (48, 329, 3)
        assert tuple(map(sum, d2)) == (48, 329, 39)
        lengths = []
        for bundle in (row, original):
            events = bytes.fromhex(bundle[1][C["SITES"].index(33)])
            assert [events.count(i) for i in range(3)] == [703] * 3
        for root in (96, 38):
            for u in C["subtree"](root, 33):
                pos = C["SITES"].index(u)
                assert row[1][pos] == original[1][pos]
                assert [x for x in row[0] if x[0] == u] == [
                    x for x in original[0] if x[0] == u
                ]
            suffix = bytes.fromhex(row[1][C["SITES"].index(root)])
            lengths.append(len(suffix))
        assert lengths == [1644, 1974]
        print("matched local entries at 96 and 38", lengths)
        both.append((d0, d2))
    assert len(both) == 2 and both[0] == both[1]
    return both[0]


def root(x):
    n = F(isqrt(x.numerator), isqrt(x.denominator))
    assert n * n == x
    return n


def gap(t, g):
    # Enclose 1 - t/sqrt(g) in a rational interval, including t<0.
    v = t * t / g
    n = isqrt(SCALE * SCALE * v.numerator // v.denominator)
    assert 0 < n and n + 1 < SCALE
    if t < 0:
        return 1 + F(n, SCALE), 1 + F(n + 1, SCALE)
    return 1 - F(n + 1, SCALE), 1 - F(n, SCALE)


def quotient(x, y):
    assert min(*x, *y) > 0
    return x[0] / y[1], x[1] / y[0]


def table(words):
    counts = C["totals"](words)
    full = sum(counts.values())
    freq = {k: F(v, full) for k, v in counts.items()}
    print("trials", full)
    # Work from the six measured contact frequencies. Withhold pair 96 and 0.
    b, a, c, m, held, n, V = C["contacts"](freq)
    X, Y = root(b * a - m), root(a * c - n)
    D = root(m * n - a * V)
    out, signals = {}, {}
    rates = tuple(F(sum(w), len(w)) for w in words)
    for sx in (-1, 1):
        for sy in (-1, 1):
            for side in (-1, 1):
                x, y = sx * X, sy * Y
                z = (x * y + side * D) / a
                assert a > 0 and m > 0 and V > 0
                assert (
                    a * b * c + 2 * x * y * z - a * z * z - b * y * y - c * x * x == V
                )
                assert (z > 0) == (side == 1)
                out[sx, sy, side] = quotient(gap(y, a * c), gap(z, b * c))
                other = (gap(y, a * c), gap(z, b * c), gap(x, a * b))
                signals[sx, sy, side] = tuple(
                    (r * g[0], r * g[1]) for r, g in zip(rates, other, strict=True)
                )
                assert (b * c - z * z == held) == (sx * sy == side)
    return out, signals


def ratio(a, b):
    twice = quotient(a, b), quotient(b, a)
    return tuple(max(v) for v in zip(*twice, strict=True))


def check(repeat=False):
    (first, f0), (second, f2) = map(table, read(repeat))
    rows = {(i, j): ratio(x, y) for i, x in first.items() for j, y in second.items()}
    assert len(rows) == 64
    plus = (1, 1, 1)
    minus = (1, 1, -1)
    acute = [(i, j) for i, j in rows if j[1] == 1]
    assert len(acute) == 32
    for i in (plus, minus):
        print("K", i, float(first[i][0]), float(second[i][0]))
        for j in (plus, minus):
            print("drift", i, j, float(rows[i, j][0]))
    ordered = sorted((v, k) for k, v in rows.items())
    oriented = [(v, k) for v, k in ordered if k in acute]
    print("least three", [(float(v[0]), k) for v, k in ordered[:3]])
    print("least three with 38 to 0 acute", [(float(v[0]), k) for v, k in oriented[:3]])
    print("under 2 percent", [k for v, k in ordered if v[0] < F(51, 50)])

    def decimal(box, digits):
        scale = 10**8
        assert F(digits, scale) <= box[0] <= box[1] < F(digits + 1, scale)

    assert oriented[0][1] == (plus, plus)
    assert ordered[0][1] == ((1, -1, -1), (1, -1, -1))
    decimal(ordered[0][0], 100557920)
    decimal(oriented[0][0], 101888248)
    decimal(oriented[1][0], 102561270)
    decimal(first[plus], 108275957)
    decimal(second[plus], 106269328)
    decimal(first[minus], 58850703)
    decimal(second[minus], 64913594)
    decimal(rows[minus, minus], 110302155)
    decimal(rows[plus, minus], 166800124)
    decimal(rows[minus, plus], 180574439)
    all_minus = (-1, -1, -1)
    other = (1, -1, -1)
    small = {(i, j) for (i, j), v in rows.items() if v[1] < F(51, 50)}
    assert small == {
        (plus, plus),
        (all_minus, all_minus),
        (other, other),
        (plus, all_minus),
    }
    assert all(rows[k][0] > F(51, 50) for k in rows if k not in small)
    assert first[plus][0] > second[plus][1]
    assert first[other][1] < second[other][0]
    # Compare all three frequency ratios. Take the largest of the pair factors.
    spread = []
    for i, j in rows:
        shifts = [quotient(x, y) for x, y in zip(f2[j], f0[i], strict=True)]
        lo, hi = zip(*shifts, strict=True)
        spread.append(((max(lo) / min(hi), max(hi) / min(lo)), (i, j)))
    spread.sort()
    print("All three ratios", [(float(v[0]), k) for v, k in spread[:2]])
    assert spread[0][1] == (plus, plus)
    decimal(spread[0][0], 117774940)
    decimal(spread[1][0], 120040237)
    assert spread[0][0][1] < F(6, 5) < spread[1][0][0]
    assert all(v[0] > 1 for v in rows.values())
    assert rows[plus, plus][1] < F(51, 50)
    assert all(rows[k][0] > F(51, 50) for k in acute if k != (plus, plus))
    assert rows[minus, minus][0] > F(11, 10)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--acquire"]):
        raise SystemExit("Enable assertions. Use --acquire for native comparison.")
    check("--acquire" in sys.argv)
