"""Test 3's door entropy conditioned on a new spending maximum."""

from fractions import Fraction as Q
from functools import cache
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE / "cycles.py"))
SITE = list(C["D"]).index(3)


def profile(words, net):
    flags = bytearray()
    counts = [[0] * 3 for _ in range(2)]
    spent = high = 0
    for book in words:
        for code in bytes.fromhex(book[SITE]):
            if code >= 3:
                spent -= 1
                continue
            spent += 1
            flag = spent > high
            high = max(high, spent)
            flags.append(flag)
            assert code == (len(flags) + 1) % 3
            counts[flag][code] += 1
    assert high == spent == net == sum(counts[1])
    assert len(flags) % 3 == 0
    return counts, flags


def logarithm(z):
    # ln((1+z)/(1-z)) and a geometric tail.
    assert 0 <= z <= Q(1, 3)
    s = 2 * sum(z**j / j for j in range(1, 25, 2))
    return s, s + 2 * z**25 / (25 * (1 - z * z))


@cache
def bits(n):
    k = n.bit_length() - 1
    u, v = logarithm(Q(n - 2**k, n + 2**k))
    a, b = logarithm(Q(1, 3))
    return k + u / b, k + v / a


def entropy(table):
    def bound(side):
        total = sum(
            sum(row) * bits(sum(row))[side]
            - sum(n * bits(n)[1 - side] for n in row if n)
            for row in table
        )
        return total / sum(map(sum, table))

    return bound(0), bound(1)


def blocks():
    common = {}
    panels = C["panel"]()
    assert [k[0] for k, *_ in panels] == [False, True]
    for key, *rows in panels:
        assert key[1:] == [0, 0, 0, 113, 118]
        assert [r[0][1] for r in rows] == [2, 3, 4, 317, 723]
        for purchase, start, *laps in rows:
            x = purchase[1]
            assert purchase == [3, x, 10, 1040 - x] and start == [121, 122]
            assert len(laps) == 104
            table, flags = profile((w for w, _ in laps), 104 * x)
            assert common.setdefault(x, flags) == flags
            assert len(flags) == 60216 + 87 * x
            n = [sum(len(m[i]) for _, m in laps) for i in (0, 1)]
            assert n == [9984 + 12 * x, 22464 - 12 * x]
            if x <= 4:
                assert (
                    table[1] == [[62, 62, 84], [78, 114, 120], [100, 152, 164]][x - 2]
                )
                lo, hi = entropy(table)
                rounded = [1584908397, 1584837864, 1584751916][x - 2]
                assert rounded - Q(1, 2) < lo * 10**9 < hi * 10**9 < rounded + Q(1, 2)
                yield lo, hi


def delayed(name, x, k, hold, switches, marks, tables):
    lib = run_path(str(HERE / (name + ".py")))
    panels = C["W"]["R"]["read"](HERE / (name + ".json.gz"), lib["DIGEST"])
    assert [key[0] for key, *_ in panels] == [False, True]
    common = {}
    for key, *rows in panels:
        assert key[1:] == [0, 0, 0, 113, 118]
        for (grant, delayed, trigger), start, _, words, _ in rows:
            assert start == [121, 122]
            _, flags = profile([words], grant)
            assert common.setdefault((grant, delayed, trigger), flags) == flags
        selected = [r for r in rows if r[0] in ([x, hold, k], [x, hold + 1, k])]
        assert [r[0][1] for r in selected] == [hold, hold + 1]
        a, b = [profile([r[3]], x) for r in selected]
        assert (a[0], b[0]) == tables
        assert [
            i for i, (u, v) in enumerate(zip(a[1], b[1], strict=True), 1) if u != v
        ] == switches
        assert [(a[1][i - 1], b[1][i - 1]) for i in switches] == [(1, 0), (0, 1)]
        assert [
            next((i, u, v) for i, (u, v) in enumerate(zip(*pair), 1) if u != v)
            for pair in zip(*(r[4] for r in selected), strict=True)
        ] == marks
        h, g = entropy(a[0]), entropy(b[0])
        if x == 312:
            assert Q(128662, 100000) < h[0] < h[1] < Q(128663, 100000)
            assert Q(128874, 100000) < g[0] < g[1] < Q(128875, 100000)
        else:
            assert a[0] == b[0]


def check():
    assert C["D"][3] == (8, 10, 0)
    a, b, c, d, e, f = blocks()
    assert (a, b, c) == (d, e, f)
    assert a[0] > b[1] and b[0] > c[1]
    lower = (a[0] - b[1]) / (b[1] - c[0])
    upper = (a[1] - b[0]) / (b[0] - c[1])
    assert Q(82063, 100000) < lower < upper < Q(82064, 100000) < Q(719, 721)
    delayed(
        "reserve",
        312,
        220,
        8,
        [588, 677],
        [(93, 213, 216), (95, 213, 210)],
        ([[168, 84, 276], [112, 196, 4]], [[167, 85, 276], [113, 195, 4]]),
    )
    delayed(
        "phase",
        208,
        150,
        13,
        [377, 476],
        [(74, 207, 210), (61, 180, 177)],
        ([[174, 126, 245], [77, 125, 6]],) * 2,
    )
    print("Ratio of entropy changes", float(lower), float(upper), "both priorities")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
