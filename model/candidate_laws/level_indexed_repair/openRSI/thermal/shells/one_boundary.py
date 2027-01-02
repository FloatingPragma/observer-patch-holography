"""The reading forced by the delivered marks alone. See ONE_BOUNDARY.md."""

from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent

# (row, 19 index, 40 index, signed multiplier of date19 - date40)
TERMS = (
    (1, 27, 22, 9329),
    (1, 20393, 15451, -159),
    (1, 198, 151, -9170),  # unobserved cross-clock comparison
    (4, 169, 130, 3299),
    (4, 20562, 14962, 84),
    (4, 77, 43, -3383),
    (6, 20562, 14962, 437),
    (6, 77, 43, -437),
    (7, 169, 130, 305),
    (7, 20459, 14869, -38),
    (7, 20471, 14875, -267),
)


def prices(m, i):
    return i % 3, m[i] - m[i - 1]


def control(f, g, r):
    # Unconverted dates. Use integer squares for comparison in 19's units.
    a = [0, 495000]
    b = [0, 0]
    for i in range(2, len(f)):
        a.append(a[-1] + (1000 if i % 3 else 500000))
    for j in range(2, len(g)):
        phase, jump = prices(g, j)
        step = ((318197, 500000), (1000, 383792), (9884, 396423))[phase][jump == 3]
        b.append(b[-1] + step)
    assert all(r * a[i] ** 2 > 150 * b[j] ** 2 for i, j in enumerate(f) if j > 0)
    assert all(150 * b[j] ** 2 > r * a[i] ** 2 for j, i in enumerate(g) if i > 0)
    if r == 150:
        assert a[198] - a[197] == 500000 and b[151] - a[197] == 6000
        assert Q(b[151] - a[197], a[198] - a[197]) == Q(3, 250)


def signed_reply(s, laps, rev):
    # Follow the same edge use at both ends. Positions below count postings.
    books = {u: b"".join(s["event"](words, u) for words, _ in laps[:2]) for u in s["D"]}

    def edge(u, i, v, j, index):
        send = s["D"][u].index(v)
        collect = 3 + s["W"]["SLOTS"][rev, v].index(u)
        assert books[u][i - 1] == send and books[v][j - 1] == collect
        assert books[u].count(send, 0, i) == books[v].count(collect, 0, j) == index

    edge(8, 1081, 19, 393, 197)
    edge(19, 394, 8, 1082 if rev else 1083, 66)
    edge(8, 1087, 19, 395, 198)
    edge(8, 1089, 21, 555, 198)
    edge(21, 556, 38, 483, 93)
    edge(38, 484, 23, 874, 81)
    edge(23, 878, 40, 301, 151)
    assert Q(5503, 9170) / Q(3667, 9170) > Q(3, 2)
    assert 1 - Q(3667, 5503) > Q(1, 3)


def check():
    s = run_path(str(HERE / "seven.py"))
    data = s["S"]["T"]["READ"](HERE / "seven.json.gz", s["DIGEST"])
    assert [key for key, *_ in data] == [
        [rev, 0, 0, 0, 113, 118] for rev in (False, True)
    ]
    for key, *rows in data:
        assert len(rows) == 7
        offsets = Counter()
        costs = Counter()
        for n, ((_, start, *laps), _) in enumerate(rows, 1):
            r = 150 if n == 1 else 147 if n <= 3 else 144
            assert start == [121, 122] and len(laps) == 104
            assert all(tuple(map(len, raw)) == (198, r) for _, raw in laps)
            f, g = [
                [0] + [v - start[1 - side] for _, raw in laps for v in raw[side]]
                for side in (0, 1)
            ]
            if n == 1:
                signed_reply(s, laps, key[0])
            control(f, g, r)
            for row, i, j, w in TERMS:
                if row != n:
                    continue
                if (row, i, j) == (1, 198, 151):
                    assert g[j] == 197 and f[i] == 148 and prices(f, i) == (0, 0)
                elif w > 0:
                    assert f[i] >= j
                else:
                    assert g[j] >= i
                offsets[row] += w
                for group, m, last, weight in (
                    (0, f, i, w),
                    (1 if n == 1 else 2, g, j, -w),
                ):
                    for t in range(2, last + 1):
                        costs[(group,) + prices(m, t)] += weight
        assert not any(offsets.values())
        columns = [(phase, step) for phase in range(3) for step in (0, 3)]
        assert all(
            (phase, step) in columns or amount == 0
            for (_, phase, step), amount in costs.items()
        )
        a, b, c = ([costs[(group,) + col] for col in columns] for group in (0, 1, 2))
        assert a == [-5503, -84, -5184, -1083, -50, -9821]
        assert b == [113526, 1098521, 1017000, 195047, 884816, 327231]
        assert c == [-111240, -1076365, -996464, -191141, -866966, -320639]
        assert max(Q(x, -y) for x, y in zip(b, c)) == Q(127125, 124558)
        assert Q(127125, 124558) ** 2 < Q(25, 24)
        assert Q(-a[0], 9170) > Q(3, 5)
        print(
            "Reversed",
            key[0],
            "ten paths verified, 40[151] in first 2/5. Control: 3/250.",
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
