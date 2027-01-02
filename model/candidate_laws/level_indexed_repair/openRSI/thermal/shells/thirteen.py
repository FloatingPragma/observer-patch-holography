"""Four paths require thirteen preceding advances at 40. See THIRTEEN.md."""

from collections import Counter
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
N = 10**9
UNIT = Q(912471, N)
LEFT = (Q(1, 66) - 2 * UNIT, UNIT, UNIT)
SPECIAL = {((k - 1) % 3, ("000101" * 3)[k : k + 13]) for k in range(6)}
PRICES = {
    (0, "010"): 8355203,
    (1, "010"): 2502332,
    (1, "110"): 39843870,
    (2, "000"): 2144967,
    (2, "100"): 17192116,
    (2, "101"): 50048966,
    (2, "110"): 62399029,
    (2, "111"): 47788785,
}


def marks(row):
    _, start, *laps = row
    assert start == [121, 122]
    return tuple(
        [0] + [v - start[1 - i] for _, m, *_ in laps for v in m[i]] for i in (0, 1)
    )


def witness(f, g):
    assert (f[185], g[439], g[721], f[383]) == (373, 194, 365, 853)
    for k in range(2, len(g)):
        assert g[k] - g[k - 1] in (0, 3)
    for stream, depth, i, j, k, h in [
        (f, 18, 185, 194, 365, 383),
        (g, 12, 373, 439, 721, 853),
    ]:

        def word(a, b):
            return Counter(
                (m % 3, tuple(stream[n] > stream[n - 1] for n in range(m - depth, m)))
                for m in range(a + 1, b + 1)
            )

        part = word(i, j)
        assert word(k, h) == part + part
    assert all(f[i] > f[i - 1] for i in [*range(168, 194), *range(348, 383)])
    for start, end, adv in [
        (362, 438, [381, 404, 427]),
        (710, 852, [721, 744, 767, 790, 813, 836]),
    ]:
        assert [i for i in range(start, end + 1) if g[i] > g[i - 1]] == adv


def paths(graph, seven, rev, row):
    # Concatenate the local books only. No extra controller arrows.
    words = [a + b for a, b in zip(row[2][0], row[3][0], strict=True)]
    pred, _, order = graph(seven, rev, words)
    pairs = ((6, 4), (158, 166), (191, 421), (185, 373), (383, 853))
    back = ((159, 155), (174, 158), (439, 194), (721, 365))
    for u, v, expected in [(19, 40, pairs), (40, 19, back)]:
        latest = {}
        for event in order:
            j = max((latest[e] for e in pred[event]), default=0)
            station, index = event
            if station == v and index % 2:
                j = (index + 1) // 2
            latest[event] = j
        for local, reported in expected:
            assert latest[u, 2 * local - 1] == reported


def slots(g):
    memory = "1" * 7 + "111011"
    yield None
    yield None
    for j in range(2, len(g)):
        phase = j % 3
        old = 4 * phase + int(memory[-2:], 2)
        if phase == 1 and memory[-6:] == "010111":
            old = 12
        if phase == 0 and memory[-6:] == "110110":
            old = 13
        new = None
        if "0000" in memory or (phase, memory) in SPECIAL:
            new = (phase, memory[-1] + memory[-7] + memory[-13])
        yield old, new
        memory = memory[1:] + str(int(g[j] > g[j - 1]))


def frozen(f, g, word, prices):
    def a(i, k):
        return sum(LEFT[h % 3] for h in range(i + 1, k + 1))

    def b(j, n, e):
        return Q(sum(prices[word[h][0]] + e for h in range(j + 1, n + 1)), N)

    assert (f[6], g[159], f[158]) == (4, 155, 166)
    assert b(4, 159, 120) / a(6, 155) < Q(1049, 1000)
    assert b(159, 166, -120) / a(155, 158) > Q(1225, 1000)
    assert (g[174], f[191]) == (158, 421)
    assert b(4, 174, 120) / a(6, 158) < Q(1062, 1000)
    assert b(174, 421, -120) / a(158, 191) > Q(2184, 1000)
    assert 2184 * 83**2 > 1062 * 117**2


def control(f, g, word, prices):
    assert [j for j in range(2, len(g)) if word[j][1] is None] == [2, 3, 4, 5]
    assert [word[j][0] for j in range(2, 6)] == [11, 13, 4, 8]
    t = isqrt(N * N * 432 // 150)
    assert 150 * t * t <= 432 * N * N < 150 * (t + 1) ** 2
    left = [None, Q(0)]
    for i in range(2, 194):
        left.append(left[-1] + LEFT[i % 3] * Q(198, 192))
    assert left[-1] == 1

    def lo(i):
        return int(left[i] * t)

    def hi(i):
        return int(left[i] * (t + 1)) + 1

    prior = None
    for h in range(104):
        block = word[432 * h + 2 : 432 * h + 434]
        assert len(block) == 432 - (h == 103)
        if h == 1:
            prior = block
        if h >= 2:
            assert block == prior[: len(block)]
        y = [None, -1387137]
        err = [None, 0]
        for old, new in block:
            if new is None:
                rate, epsilon = prices[old], 120
            else:
                rate = PRICES.get(new, 209769)
                epsilon = 600 if new in ((1, "101"), (2, "101")) else 0
            assert rate > epsilon
            y.append(y[-1] + rate)
            err.append(err[-1] + epsilon)
        if h < 103:
            keys = [key for _, key in block]
            assert keys.count((1, "101")) == (h == 0)
            assert keys.count((2, "101")) == (h > 0)
            assert t + 1 - 45 < y[-1] - y[1] < t + 45
        assert max(err[1:]) <= 1080
        slack = 208000
        for i in range(1, 193):
            j = f[h * 192 + i] - h * 432
            if j > 0:
                assert lo(i) - y[j] - err[j] > slack
        for j in range(1, 433):
            i = g[h * 432 + j] - h * 192
            if i > 0:
                assert y[j] - err[j] - hi(i) > slack
        assert max(hi(192), y[432] + err[432]) + slack < t + y[1]


def verify(directory=HERE):
    s = run_path(str(directory / "six_cuts.py"))
    old = run_path(str(directory / "one_more_price.py"))
    wide = s["S"]["S"]
    read = s["READ"]
    short = read(directory / "six_cuts.json.gz", s["DIGEST"])
    seven = read(directory / "seven.json.gz", s["S"]["DIGEST"])
    panels = read(directory / "wide.json.gz", wide["DIGEST"])
    for rev, (key, *rows), eight, earlier in zip(
        (False, True), panels, short, seven, strict=True
    ):
        assert key == earlier[0] == eight[0] == [rev, 0, 0, 0, 113, 118]
        seen = set()
        for row in [*[a[0] for a in earlier[1:]], eight[8]]:
            _, g = marks(row)
            for oldkey, update in list(slots(g))[2:]:
                assert update is None
                seen.add(oldkey)
        assert seen == set(range(14))
        row = rows[1]
        assert row[0] == [8, 260, 23, 780] and len(row[2:]) == 104
        assert all(tuple(map(len, m)) == (192, 432) for _, m in row[2:])
        assert eight[10][0] == [0, 0, 260, 0, 0, 780]
        assert all(a == b[:2] for a, b in zip(row[2:8], eight[10][2:], strict=True))
        assert s["verify"](eight[10], rev) == (192, 432)
        f, g = marks(row)
        paths(run_path(str(directory / "two_links.py"))["graph"], s["S"], rev, row)
        witness(f, g)
        word = list(slots(g))
        frozen(f, g, word, old["PRICES"])
        control(f, g, word, old["PRICES"])
        print("Reversed", rev, "twelve excluded, thirteen fit on 104 purchases.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    verify()
