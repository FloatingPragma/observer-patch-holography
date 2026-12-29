"""Decode every timed issue and receipt and test the common-age diffusion prediction."""

from collections import Counter
from fractions import Fraction as F
import gzip
from itertools import product
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
SHAPES = ((2, 1, -1, -2, -1, 1), (2, -1, -1, 2, -1, -1), (2, -2, 2, -2, 2, -2))


def roots():
    # Last paid door (one behind the next ready door) must reach an exit
    # within six links from every vertex; no root is chosen at the source.
    out = []
    for h in product(range(3), repeat=6):
        nxt = [((i - 1) % 6, (i + 1) % 6, 6 + i)[(k - 1) % 3] for i, k in enumerate(h)]
        walk = list(range(6))
        for _ in range(6):
            walk = [nxt[u] if u < 6 else u for u in walk]
        if min(walk) >= 6:
            out.append(h)
    assert len(out) == 320
    return out


def book(words, chart, ticks):
    paid, received = Counter(), Counter()
    history = [[] for _ in words]
    gate = 0
    arrival = None
    for u, raw in enumerate(words):
        for code in bytes.fromhex(raw):
            assert code < 6
            if code < 3:
                assert u in (*range(6), 12)
                v = chart[u][0][code]
                paid[u, v] += 1
                history[u].append((1, v))
            else:
                v = chart[u][1][code - 3]
                received[v, u] += 1
                history[u].append((0, v))
                if u == 6:
                    if v == 12:
                        gate += 1
                    else:
                        assert v == 0 and arrival is None
                        arrival = gate
    assert paid == received and gate == ticks
    assert all(paid[12, v] == ticks for v in chart[12][0])
    assert len(history[12]) == 3 * ticks and all(
        step == history[12][j % 3] for j, step in enumerate(history[12])
    )
    assert not set(chart[12][0]).intersection(range(6))
    return [tuple(op for op in row if op != (0, 12)) for row in history[:12]], arrival


def strand(hist, h, src):
    next_door = list(h)
    path = [src]
    requested = [[] for _ in hist]
    while (u := path[-1]) < 6:
        v = ((u - 1) % 6, (u + 1) % 6, 6 + u)[next_door[u]]
        requested[u].append((1, v))
        requested[v].append((0, u))
        path.append(v)
        next_door[u] = (next_door[u] + 1) % 3
        assert len(path) < 30
    assert all(tuple(row) == obs for row, obs in zip(requested, hist, strict=True))
    return tuple(next_door), tuple(path)


def inspect(lv, trees):
    d = json.loads(gzip.decompress((HERE / f"level{lv}.json.gz").read_bytes()))
    prior = HERE.parents[1] / ("small.json.gz" if lv == 1 else "books.json.gz")
    original = json.loads(gzip.decompress(prior.read_bytes()))
    assert d["names"][:13] == original["sites"][:13]
    assert len(d["names"]) == 15 and len(set(d["names"])) == 15 and d["ticks"] == 16
    cases = [book(w, d["chart"], d["ticks"]) for w in d["books"]]
    assert all(len(indices) == 6 * 320 for indices in d["runs"].values())
    static = [[0] * 6 for _ in range(6)]
    nextsets = [set() for _ in range(6)]
    histograms = {s: [Counter() for _ in range(6)] for s in d["runs"]}
    assert set(histograms) == {"clock-first", "science-first", "divided"}
    for j, h in enumerate(trees):
        for src in range(6):
            trajectories = set()
            for schedule, indices in d["runs"].items():
                hist, date = cases[indices[6 * j + src]]
                after, path = strand(hist, h, src)
                trajectories.add(path)
                length = len(path) - 1
                expect = {
                    "clock-first": length + 1,
                    "science-first": length,
                    "divided": 1 + length // 3,
                }[schedule]
                if path[-1] == 6:
                    assert date == expect
                    histograms[schedule][src][date] += 1
                else:
                    assert date is None
            assert len(trajectories) == 1
            static[path[-1] - 6][src] += 1
            nextsets[src].add(after)
    assert all(z == set(trees) for z in nextsets)
    assert static[0] == [144, 56, 24, 16, 24, 56]
    # All 36 entries satisfy A G = I with G=static/320, without fitting.
    for u, src in product(range(6), repeat=2):
        assert 3 * static[u][src] - static[u - 1][src] - static[(u + 1) % 6][
            src
        ] == 320 * (u == src)
    return histograms


def contrast(h, gate, shift):
    return [
        sum(
            shape[(i - shift) % 6] * sum(n for t, n in a.items() if t < gate)
            for i, a in enumerate(h)
        )
        for shape in SHAPES
    ]


def main():
    trees = roots()
    data = inspect(1, trees)
    assert inspect(202, trees) == data
    for schedule, h in data.items():
        end = contrast(h, 17, 0)
        assert end == [320, 160, 128] and contrast(h, 17, 1) == [160, -80, -128]
        gate = {"clock-first": 3, "science-first": 2, "divided": 2}[schedule]
        residual = [1 - F(c, a) for c, a in zip(contrast(h, gate, 0), end, strict=True)]
        rotated = [
            1 - F(c, a)
            for c, a in zip(contrast(h, gate, 1), contrast(h, 17, 1), strict=True)
        ]
        if schedule != "divided":
            assert residual == rotated == [F(9, 20), F(-1, 10), F(-3, 8)]
            assert residual[1] < residual[0] ** 2
        else:
            assert residual == [F(17, 80), F(3, 8), F(13, 16)]
            assert rotated == [F(-17, 160), F(81, 80), F(13, 16)]
            assert residual[2] > residual[1] > residual[0]
        # Same prior and total catch rate. A native arrival date gives the
        # optimal two-source score even when the complete 16-tick book is used.
        gate = {"clock-first": 4, "science-first": 3, "divided": 2}[schedule]
        a, b = h[1], h[5]
        early = tuple(sum(n for t, n in m.items() if t < gate) for m in (a, b))
        assert early == (55, 21) and a.total() == b.total() == 56
        correct = sum(max(a[t], b[t]) for t in a.keys() | b.keys())
        assert correct == early[0] + b.total() - early[1] == 90
        assert F(correct, 112) == F(45, 56) and F(correct + 264, 640) == F(177, 320)
        print(schedule, "residuals", *residual, "; mirror arrivals", *early)
    print(
        "Both levels: 320 common opening trees, six input permutations; all 11,520 timed science paths have bilateral tickets."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
