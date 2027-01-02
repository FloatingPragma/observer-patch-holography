"""Exact projected census of all ordered two-grant starts needing zero or one more."""

from gzip import decompress
from itertools import combinations, combinations_with_replacement
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE / "read.py"))
R, X = C["R"], C["X"]
D = X["DOORS"]


def sweep(p, hand, lane, initial, slots):
    h = hand
    m = initial[:]
    for u in p:
        h, lane, books = X["replay"](h, slots, [u], lane)
        m = R["FRONTS"](
            False, R["pages"]([books.get(str(i), "") for i in range(38)]), m
        )[0]
    s = [0] * 38
    before = {}
    vis = []
    # 0 and 1 each have enough for a complete payout at every visit here.
    for t in range(140):
        z = tuple(h), tuple(s), lane, tuple((a - m[0][0], b - m[0][0]) for a, b in m)
        if z in before:
            cut = before[z]
            assert t - cut == 14
            lines = [[x for vector in vis[cut:t] for x in vector[v]] for v in range(38)]
            assert len(lines[0]) == len(lines[1]) == 15
            return cut, lines
        before[z] = t
        receipts = [[] for i in range(38)]
        for u in range(lane, 38, 2):
            for _ in range(3 if u < 2 else min(3, s[u])):
                v = D[u][h[u]]
                h[u] = (h[u] + 1) % 3
                if u >= 2:
                    s[u] -= 1
                if v != 38:
                    receipts[v].append(m[u])
        lane = 1 - lane
        lines = [[] for _ in range(38)]
        for v in range(lane, 38, 2):
            if not receipts[v]:
                continue
            x, y = m[v]
            d = len(receipts[v])
            a = x + d if v == 0 else max([x] + [u for u, _ in receipts[v]])
            b = y + d if v == 11 else max([y] + [w for _, w in receipts[v]])
            m[v] = a, b
            if v >= 2:
                s[v] += d
            lines[v] = [-1] * (d - 1) + [a - x]
        vis.append(lines)
    raise AssertionError(p)


def audit():
    _, opening, _ = json.loads(decompress((HERE / "books.json.gz").read_bytes()))[0]
    slots, hand, lane = X["initial"](
        1744, False, dict(zip(map(str, range(38)), opening))
    )
    assert X["replay"](hand, slots, [0, 1] * 6)[0] == hand
    initial = R["FRONTS"](False, R["pages"](opening), [(0, 0)] * 38)[0]
    groups = {1: {}, 2: {}}
    latest = 0
    for p in combinations_with_replacement(range(38), 2):
        ready = X["RUN"](D, slots, hand, p)[0]
        for bid in [(), *((v,) for v in range(38))]:
            path = X["RUN"](D, slots, ready, (*bid, 26))[2][-1]
            if min(path.count(v) for v in (13, 16)) >= 3:
                break
        else:
            continue
        for pair in set((p, p[::-1])):
            cut, lines = sweep(pair, hand, lane, initial, slots)
            latest = max(latest, cut)
            groups[2 - len(bid)][pair] = lines
    assert [len(g) for g in groups.values()] == [425, 68] and latest == 107
    print("425 with one grant saved, 68 with two. Latest cycle entry", latest)

    native = C["audit"]()
    for pair, words in native.items():
        for v, word in enumerate(words):
            tile = groups[1 if pair in groups[1] else 2][pair][v]
            assert C["segments"](word, len(word)) == C["segments"](
                tuple(tile), len(tile)
            )
    for group in groups.values():
        assert all(len(w[32]) == len(w[33]) == 6 for w in group.values())
    assert groups[1][19, 20][32] == [-1, 5, -1, 6, -1, 4]
    assert groups[2][30, 20][32] == [-1, 5, -1, 4, 4, 2]
    assert groups[1][19, 20][33] == groups[2][30, 20][33] == [-1, 7, 4, 2, 2, 0]

    def collisions(v, k):
        left = {}
        for p, w in groups[1].items():
            for token in C["segments"](tuple(w[v]), k):
                left.setdefault(token, set()).add(p)
        return {
            (p, q)
            for q, w in groups[2].items()
            for token in C["segments"](tuple(w[v]), k)
            for p in left.get(token, ())
        }

    for k in [5, 6, 7, 8]:
        bad = [collisions(v, k) for v in range(38)]
        if k == 5:
            assert all(bad[i] & bad[j] for i, j in combinations(range(38), 2))
            print("Five-receipt collision at 32 and 33", sorted(bad[32] & bad[33]))
        if k == 6:
            assert not bad[32] & bad[33]
            print("Six receipts each succeed at 32 and 33.")
        if k == 7:
            assert all(bad[28] & z for z in bad)
        if k == 8:
            assert not bad[28] & bad[26]
            print("Eight receipts each succeed at 28 and 26.")
    return groups


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    audit()
