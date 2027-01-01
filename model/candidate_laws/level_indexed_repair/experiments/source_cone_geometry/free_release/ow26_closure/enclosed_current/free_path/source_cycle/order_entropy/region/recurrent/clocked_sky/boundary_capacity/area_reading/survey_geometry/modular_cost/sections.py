"""Test work ranges and contact sections on the nested forks, from signed books."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path
import gzip
import json

L = run_path(str(Path(__file__).with_name("late.py")))
K = L["F"]
TREE, D = K["TREE"], K["DOORS"]
ARMS = {0: (7, 65, 33), 33: (96, 38, 0)}
WORK = (68, 68, 72, 32, 36, 36, 16)
ACTUAL = (
    (54, 75, 72, 33, 30, 39, 21),
    (75, 75, 72, 42, 39, 39, 18),
    (75, 54, 72, 21, 39, 30, 9),
)


def work(paid):
    # Each closed turn pays once per numbered door. 7's inlet counts outside the tree.
    turns = {}
    for v in TREE:
        a, b, c = (paid[v, k] for k in range(3))
        assert a == b == c
        turns[v] = a
    assert tuple(turns.values()) == (47, 21, 7, 9, 3, 3)
    for u in TREE:
        assert 3 * turns[u] == 120 * (u == 7) + sum(
            turns[v] for v in D[u] if v in turns
        )
    # Eliminate the 7 leaf with its outside input removed for the work survey.
    passive7 = F(3 * turns[7] - 120, 3 * turns[0])
    r65 = F(turns[65], turns[0])
    r33 = F(turns[33], turns[0])
    r96 = F(turns[96], turns[33])
    r38 = F(turns[38], turns[33])
    r0 = 1 / (3 - passive7 - r65)
    assert r33 == 1 / (3 - r96 - r38)
    for ratios in ((passive7, r65, r33), (r96, r38, r0)):
        assert ratios == (F(1, 3), F(1, 3), F(3, 7))
        minors = work_minors(ratios)
        assert tuple(120 * x for x in minors) == WORK


def work_minors(ratios):
    g = [
        [
            r * (i == j) + (1 - r) * (1 - t) / (3 - sum(ratios))
            for j, t in enumerate(ratios)
        ]
        for i, r in enumerate(ratios)
    ]
    (a, u, v), (u1, b, h), (v1, h1, c) = g
    assert (u, v, h) == (u1, v1, h1)
    assert [sum(row) for row in g] == [1] * 3
    det = a * b * c + 2 * u * v * h - a * h * h - b * v * v - c * u * u
    minors = (a, b, c, a * b - u * u, a * c - v * v, b * c - h * h, det)
    return minors


def extension():
    # Prediction only for a separated cycle with one extra leaf at 96.
    turns = {7: 368, 0: 165, 65: 55, 33: 72, 96: 27, 38: 24, 129: 9}
    assert 3 * turns[7] - turns[0] == 939
    for u in (0, 65, 33, 38):
        assert 3 * turns[u] == sum(turns.get(v, 0) for v in D[u])
    assert 3 * turns[96] == turns[129] + turns[33] and 3 * turns[129] == turns[96]
    for ratios, expected in [
        ((F(1, 3), F(1, 3), F(24, 55)), (533, 533, 567, 251, 285, 285, 127)),
        ((F(3, 8), F(1, 3), F(3, 7)), (549, 537, 567, 267, 297, 285, 135)),
    ]:
        assert tuple(939 * x for x in work_minors(ratios)) == expected


def contacts(cuts, center):
    arms = ARMS[center]
    counts = Counter()
    by_neighbors = defaultdict(Counter)
    for cut in cuts:
        last = {v: D[v][cut[v]] for v in TREE}
        assert all(last.get(w) != v for v, w in last.items())
        bits = tuple(int(last[v] == center or last[center] == v) for v in arms)
        a, b, c = bits
        for i, t in enumerate((a, b, c, a * b, a * c, b * c, a * b * c)):
            counts[i] += t
        by_neighbors[tuple(cut[v] for v in arms)][cut[center]] += 1
    uniform = True
    for report, tally in by_neighbors.items():
        available = {
            D[center].index(v)
            for v, k in zip(arms, report, strict=True)
            if D[v][k] != center
        }
        n = sum(tally.values())
        uniform &= all(tally[d] * len(available) == n for d in available)
    return tuple(counts[i] for i in range(7)), uniform


def read(row):
    peers, words = K["replay"](row, *row[:2])
    intervals = L["signed"](peers, words).split("L")[1:-1]
    assert len(intervals) >= 490
    late = list(map(L["late"], intervals))
    place = Counter()
    last = {}
    cuts = []
    issues = []
    for i in range(480):
        if i >= 120:
            cuts.append(last.copy())
        prev, v = 2, 7
        paid = Counter()
        while v in TREE:
            j = place[v]
            receipt, issue = words[v][j : j + 2]
            assert receipt == 11 + peers[v].index(prev) and 8 <= issue <= 10
            place[v] += 2
            k = last[v] = issue - 8
            paid[v, k] += 1
            prev, v = v, D[v][k]
        assert ("R" in intervals[i]) == (v == 2)
        if i >= 120:
            issues.append(paid)
    assert cuts == cuts[:120] * 3 and last == cuts[0]
    for j in range(0, 360, 120):
        period = cuts[j : j + 120]
        work(sum(issues[j : j + 120], Counter()))
        pair = tuple(
            sum(late[i] * late[i + t] for i in range(j + 120, j + 240)) for t in (5, 10)
        )
        lag = {(1, 0): 0, (0, 0): 1, (0, 1): 2}[pair]
        assert all(K["phase"](tuple(h[u] for u in TREE)) == lag for h in period)
        assert contacts(period, 0) == (WORK, True)
        assert contacts(period, 33) == (ACTUAL[lag], False)
    return lag, {tuple(h[u] for u in TREE) for h in cuts}


def mixes():
    # A polynomial of degree at most six in either variable is
    # determined by this tensor grid. All points are valid mixtures.
    def check(x, z):
        y = 1 - x - z
        assert min(x, y, z) >= 0
        a, b, c, p, q, r, V = (
            sum(w * n for w, n in zip((x, y, z), col, strict=True)) / 120
            for col in zip(*ACTUAL, strict=True)
        )
        residual = (V + 2 * a * b * c - a * r - b * q - c * p) ** 2 - 4 * (
            a * b - p
        ) * (a * c - q) * (b * c - r)
        assert residual == (3 * x * x * z + 4 * x * x + 2 * x + z * z - z - 1) / 2500
        assert V == (18 + 3 * x - 9 * z) / 120
        assert p + q + r == (120 - 18 * x - 30 * z) / 120
        return V, p + q + r, residual

    for i, j in product(range(7), repeat=2):
        check(F(i, 12), F(j, 12))
    for t in (F(i, 36) for i in range(-3, 4)):
        x, z = F(1, 3) + 3 * t, F(1, 3) + t
        V, Q, residual = check(x, z)
        assert V == F(2, 15) and Q == F(13, 15) - 7 * t / 10
        assert residual == (3 * x - 1) * (27 * x * x + 138 * x + 95) / 202500
    assert tuple(map(sum, zip(*ACTUAL, strict=True))) == tuple(3 * k for k in WORK)
    for a, b, c, p, q, r, V in ACTUAL:
        assert p + q + r - 104 == 2 * (a - b) + 8 * (V - 16)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required.")
    raw = gzip.decompress(K["ARCHIVE"].read_bytes())
    assert sha256(raw).hexdigest() == K["DIGEST"]
    orbits = {}
    for row, (seed, rev) in zip(
        json.loads(raw), product(K["SEEDS"], (False, True)), strict=True
    ):
        assert row[:2] == [seed, rev]
        lag, orbit = read(row)
        assert len(orbit) == 120 and orbits.setdefault(lag, orbit) == orbit
    assert set(orbits) == {0, 1, 2}
    pooled = [dict(zip(TREE, h, strict=True)) for t in orbits.values() for h in t]
    assert len({tuple(h.values()) for h in pooled}) == 360
    for center in ARMS:
        assert contacts(pooled, center) == (tuple(3 * k for k in WORK), True)
    mixes()
    extension()
    print("8 signed banks, 24 full periods. Same work chart at 0 and 33.")
    print("Q,V at 0 in units of 1/120:", (104, 16))
    print("Q,V at 33 by lag:", [(sum(row[3:6]), row[-1]) for row in ACTUAL])
    print("Volume-matched contact minors fit a Gram matrix only at equal weights.")
