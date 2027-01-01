"""Independent signed-book replay for the non-leaf 7 comparison."""

from collections import Counter
from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
import json
from math import log
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE.parent / "read.py"))
M = R["M"]
CORE = R["CORE"]
Q = 10076
PLAN = "3d32b8b91a377a3318c1a8e71a546452fc2a7d77f7dacf7307f63cc5017af9d1"
DIGEST = "de430a3e5178e9328e88ae0a90f33b50f1535bc1cdfce8e288d1083fb1e2d7cc"
BASE = (7, 0, 33, 65, 96, 128, 2, 4, 97, 135)
EXTRA = {"A": (67, 29, 32, 1, 132, 99), "B": (25, 12, 29, 18, 130, 132)}
PARENTS = {
    "A": (4, 4, 97, 32, 135, 132),
    "B": (2, 25, 4, 29, 135, 135),
}
TARGET = {
    "A": ((0, 1575, 1533), (1680, 1050, 1022), (1440, 900, 876)),
    "B": ((0, 1575, 1533), (1560, 975, 949), (1560, 975, 949)),
}


def turns(issues, near, h):
    assert all(issues[u] > 0 and issues[u] % 3 == 0 for u in near)
    t = {u: issues[u] // 3 for u in near}
    assert all(
        3 * t[u] - sum(t[v] for v in near[u] if v != 640) == Q * (u == h) for u in near
    )
    return t


def geometry(t):
    # 0 pays on the survey copy. Read the three passive ratios.
    p = {i: F(t[i], t[0]) for i in CORE[1:]}
    assert (t[0], t[7], t[33], t[65]) == (5640, 2520, 2115, 2209)
    assert p == {7: F(21, 47), 33: F(3, 8), 65: F(47, 120)}
    # Eliminate each passive branch to predict every complete-turn column.
    cols = {}
    for buyer in CORE:
        c = {0: p.get(buyer, 1) / (3 - sum(p.values()))}
        c.update({i: v * (c[0] + (buyer == i)) for i, v in p.items()})
        cols[buyer] = {u: 3 * Q * v for u, v in c.items()}
    assert all(cols[0][u] == 3 * t[u] for u in CORE)
    d = M["ranges"](cols, Q)
    assert M["read"](d) == p
    return d, cols[7]


def local(tape, doors, inlets, count):
    # The only input here is 7's own book with its door and receipt labels.
    a, b = (tape.count(11 + inlets.index(i)) for i in (2, 4))
    assert all(tape.count(8 + doors.index(i)) == count for i in (2, 4))
    assert F(a + b, count) == 3 - F(47, 21)
    return a, b


def forecast(t, replies):
    # One extra number at 7 distinguishes the openings.
    child = F(replies[0], t[7])
    other = 3 - F(t[0], t[7]) - child
    assert other == F(replies[1], t[7])
    a = [1, 1 - child, 1 - other]
    b = [1, 1 - F(t[33], t[0]), 1 - F(t[65], t[0])]
    unit = Q / (sum(a) * sum(b) - 1)
    return tuple(
        tuple(unit * x * y if i or j else 0 for j, y in enumerate(b))
        for i, x in enumerate(a)
    )


def compare(near, intake, start, marks, words):
    """From just 7 and 0, match each 7→0 payment to the corresponding visit."""
    last = near[7][start[0]]
    at_zero = [near[0][start[1]]]
    for receipt, issue in zip(words[0][::2], words[0][1::2], strict=True):
        assert 11 <= receipt <= 13 and 8 <= issue <= 10
        if intake[0][receipt - 11] == 7:
            at_zero.append(None)
        assert len(at_zero) > 1
        at_zero[-1] = near[0][issue - 8]
    pairs = Counter()
    visit = pos = 0
    for cut in marks:
        for op in words[7][pos:cut]:
            if op < 11:
                last = near[7][op - 8]
                visit += last == 0
        pos = cut
        pairs[last, at_zero[visit]] += 1
    assert words[7].count(8 + near[7].index(0)) + 1 == len(at_zero)
    return pairs


def serial(near, intake, start, trial, column):
    marks, raw = trial
    assert len(marks) == Q
    words = {u: bytes.fromhex(s) for u, s in zip(near, raw, strict=True)}
    at, issues, pairs = Counter(), Counter(), Counter()
    last = dict(zip(near, start, strict=True))

    def record(u, i, v):
        op = words[u][at[u]]
        assert op == 8 + i
        last[u] = op - 8
        issues[u] += 1
        at[u] += 1
        if v != 640:
            assert words[v][at[v]] == 11 + intake[v].index(u)
            at[v] += 1

    state = start
    for j, cut in enumerate(marks):
        assert cut == at[7] and tuple(last.values()) == state
        if j == Q - 1:
            assert any(issues[u] % 3 for u in near)
        if j:
            assert state != start
        pairs[near[7][last[7]], near[0][last[0]]] += 1
        state = R["visit"](state, near, record)
    assert state == start and all(at[u] == len(w) for u, w in words.items())
    assert pairs == compare(near, intake, start, marks, words)
    turns(issues, near, 7)
    assert column == {i: issues[i] for i in CORE}
    replies = local(words[7], near[7], intake[7], 5628)
    return tuple(tuple(pairs[i, j] for j in (7, 33, 65)) for i in (0, 2, 4)), replies


def check():
    assert sha256((HERE / "PLAN.md").read_bytes()).hexdigest() == PLAN
    raw = decompress((HERE / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    ranges, pairs, predictions = {}, {}, {}
    for k, (row, survey, trial) in zip(EXTRA, json.loads(raw), strict=True):
        sites = BASE + EXTRA[k]
        assert row[:3] == [1477, False, k]
        near, intake, opening = (dict(zip(sites, s, strict=True)) for s in row[3:6])
        parents = (0, 0, 0, 33, 65, 7, 7, 128, 128) + PARENTS[k]
        links = set(zip((7,) + sites[2:], parents, strict=True))
        assert Counter((u, v) for u in near for v in near[u] if v != 640) == Counter(
            links | {(v, u) for u, v in links}
        )
        assert all(
            len(near[u]) == len(intake[u]) == 3
            and sorted(v for v in near[u] if v != 640)
            == sorted(v for v in intake[u] if v != -1)
            for u in sites
        )
        paid = M["purchase"](sites, dict.fromkeys(sites, ()), row, 7, 10800, row[6])
        prior = {u: bytes.fromhex(s) for u, s in zip(sites, row[6], strict=True)}
        assert all(paid[u] for u in sites)
        start = tuple((opening[u] + paid[u] - 1) % 3 for u in sites)
        t = turns(M["purchase"](sites, prior, row, 0, Q, survey), near, 0)
        tape = bytes.fromhex(survey[1])
        assert all(tape.count(8 + i) == t[0] for i in range(3))
        assert all(tape.count(11 + intake[0].index(i)) == t[i] for i in CORE[1:])
        ranges[k], column = geometry(t)
        replies = local(bytes.fromhex(survey[0]), near[7], intake[7], 2520)
        assert replies == (t[2], t[4]) == {"A": (840, 1080), "B": (960, 960)}[k]
        predictions[k] = forecast(t, replies)
        pairs[k], later = serial(near, intake, start, trial, column)
        assert later == {"A": (1876, 2412), "B": (2144, 2144)}[k]
        assert all(
            F(x, 2520) == F(y, 5628) for x, y in zip(replies, later, strict=True)
        )
        assert pairs[k] == predictions[k] == TARGET[k]
        print(k, "Replies to 7", replies, later, "Last doors", pairs[k])

    assert ranges["A"] == ranges["B"] and predictions["A"] != pairs["B"]
    # B strictly averages the two unequal rows, leaving every column total fixed.
    assert pairs["A"][0] == pairs["B"][0]
    for j in range(3):
        x, y = (row[j] for row in pairs["A"][1:])
        assert x != y and x + y == 2 * pairs["B"][1][j] == 2 * pairs["B"][2][j]
    delta = sum(n * log(n) for row in pairs["A"] for n in row if n) - sum(
        n * log(n) for row in pairs["B"] for n in row if n
    )
    print("Squared work lengths", *(str(d) for d in ranges["A"].values()))
    print("Entropy increase in nats", delta / Q)
    return pairs


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
