"""Independent service replay, then trip and aperture readings from the archived books."""

from collections import Counter
from fractions import Fraction as F
import gzip
from hashlib import sha256
import json
from math import log
from pathlib import Path

HERE = Path(__file__).resolve().parent
A, B, C, D = range(4)
P, SINK = -1, 4


def replay(row):
    sites = row["sites"]
    n = len(sites)
    base = n - 4
    ids = sites + [row["sink"]]
    doors = [[ids.index(v) for v in d] for d in row["doors"]]
    incoming = [[ids.index(v) for v in d if v >= 0] for d in row["inlets"]]
    link = doors[-1]
    assert len(set(sites)) == n and len([v for v in link if v < n]) == 1
    attach = min(link) - base
    assert attach in (A, C)
    edges = {(i, i + 1) for i in range(n - 2)} | {(base + attach, n - 1)}
    for i, u in enumerate(sites):
        peers = {v for e in edges if i in e for v in e if v != i}
        assert (
            sorted(incoming[i]) == sorted(v for v in doors[i] if v < n) == sorted(peers)
        )
        assert all((u - sites[v]) % 2 for v in peers)
        assert row["addresses"][i][1] == u % 2
    actual = [bytes.fromhex(w) for w in row["books"]]
    ready = row["first"][:]
    excess = [row["funds"]] + [0] * n
    rebuilt = [bytearray() for _ in sites]
    lane = 0
    overlaps = entries = 0
    while sum(excess[:n]):
        paid = [set() for _ in sites]
        old = sum(excess[base:n])
        for i, u in enumerate(sites):
            if u % 2 != lane:
                continue
            for _ in range(min(3, excess[i])):
                d = ready[i]
                rebuilt[i].append(d)
                j = doors[i][d]
                ready[i] = (d + 1) % 3
                paid[i].add(j)
                excess[i] -= 1
                excess[j] += 1
        if base in paid[base - 1]:
            entries += 1
            overlaps += int(old != 0)
        for i, u in enumerate(sites):
            if u % 2 != lane:
                for k, j in enumerate(incoming[i]):
                    if i in paid[j]:
                        rebuilt[i].append(3 + k)
        lane = 1 - lane
    assert actual == rebuilt and excess[n] == row["funds"]
    doors = [[j - base for j in d] for d in doors[base:]]
    words = [
        [x if x < 3 else 4 + incoming[i][x - 3] - base for x in actual[i]]
        for i in range(base, n)
    ]
    assert words[A].count(4 + P) == entries
    return attach, doors, words, entries, overlaps


def trips(doors, words, entries):
    """Use only matched payments, including terminal exits to P or a collector."""
    it = [iter(w) for w in words]
    last = [None] * 4
    states = []
    for _ in range(entries):
        states.append(tuple(last))
        i, j = P, A
        while j in range(4):
            assert next(it[j]) == 4 + i
            d = next(it[j])
            assert d in range(3)
            last[j] = d
            i, j = j, doors[j][d]
    assert all(next(t, None) is None for t in it)
    return states


def survey(states, doors, attach, shared):
    exits = doors[A].index(P), doors[B].index(SINK), doors[C].index(SINK)
    assert doors[C][shared] == SINK
    counts, hit = Counter(), Counter()
    for state in states:
        last = [doors[i][d] for i, d in enumerate(state)]
        assert all(last[j] != i for i, j in enumerate(last) if j in range(4))
        for start in (A, B, C):
            j = start
            for _ in range(3):
                if last[j] in range(4):
                    j = last[j]
            assert last[j] in (P, SINK)
            if j < D and state[j] == exits[j]:
                counts[start, j] += 1
        for c in {exits[C], shared}:
            # Also use the very same numbered C exit across both apertures.
            hit[c, "BC"] += (state[B], state[C]) == (exits[B], c)
            hit[c, "ABC"] += state[:3] == (exits[A], exits[B], c)
        hit["A|BC"] += state[A] == exits[A] and (last[B] == C or last[C] == B)
    g = tuple(tuple(counts[i, j] for j in range(3)) for i in range(3))
    assert g == (
        ((21, 8, 3), (8, 24, 9), (3, 9, 24))
        if attach == C
        else ((24, 9, 3), (9, 24, 8), (3, 8, 21))
    )
    (a, ab, ac), (_, b, bc), (_, _, c) = g
    for outlet in {exits[C], shared}:
        assert hit[outlet, "BC"] * 55 == b * c - bc**2
        assert hit[outlet, "ABC"] == 3
    assert (
        a * (b * c - bc**2) - ab * (ab * c - bc * ac) + ac * (ab * bc - ac * b)
        == 3 * 55**2
    )
    assert hit["A|BC"] * 55 == a * (b + c - 2 * bc) - (ab - ac) ** 2
    return F(b * c - bc**2, 64 * 55**2), F(hit["A|BC"], 16 * 55)


def compare(row, shared):
    attach, doors, words, n, overlaps = replay(row)
    if row["funds"] == 60:
        assert n in (3, 4)
        return "short", n
    if row["funds"] == 1800:
        expected = {33: 9, 5: 5, 138: 15}[row["sites"][-2]] if attach == A else 0
        assert overlaps == expected
        if overlaps:
            return "overlap", overlaps
    assert n >= 192 and not overlaps
    states = trips(doors, words, n)
    assert states[81] == states[136] == states[191]
    assert all(d is not None for s in states[81:191] for d in s)
    # Two local entrance marks in A's own book delimit the first answer.
    entries = [i for i, x in enumerate(words[A]) if x == 4 + P]
    assert len(entries) == n and entries[81] < entries[136] < entries[191]
    first = words[A][entries[81] : entries[136]]
    k = first.count(4 + B)
    assert k == 8 + (attach == A)
    assert first.count(doors[A].index(B)) == 3 * k - 3
    predicted = F(17 - k, 3520), F(3 + k, 880)
    for start in (81, 136):
        tour = states[start : start + 55]
        assert len(set(tour)) == 55
        expected = (13, 21, 21) if attach == C else (15, 16, 24)
        positions = [
            doors[A].index(B),
            doors[A].index(SINK if attach == C else D),
            doors[A].index(P),
        ]
        assert tuple(sum(s[A] == d for s in tour) for d in positions) == expected
        assert survey(tour, doors, attach, shared) == predicted
    return ("main" if row["funds"] == 5400 else "fast"), k


def entropy(d):
    return log(55) - sum(x * log(x) for x in d) / 55


def check():
    data = gzip.decompress((HERE / "books.json.gz").read_bytes())
    assert (
        sha256(data).hexdigest()
        == "264a80bc1e7e97ea3a82ae38d42497f719d4813bf87177f1c2fc5c1645bc4028"
    )
    rows = json.loads(data)
    shared = {}
    pairs = {
        (r["level"], tuple(r["sites"][:-1]), r["funds"], r["reverse"]) for r in rows
    }
    assert len(pairs) == 18
    for level, sites, funds, reverse in pairs:
        pair = [
            r
            for r in rows
            if (r["level"], tuple(r["sites"][:-1]), r["funds"], r["reverse"])
            == (level, sites, funds, reverse)
        ]
        assert len(pair) == 2
        far, near = sorted(pair, key=lambda r: r["sites"][-1] in r["doors"][-4])
        assert (
            far["sites"][-1] in far["doors"][-2]
            and near["sites"][-1] in near["doors"][-4]
        )
        # P's entry to A and the three marked exits retain their numbered doors.
        for i, target in (
            (-5, sites[-3]),
            (-4, sites[-4]),
            (-3, far["sink"]),
            (-2, far["sink"]),
        ):
            d = far["doors"][i].index(target)
            assert near["doors"][i][d] == target
            if i == -2:
                assert shared.setdefault(sites[-1], d) == d
    counts = Counter(compare(row, shared[row["sites"][-2]]) for row in rows)
    assert counts == {
        ("main", 8): 6,
        ("main", 9): 6,
        ("short", 3): 8,
        ("short", 4): 4,
        ("fast", 8): 6,
        ("overlap", 9): 2,
        ("overlap", 5): 2,
        ("overlap", 15): 2,
    }
    assert 15**15 * 16**16 * 24**24 > 13**13 * 21**42
    delta = entropy((15, 16, 24)) - entropy((13, 21, 21))
    j = 2 / 55 * log(21 / 13)
    coarse = entropy((15, 40)) - entropy((13, 42))
    assert delta < 0 < j < coarse
    print("12 main releases, 24 tours. Replies at A: 8 -> 9.")
    print("Squared areas: 9/3520 -> 8/3520 and 11/880 -> 12/880.")
    print("Squared work volume: 3/55. Joint exits: 3 of 55.")
    print("Entropy change, modular term, binary entropy change:", delta, j, coarse)
    print("12 short controls. Fast feeder: 6 separate, 6 rejected.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
