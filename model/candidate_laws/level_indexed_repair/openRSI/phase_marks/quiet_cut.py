"""Find receipt gaps with no possible inward flight in the signed partial order."""

from collections import Counter
from graphlib import TopologicalSorter
from itertools import combinations, pairwise
from pathlib import Path
from runpy import run_path

E = run_path(str(Path(__file__).with_name("enclosed.py")))
T = E["T"]
REGION = {3, 8, 10, 21, 23, 38}
DEBITS = (21, 48, 75, 98, 117, 125, 148, 175)
RANGES = [
    [(1, 5), (10, 11), (13, 17), None, (24, 28), (30, 32), (37, 40)],
    [(1, 5), (6, 7), (12, 17), (19, 20), (24, 28), (29, 32), (37, 40)],
]


def order(w):
    pred, matches = {}, {}
    for u, word in w.items():
        counts = Counter()
        for j, v in enumerate(word, 1):
            event = u, j
            pred[event] = {(u, j - 1)} if j > 1 else set()
            if v == -42:  # collector has no receiver book
                continue
            counts[v] += 1
            key = (u, -v, counts[v]) if v < 0 else (v, u, counts[v])
            matches.setdefault(key, {})[v > 0] = event
    flights = []
    for pair in matches.values():
        s, r = pair[False], pair[True]
        pred[r].add(s)
        flights.append((s, r))
    past = {}
    for e in TopologicalSorter(pred).static_order():
        past[e] = {e}.union(*(past[v] for v in pred[e]))
    return past, flights


def examine(w, reverse):
    past, flights = order(w)

    def blocked(a, b, cut):
        """Return tickets that can overlap (a,b) in some linear extension."""
        assert a in past[b] and a != b
        return [(s, r) for s, r in cut if r not in past[a] and b not in past[s]]

    def receipts(u):
        return [(u, j) for j, v in enumerate(w[u], 1) if v > 0]

    ends = receipts(40)[::3]
    ticks = dict(enumerate(receipts(10), 1))
    assert len(ends) == 8 and len(ticks) == 41
    rounds = []
    for k, (left, right) in enumerate(pairwise(ends)):
        idx = [j for j, e in ticks.items() if left in past[e] and e in past[right]]
        low, high = E["window"](w, (40, 23, 10), 3 * k + 1, 3 * k + 4)
        assert idx == [j for j, (_, n) in ticks.items() if low <= n <= high]
        rounds.append(list(pairwise(idx)))

    def inward(region):
        return [(s, r) for s, r in flights if s[0] not in region and r[0] in region]

    def certified(cut):
        return [
            {a for a, b in pairs if not blocked(ticks[a], ticks[b], cut)}
            for pairs in rounds
        ]

    cut = inward(REGION)
    assert len(cut) == 11
    gaps = certified(cut)
    expected = [set(range(*r)) if r else set() for r in RANGES[reverse]]
    assert gaps == expected
    accepted = set().union(*gaps)
    separated = {a for a in accepted if ticks[a + 1][1] > ticks[a][1] + 1}
    assert len(separated) == 15
    print("Reversed", reverse, "gaps", list(map(len, gaps)), "total", len(accepted))

    # Exhaust all cuts with 10 inside and both 19 and 40 outside.
    best = []
    flexible = set()
    for k in range(6):
        for others in combinations(sorted(REGION - {10}), k):
            region = {10, *others}
            inside = certified(inward(region))
            assert all(len(a) <= len(b) for a, b in zip(inside, gaps, strict=True))
            flexible.update(*inside)
            if sum(map(len, inside)) == len(accepted):
                best.append(region)
            crossing = inward(region) + inward(set(w) - region)
            assert not any(certified(crossing))
    assert best == [REGION] and flexible - accepted == {32}
    assert 32 in set().union(*certified(inward({10, 23})))

    missed = {
        e
        for pairs in rounds
        for a, b in pairs
        for e in blocked(ticks[a], ticks[b], cut)
    }
    assert missed == {((19, 4), (8, 9)), ((19, 10), (8, 27)), ((19, 16), (8, 45))}
    assert sum(map(len, certified(inward(REGION | {19})))) == sum(map(len, rounds))
    skipped = {}
    for k in DEBITS:
        assert all(v < 0 for v in w[10][k - 6 : k])
        assert w[10][k - 7] > 0
        overlap = blocked((10, k - 3), (10, k), cut)
        if overlap:
            skipped[k] = overlap
    assert skipped == {48: [((19, 4), (8, 9))], 98: [((19, 10), (8, 27))]}
    print(
        "Distinct intakes",
        len(separated),
        "quiet debit ends",
        sorted(set(DEBITS) - skipped.keys()),
    )

    senders = [v for v in w[10] if v > 0]
    cuts = tuple(sorted(separated))
    assert cuts == (1, 2, 3, 13, 14, 15, 16, 24, 26, 27, 30, 31, 37, 38, 39)
    assert set(senders) == {3, 23}
    changed = {r for r in cuts if senders[r - 1] != senders[r]}
    assert changed == set(cuts).difference((3, 24) if reverse else (13, 26, 30))
    return changed


def main():
    panel = T["load"](T["EX"] / "two_readings.json.gz", T["PANEL"])
    drives = T["load"](E["SKY"] / "drives.json.gz", T["DRIVES"])
    seen, books = Counter(), {}
    for r, q in zip(panel, drives, strict=True):
        if r[2] != r[3]:
            continue
        w = T["decode"](r, q[3])
        assert set(w) == REGION | {19, 40}
        assert all(sum(1 if v < 0 else -1 for v in w[u]) == 103 * (u == 10) for u in w)
        assert books.setdefault(r[0], w) == w
        seen[r[0]] += 1
    assert seen == {False: 72, True: 72}
    shared = examine(books[False], False) & examine(books[True], True)
    assert shared == {1, 2, 14, 15, 16, 27, 31, 37, 38, 39}
    print("Receipt gaps with a change of sender in both priorities", sorted(shared))
    return shared


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
