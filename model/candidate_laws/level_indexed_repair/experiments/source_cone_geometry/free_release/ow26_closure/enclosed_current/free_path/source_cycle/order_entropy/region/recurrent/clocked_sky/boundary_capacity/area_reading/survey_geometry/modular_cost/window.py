"""Compare two clocks and the same six numbered records on consecutive launches."""

from collections import Counter
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE / "sections.py"))
F, L = S["K"], S["L"]
TREE, OLD = F["TREE"], F["DOORS"]
X = F["X"]
D = {**OLD, 96: (129, X, 33), 129: (X, X, 96)}
SITES = TREE + (129,)
AMOUNT = 28800
SEEDS = (1477, 2)
DIGEST = "4aa098eed13d12d9367de398e1fdade980d6b8c4f45ebc8fe0f3dfcb4c84b2f6"
N = 939


def trip(h):
    if len(h) == 6:
        return F["trip"](h, 7)
    hand = dict(zip(SITES, h, strict=True))
    path = []
    u = 7
    while u in hand:
        k = hand[u] = (hand[u] + 1) % 3
        path.append((u, k))
        assert len(path) <= 11
        u = D[u][k]
    return tuple(hand.values()), tuple(path), u


def lifts(h):
    return [h + (k,) for k in ((0, 1) if h[4] == 0 else (2, 0, 1))]


def word(route, rev):
    _, path, u = route
    if u == X:
        return "PXPSP"
    assert u == 2 and all(v != 129 for v, k in path)
    tie = "PR" if rev else "RP"
    return {
        1: "RXPSP",
        3: "RXPSP",
        5: tie + "XSP",
        7: "PXRSP",
        9: "PXRSP",
        11: "PX" + tie + "S",
    }[len(path)]


def tables():
    small = set.union(*F["cycles"](7, 3, 120))
    big = {t for h in small for t in lifts(h)}
    assert (
        len(big) == N
        and max(len(trip(h)[1]) for h in product(range(3), repeat=7)) == 11
    )
    h = min(big)
    cycle = []
    while h in big:
        big.remove(h)
        cycle.append(h)
        h = trip(h)[0]
    assert not big and h == cycle[0]
    bits = bytes(trip(t)[2] == 2 for t in cycle) * 2
    selected = {lifts(t)[0] for t in small}
    decoders = []
    for width in (123, 124, 131, 132):
        by_key = {}
        for j, t in enumerate(cycle, N):
            by_key.setdefault(bits[j - width : j], set()).add(t)
        separates = all(
            len({t in selected for t in group}) == 1 for group in by_key.values()
        )
        assert separates == (width >= 124)
        assert (len(by_key) == N) == (width == 132)
        if width == 124:
            decoders.append(
                {w: next(iter(group)) in selected for w, group in by_key.items()}
            )
        if width == 132:
            decoders.append({w: next(iter(group)) for w, group in by_key.items()})
    return small, set(cycle), selected, decoders


def books(row, doors, amount):
    """Read doors in payment order independently of trip()."""
    peers, words = F["replay"](row, *row[:2], amount, doors=doors)
    intervals = L["signed"](peers, words).split("L")[1:]
    sites = tuple(doors)[3:]
    last = dict.fromkeys(sites)
    place = Counter()
    mark = None
    cuts = []
    for i, w in enumerate(intervals):
        h = tuple(last.values())
        at_96 = mark
        parent, u = 2, 7
        path = []
        while u in last:
            j = place[u]
            credit, pay = words[u][j : j + 2]
            assert credit == 11 + peers[u].index(parent) and 8 <= pay <= 10
            if u == 96 and last[96] == 0:
                mark = parent == 129
            k = last[u] = pay - 8
            path.append((u, k))
            place[u] += 2
            parent, u = u, doors[u][k]
        assert w.count("R") == int(u == 2)
        route = (tuple(last.values()), tuple(path), u)
        if None not in h:
            assert trip(h) == route
        if i + 2 < len(intervals):
            assert w == word(route, row[1])
        cuts.append((h, at_96, tuple(item for item in path if item[0] != 129), w))
    assert all(place[v] == len(words[v]) for v in sites)
    return cuts


def reports(hs):
    return [dict(zip(TREE, h[:6], strict=True)) for h in hs]


def sections(cuts, selected):
    paid = Counter()
    full = []
    marked = []
    for h, mark, path, w in cuts:
        full.append(h)
        paid.update(trip(h)[1])
        if mark:
            marked.append(h)
    assert (
        len(full) == N
        and len(marked) == len(selected) == 360
        and set(marked) == selected
    )
    for v, n in zip(SITES, (368, 165, 55, 72, 27, 24, 9), strict=True):
        assert [paid[v, k] for k in range(3)] == [n] * 3
    for v, expected in [
        (0, (533, 533, 567, 251, 285, 285, 127)),
        (33, (549, 537, 567, 267, 297, 285, 135)),
    ]:
        assert S["contacts"](reports(full), v) == (expected, True)
        assert S["contacts"](reports(marked), v) == (
            tuple(3 * n for n in S["WORK"]),
            True,
        )


def old_data(small):
    raw = gzip.decompress(F["ARCHIVE"].read_bytes())
    assert sha256(raw).hexdigest() == F["DIGEST"]
    by_rev = {False: {}, True: {}}
    for row, case in zip(
        json.loads(raw), product(F["SEEDS"], (False, True)), strict=True
    ):
        assert tuple(row[:2]) == case
        cuts = books(row, OLD, F["DEPOSIT"])
        assert len(cuts) > 360
        for i in range(120, 240):
            h = cuts[i][0]
            block = cuts[i : i + 120]
            assert by_rev[row[1]].setdefault(h, block) == block
    for old in by_rev.values():
        assert old.keys() == small
    return by_rev


def first_missing(old, all_new, limits):
    # Withhold even the initial six reports. Can any subset imitate the old words?
    for capacity, lim in enumerate(limits):

        def fits(k):
            a, b = (Counter(t[:k] for t in src) for src in (old, all_new))
            return set(a) <= set(b) if capacity else not (a - b)

        assert fits(lim) and not fits(lim + 1)


def compare(row, old, big, selected, decoders):
    cuts = books(row, D, AMOUNT)
    assert len(cuts) == 1612
    replies = bytes("R" in cut[3] for cut in cuts)
    block = cuts[320 : 320 + N]
    assert {cut[0] for cut in block} == big
    sections(block, selected)
    by_cut = {}
    failures = []
    for j, (t, mark, _, _) in enumerate(block, 320):
        assert decoders[0][replies[j - 124 : j]] == mark == (t in selected)
        assert decoders[1][replies[j - 132 : j]] == t
        newer = by_cut[t] = cuts[j : j + 120]
        older = old[t[:-1]]
        if not mark:
            continue

        def agree(k):
            return next(
                (
                    i
                    for i, (a, b) in enumerate(zip(older, newer, strict=True))
                    if a[k] != b[k]
                ),
                120,
            )

        assert agree(2) >= 61 and agree(3) >= 79
        if agree(2) == 61 or agree(3) == 79:
            failures.append((t[:-1], agree(2), agree(3)))
    assert sorted(failures) == [
        ((1, 2, i, 2, 0, j), 61, 87 - 8 * j) for i, j in product((1, 2), (0, 1))
    ]
    assert [
        sum("R" in q[79][3] for q in records)
        for records in (old.values(), [by_cut[t] for t in selected])
    ] == [141, 143]

    def joint(family, i, j):
        return sum("R" in q[i - 1][3] and "R" in q[j - 1][3] for q in family)

    restricted = [by_cut[t] for t in selected]
    # With reply 2 kept, an event impossible on every old start.
    for family, n in [(old.values(), 0), (restricted, 2)]:
        assert joint(family, 2, 2) == 141 and joint(family, 2, 80) == n
    assert sum(old[t[:-1]][79][3] != by_cut[t][79][3] for t in selected) == 2
    assert {
        j: joint(by_cut.values(), 1, 1 + j)
        for j in range(1, 79)
        if not joint(old.values(), 1, 1 + j)
    } == {1: 0, 19: 0, 37: 3, 42: 0, 60: 0, 78: 12}
    assert len({tuple(L["separated"](c[3]) for c in q[:41]) for q in restricted}) == 360
    witness = (1, 2, 1, 2, 0, 1)
    for t, hit in zip(lifts(witness), (62, 24), strict=True):
        for k, miss in [(2, hit), (3, hit + 18)]:
            assert (
                next(i for i in range(120) if old[witness][i][k] != by_cut[t][i][k])
                == miss - 1
            )
    for project, limits in [
        (lambda w: "R" in w, (101, 106)),
        (L["separated"], (94, 94)),
        (lambda w: w, (92, 92)),
    ]:

        def keys(family):
            return [tuple(project(c[3]) for c in values) for values in family.values()]

        first_missing(keys(old), keys(by_cut), limits)


def main():
    if not __debug__:
        raise SystemExit("Assertions required.")
    raw = gzip.decompress((HERE / "window.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    if sys.argv[1:] == ["--acquire"]:
        assert F["acquire"](AMOUNT, SEEDS, doors=D) == raw
    else:
        assert not sys.argv[1:]
    small, big, selected, decoders = tables()
    old = old_data(small)
    for row, case in zip(json.loads(raw), product(SEEDS, (False, True)), strict=True):
        assert tuple(row[:2]) == case
        compare(row, old[row[1]], big, selected, decoders)
    print(
        "4 enlarged banks vs 8 originals. At 0 and 33, (821,127) and (849,135) over 939."
    )
    print(
        "360 starts selected by 96 or 2. Both (312,48). Trips match through 61, replies through 79."
    )
    print(
        "On launch 80, 143 replies vs 141. With only 2's intervals the best subset matches through 92."
    )


if __name__ == "__main__":
    main()
