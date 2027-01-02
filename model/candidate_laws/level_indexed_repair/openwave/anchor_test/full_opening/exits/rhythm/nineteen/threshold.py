"""Predict two active timing tests from the unmodified books at 3 and 8."""

from collections import Counter
from pathlib import Path
from math import comb
from runpy import run_path

HERE = Path(__file__).resolve().parent
W = run_path(str(HERE / "read.py"))
DOORS, HAND = W["DOORS"], W["HAND"]
SITES = W["SITES"]
DIGESTS = {
    "crossed": "3bc46532235b6ec3464a7c52d27ac97a2db0a17d1556c23a45b839df63abd265",
    "crossed_partial": "f409238b42f13392d35ec5971f1b1587519604d5dc42ce0acdfef9e5bed8a63b",
    "crossed_extra": "d51572832de68279ba5aadeabe7800055ab96372cd2dbab6a2b4c16a21a9ecae",
}


def holdings(books):
    def net(v):
        book = bytes.fromhex(books[list(DOORS).index(v)])
        return sum(1 if x < 3 else -1 for x in book)

    return net(3), net(8)


def forecast(first, third):
    return third + int(first >= 2) + int(first >= 4)


def start(g, offers, after=False):
    # Reproduce the actual prefix through the first two payouts and
    # the second receipt. Only the audit uses the full launch vector.
    cash = Counter(dict(zip(SITES, g, strict=True)))
    pos = dict(zip(DOORS, HAND, strict=True))
    page = []
    lane = 1
    k = 0
    while sum(cash.values()):
        for u in DOORS:
            if u % 2 != lane:
                continue
            for _ in range(min(3, cash[u])):
                v = DOORS[u][pos[u]]
                if u == 19:
                    page.append(pos[u])
                if v == 19:
                    page.append(3)
                cash[u] -= 1
                pos[u] = (pos[u] + 1) % 3
                if v:
                    cash[v] += 1
        lane ^= 1
        if k < len(offers) and (page == [3, 1] if after else page.count(3) > k):
            cash[19] += offers[k]
            k += 1
        if page.count(3) >= 2 and len(page) - page.count(3) >= 6:
            break
    assert k == len(offers)
    return bytes(page)


def grid():
    assert W["sha256"]((HERE / "EXTEND.md").read_bytes()).hexdigest() == (
        "8cc390f4fbe569fb4f943251f0beea3e71ecd60a2e88a0a45c4c81185ef2a5d8"
    )
    return [
        ([a, b, c, 1040 - a - b - c], None, None)
        for a in range(5)
        for c in range(5)
        for b in (0, 1040 - a - c)
    ]


def purchases():
    assert W["sha256"]((HERE / "THRESHOLD_PLAN.md").read_bytes()).hexdigest() == (
        "b38bd35060f919287f04000180252c686a32f698dda1b83d334339e0954e1f58"
    )
    data = {
        name: W["read"](W["SHELLS"] / (name + ".json.gz"), d)
        for name, d in DIGESTS.items()
    }
    result = []
    for i in range(2):
        first = data["crossed"][i][2]
        row = data["crossed_partial"][i][0]
        extra = data["crossed_extra"][i][0]
        result.append(first + [row] + extra)
    return result


def corrected(a, c):
    # Count only up to the fourth issue. For a <= 1 and c = 0 the
    # first visit is idle. See README for the separate bound there.
    extra = a == 1 or (a == 0 and c >= 3) or (a == 3 and c >= 2)
    return min(4, forecast(a, c) + int(extra))


def check_grid():
    pairs = W["read"](
        HERE / "grid.json.gz",
        "89db5287591ca96132c438334fe9715d413d5c03e73322c63808320ea6327e1d",
    )
    for flip, (key, data) in zip((False, True), pairs, strict=True):
        assert key == [flip, 0, 0, 0, 113, 118]
        mismatches = Counter()
        for (g, _, _), (prep, unprobed, first, second) in zip(
            grid(), data, strict=True
        ):
            assert prep == g
            W["replay"](flip, None, prep, [], [], unprobed, None)
            a, c = holdings(unprobed)
            assert (a, c) == (g[0], g[2])
            early, late = [
                W["replay"](flip, None, prep, [bid], [cut], words, None, bid == 1)
                for bid, (cut, words) in zip((4, 1), (first, second), strict=True)
            ]
            for level, outcome in ((3, W["job"](early)), (4, late[2] >= 3)):
                if outcome != (forecast(a, c) >= level):
                    mismatches[a, c, level] += 1
                assert outcome == (corrected(a, c) >= level)
        assert mismatches == {(1, 2, 3): 2, (0, 3, 4): 2, (1, 3, 4): 2, (3, 2, 4): 2}
        print("Priority", flip, "shortcut misses", dict(mismatches), "revised 100/100")
    # Count grant vectors, not trials. b and d divide the remaining grants.
    counts = Counter()
    for a in range(1041):
        for c in range(1041 - a):
            counts[max(2, corrected(a, c))] += 1041 - a - c
    assert counts == {2: 547554, 3: 539241, 4: 187474046}
    assert sum(counts.values()) == comb(1043, 3)
    print("Grant vectors below, between and above thresholds", dict(counts))


def check():
    panels = W["read"](
        HERE / "prefixes.json.gz",
        "071da32065d4a16965b795c750a487e6db4164f57498e31623f88c51b2443435",
    )
    for i, (menu, (key, panel)) in enumerate(zip(purchases(), panels, strict=True)):
        assert key == [bool(i), 0, 0, 0, 113, 118]
        counts = Counter()
        middle = []
        for (g, books, _), (prep, first, second) in zip(menu, panel, strict=True):
            assert prep == g
            a, c = holdings(books)
            assert (a, c) == (g[0], g[2])
            p = forecast(a, c)
            assert min(p, 4) == corrected(a, c)
            counts[min(p, 4)] += 1
            early = 5 - int(p >= 3)
            late = 3 if p >= 4 else 2
            assert W["job"](start(g, [early]))
            assert not W["job"](start(g, [early - 1]))
            assert W["job"](start(g, [2, 2]))
            assert start(g, [1], True)[:3] == bytes((3, 1, late))
            for bid, after, (cut, words) in ((4, False, first), (1, True, second)):
                signed = W["replay"](
                    bool(i), None, prep, [bid], [cut], words, None, after
                )
                if after:
                    assert signed[:3] == bytes([3, 1, late])
                else:
                    assert W["job"](signed) == (p >= 3)
            if p == 3:
                middle.append(tuple(g))
            if not c and a < 2:
                assert tuple(g) in ((0, 0, 0, 1040), (0, 1040, 0, 0))
        assert sorted(middle) == [(4, 476, 1, 559), (6, 854, 1, 179)]
        assert counts == {0: 2, 1: 2, 2: 12, 3: 2, 4: 1313}
        print("Priority", i, "P capped at four", dict(counts))
    for g in [(536, 424, 0, 80), (532, 428, 1, 79)]:
        p = forecast(g[0], g[2])
        assert W["job"](start(g, [4])) == (p >= 3)
        assert start(g, [1], True)[:3] == bytes([3, 1, 2])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
    check_grid()
