"""Verify a one-purchase identification from Bea's positive local records."""

from collections import defaultdict
import gzip
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "read.py"))
DOSES = (*range(1, 37), 54, 59, 60, 96)
BEA = 11


def prepaid(chart, state, funds):
    old, occupied = state
    hand = bytearray(old)
    stocks = [(occupied >> u) & 1 for u in range(chart.size)]
    assert stocks[BEA] == 0
    stocks[BEA] = funds
    book = bytearray()
    # With one funded buyer after clearance, an idle initial even half writes nothing.
    lane = 1
    quiet = 0
    while quiet < 2:
        pending = defaultdict(list)
        active = False
        for u in range(lane, chart.size, 2):
            for _ in range(min(3, stocks[u] - 1)):
                side = hand[u]
                v = chart.doors[u][side]
                hand[u] = (side + 1) % 3
                stocks[u] -= 1
                active = True
                if u == BEA:
                    book.append(56 + side)
                if v != chart.sink:
                    pending[v].append(u)
        for v, arrivals in pending.items():
            stocks[v] += len(arrivals)
            if v == BEA:
                slots = sorted(chart.slots[v][u] for u in arrivals)
                book.extend(59 + i for i in slots)
        quiet = 0 if active else quiet + 1
        lane = 1 - lane
    return bytes(book)


def decode(word, priority):
    return bytes((k % 8 if k % 8 < 3 else 3 + priority[k % 8 - 3]) for k in word)


def shared(a, b):
    return next(
        (i for i, (x, y) in enumerate(zip(a, b)) if x != y), min(len(a), len(b))
    )


def positive_cutoff(words, q):
    last = 0
    for (a, x), (b, y) in combinations(words.items(), 2):
        if q[a[0]] == q[b[0]]:
            continue
        k = shared(x, y)
        if k == min(len(x), len(y)):
            return None
        last = max(last, k + 1)
    assert last <= min(map(len, words.values()))
    return last


def main():
    with gzip.open(HERE / "books.json.gz", "rt") as f:
        actual = json.load(f)
    setup = BASE["load"]("books.json.gz")
    words = defaultdict(dict)
    for panel, cases in zip(setup, actual, strict=True):
        chart = BASE["Chart"](panel)
        q = BASE["calibration"](chart)
        order = panel["reverse"]
        assert order == cases["reverse"]
        eligible = {u for u in range(38) if chart.pay(chart.base, u)[2][-2:] == [5, 0]}
        assert len(eligible) == 19
        assert set(cases["cases"]) == {f"{u}/{m}" for u in eligible for m in (0, 1)}
        for source in sorted(eligible):
            for parked in (0, 1):
                state, _, _ = chart.pay(chart.base, source, park=bool(parked))
                trials = cases["cases"][f"{source}/{parked}"]
                assert set(map(int, trials)) == set(DOSES)
                for funds in DOSES:
                    book = prepaid(chart, state, funds)
                    assert book.hex() == trials[str(funds)]
                    words[funds][source, parked, order] = decode(
                        book, chart.priority[BEA]
                    )
    for funds in range(1, 33):
        assert positive_cutoff(words[funds], q) is None
    assert positive_cutoff(words[33], q) == 98
    assert positive_cutoff(words[34], q) == 99
    assert positive_cutoff(words[35], q) is None
    assert positive_cutoff(words[36], q) is None
    negative = words[33][10, 1, True]
    neutral = words[33][34, 1, True]
    assert (q[10], q[34]) == (2, 0) and shared(negative, neutral) == 97
    assert (negative[97], neutral[97]) == (3, 0) and chart.doors[BEA][0] == 14
    for reverse in (False, True):
        neutral = words[36][21, 1, reverse]
        positive = words[36][6, 1, reverse]
        assert (q[21], q[6]) == (0, 1) and neutral == positive and len(neutral) == 111
    for funds in (60, 96):
        assert positive_cutoff(words[funds], q) == 168
        assert min(map(len, words[funds].values())) >= 168

    gap = 0
    for k, w in words[60].items():
        assert w[:168] == words[96][k][:168]
        current = 0
        for x in w[:168]:
            current += 1 if x < 3 else -1
            gap = max(current, gap)
    assert gap == 56
    calibration = run_path(str(HERE.parent / "calibrate.py"))
    forward = BASE["load"]("buyer.json.gz")[0]["cases"]
    training = {u: forward[str(u)]["retained"] for u in calibration["CAL"]}
    meter, family = calibration["fit"](setup[0]["doors"][:38], training)
    assert all(meter[u] == q[u] for u in range(38))
    for dose, cutoff in ((33, 98), (60, 168)):
        classes = defaultdict(set)
        for (u, _, _), word in words[dose].items():
            classes[word[:cutoff]].add(u)
        survivors = calibration["pure"](family, classes.values())
        assert len(classes) == 74 and len(survivors) == 81 and meter in survivors
    print(
        "One purchase of 33 units is the first at which every sign is identifiable on Bea's own positive clock; 98 entries suffice."
    )
    print(
        "35 and 36 lose a distinction; all budgets from 60 upward have the same qualifying 168-entry prefix."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
