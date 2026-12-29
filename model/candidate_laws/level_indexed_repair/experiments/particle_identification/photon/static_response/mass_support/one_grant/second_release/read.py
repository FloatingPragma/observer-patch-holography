"""Forecast the second grant from isolated survey books, then open its actual books."""

from collections import Counter
from fractions import Fraction
import gzip
from itertools import product
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
SURVEY = run_path(str(HERE.parent / "reflection/read.py"))


def load(path):
    with gzip.open(path) as f:
        return json.load(f)


def forecast(menu, singles, surveyed):
    # The cycle comes from the registered ports; both the starting door
    # and the development of each hand come from separately purchased jobs.
    first = singles[0][0]
    after = list(menu)
    for u, v in zip(first, first[1:]):
        cycle = ((u - 1) % 6, (u + 1) % 6, u + 6)
        assert after[u] == v
        after[u] = cycle[(cycle.index(v) + 1) % 3]
    second = surveyed[tuple(after)][1][0][0]
    return first, second


def recorded(words, chart, stop):
    sales, receipts = Counter(), Counter()
    histories = [[] for _ in range(12)]
    trace_times = []
    for u, word in enumerate(words):
        ticks = 0
        motor_offers = []
        for k in bytes.fromhex(word):
            assert 0 <= k < 6
            issue = k < 3
            v = chart[u][0 if issue else 1][k if issue else k - 3]
            assert v is not None
            if issue:
                sales[u, v] += 1
            else:
                receipts[v, u] += 1
            if u == 12:
                assert issue
                motor_offers.append(v)
            if u == 6:
                assert not issue
                if v == 12:
                    ticks += 1
                else:
                    assert v == 0
                    trace_times.append(ticks)
            if u < 12 and v < 12:
                histories[u].append((issue, v))
            else:
                assert (u == 12 and issue) or (v == 12 and not issue)
        if u == 6:
            assert ticks == stop
        if u == 12:
            assert len(set(motor_offers[:3])) == 3 and motor_offers[0] == 6
            assert motor_offers == motor_offers[:3] * stop
    assert sales == receipts

    issued = [[v for is_sale, v in h if is_sale] for h in histories]
    cursor = [0] * 12
    replayed = [[] for _ in histories]
    paths = []
    # One grant at 0, followed to its terminal receipt before admitting the next.
    while cursor[0] < len(issued[0]):
        p = [0]
        while (u := p[-1]) < 6:
            v = issued[u][cursor[u]]
            cursor[u] += 1
            replayed[u].append((True, v))
            replayed[v].append((False, u))
            p.append(v)
        paths.append(tuple(p))
    assert replayed == histories
    assert len(trace_times) == sum(path[-1] == 6 for path in paths)
    return tuple(paths), tuple(trace_times)


def bounds(mask):
    """Entire six-site family; an exterior that can return pays back at most once."""
    longest = max_returns = 0
    longest_cases = 0
    for start in product(range(3), repeat=6):
        for choices in range(64):
            if choices & ~mask:
                continue
            doors, available = list(start), choices
            u = elapsed = returns = 0
            while u < 6:
                # Each ring site pays exterior within three departures.
                # Each promoted exterior can return once, and then it catches outward.
                # At most 6*2+1 contacts on each of at most seven ring excursions.
                assert elapsed <= 7 * 14
                door = doors[u]
                doors[u] = (door + 1) % 3
                v = ((u - 1) % 6, (u + 1) % 6, 6 + u)[door]
                elapsed += 1
                if v >= 6 and mask & (1 << u):
                    elapsed += 1
                    if available & (1 << u):
                        available ^= 1 << u
                        v = u
                u = v
                returns += u == 0
            if elapsed > longest:
                longest = elapsed
                longest_cases = 0
            longest_cases += elapsed == longest
            max_returns = max(max_returns, returns)
    return longest, max_returns, longest_cases


def free_flights(level):
    a = json.loads((HERE / "limits.json").read_bytes())[str(level)]
    original = load(
        HERE.parents[2] / ("small.json.gz" if level == 1 else "books.json.gz")
    )
    assert a["names"] == original["sites"]
    for name, roster in zip(a["names"], a["chart"], strict=True):
        assert roster == [
            [a["names"].index(v) if v in a["names"] else None for v in vs]
            for vs in original["chart"][str(name)]
        ]
    readings = []
    for mount in ("near", "far"):
        words = a["books"][mount]
        paid = [[] for _ in words]
        recorded = [[] for _ in words]
        ordered = [[] for _ in words]
        for i, book in enumerate(words):
            for k in bytes.fromhex(book):
                assert k < 6
                issuing = k < 3
                j = a["chart"][i][int(not issuing)][k % 3]
                assert j is not None
                recorded[i].append((issuing, j))
                if issuing:
                    paid[i].append(j)
        current = 0
        cursor = [0] * len(words)
        trace = [0]
        while cursor[current] < len(paid[current]):
            other = paid[current][cursor[current]]
            cursor[current] += 1
            ordered[current].append((True, other))
            ordered[other].append((False, current))
            current = other
            trace.append(current)
        assert ordered == recorded
        assert current >= (6 if mount == "near" else 12)
        readings.append((len(trace) - 1, trace[1:].count(0)))
    assert readings == [(13, 2), (38, 5)]
    return readings


def measure(level):
    old = load(HERE.parent / f"level{level}.json.gz")
    raw = load(HERE / f"level{level}.json.gz")
    assert raw["names"] == old["names"] and raw["chart"] == old["chart"]
    assert raw["ticks"] == 32
    cuts = [recorded(w, raw["chart"], raw["ticks"]) for w in raw["books"]]
    assert cuts[raw["blank"]] == ((), ())
    assert set(raw["runs"]) == {"1/15", "1/16", "1/17", "0/15"}
    assert all(len(ids) == 320 for ids in raw["runs"].values())
    surveyed = SURVEY["opening_records"](old)
    counts, curve = Counter(), Counter()
    conditional = {True: Counter(), False: Counter()}
    for menu, (index, singles) in surveyed.items():
        first, second = forecast(menu, singles, surveyed)
        for label, basis in raw["runs"].items():
            pump, gate = map(int, label.split("/"))
            expected = (first, second) if pump else (first,)
            actual, times = cuts[basis[index]]
            assert actual == expected
            start_marks = (1, gate) if pump else (gate,)
            assert times == tuple(
                t + len(p) - 1
                for t, p in zip(start_marks, actual, strict=True)
                if p[-1] == 6
            )
            if label != "1/15":
                continue
            a, b = (p[-1] == 6 for p in actual)
            counts[a, b] += 1
            conditional[a][times[-1] - gate if b else None] += 1
            if a:
                curve[times[0] - 1] += 1
    assert curve == {1: 88, 3: 34, 5: 13, 7: 5, 9: 2, 11: 1, 13: 1}
    assert counts == {
        (True, True): 22,
        (True, False): 122,
        (False, True): 122,
        (False, False): 54,
    }
    assert conditional[True] == {None: 122, 5: 13, 7: 5, 9: 2, 11: 1, 13: 1}
    assert conditional[False] == {None: 54, 1: 88, 3: 34}
    assert Fraction(counts[True, True], 320) == Fraction(11, 160)
    assert Fraction(sum(curve.values()), 320) ** 2 == Fraction(81, 400)
    prior = SURVEY["BASE"]["inspect"](level, SURVEY["BASE"]["roots"]())
    parity = {}
    for clock in ("clock-first", "divided"):
        dated = prior[clock][0]
        contrast = abs(sum((-1) ** (t - 1) * n for t, n in dated.items()))
        parity[clock] = Fraction(contrast, sum(dated.values()))
    assert parity == {"clock-first": Fraction(1), "divided": Fraction(11, 36)}
    return counts, curve, conditional, parity


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    assert bounds(0) == (13, 2, 1)
    assert bounds(63) == (38, 5, 1)
    assert free_flights(1) == free_flights(202)
    one = measure(1)
    assert one == measure(202)
    print(
        "One opening in each montage saturates the 13/38 contact ceilings; at most 2/5 returns to source."
    )
    print(
        "Two levels, 320 continuing openings each, 3 waits, 1,280 programmes and a powered blank per level."
    )
    print("First and second local catches:", dict(sorted(one[0].items())))
    print(
        "Second catcher intervals following first hit/miss:",
        one[2][True],
        one[2][False],
    )
