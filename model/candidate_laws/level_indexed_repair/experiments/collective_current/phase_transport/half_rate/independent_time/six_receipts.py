"""An X-only measurement of the period seen by U, including a phase control."""

from collections import Counter
from itertools import groupby
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE / "turn_pair.py"))
P = T["P"]


def split(page):
    for incoming, block in groupby(page, lambda q: q % 8 >= 3):
        yield incoming, bytes(block)


def six(page):
    """Score intake ends 13 to 18. Stop when the last group is complete."""
    n = size = 0
    word = ""
    for pos, q in enumerate(page):
        if q % 8 >= 3:
            n += 1
            size += 1
            if n > 18:
                break
        else:
            if n > 12 and size:
                word += str(size)
            size = 0
            if n == 18:
                break
    assert n >= 18 and sum(map(int, word)) == 6
    return word, pos


def match(chart, books, a, i, b):
    out = chart[a][0].index(b)
    inc = chart[b][1].index(a) + 3
    page = books[a]
    j = next(j for j in range(i, len(page)) if page[j] % 8 == out)
    k = sum(q % 8 == out for q in page[: j + 1])
    pos = [ix for ix, q in enumerate(books[b]) if q % 8 == inc][k - 1]
    assert page[j] // 8 == books[b][pos] // 8
    return pos


def check_x(chart, books, x):
    word, pos = six(books[x])
    n = j = 0
    paid = ""
    for inc, block in split(books[x]):
        if inc:
            n += len(block)
            if 12 < n <= 18:
                assert len({q % 8 for q in block}) == len(block)
        elif 12 < n <= 18:
            paid += str(len(block))
            assert len({q % 8 for q in block}) == len(block)
            for i, op in enumerate(block, j):
                match(chart, books, x, i, chart[x][0][op % 8])
            if n == 18:
                break
        j += len(block)
    assert paid == word
    return word, pos


def compare(chart, at, books):
    u, x, c, p, s = (at[i] for i in (2034, 2036, 2039, 2045, 1941))
    word, pos = check_x(chart, books, x)
    page = books[x]
    idx = [i for i, q in enumerate(page) if q % 8 >= 3]
    window = page[idx[12] : idx[17] + 1]
    clipped = sum(inc and len(b) == 3 for inc, b in split(window))
    # A 1 means no issue intervenes.
    flags = tuple(idx[k] == idx[k - 1] + 1 for k in (14, 17))
    assert (flags[0] != flags[1]) == (word.count("3") == 1)
    # The closing issue at X is in the causal past of the later U reading.
    via = match(chart, books, x, pos, c)
    arrived = match(chart, books, c, via + 1, u)
    bits = ""
    j = 0
    for incoming, block in split(books[u]):
        if incoming:
            peers = [chart[u][1][q % 8 - 3] for q in block]
            assert [v for v in peers if v != c] == [(p, s)[len(bits) % 2]]
            assert len(peers) == len(set(peers))
            if len(bits) == 16:
                assert arrived < j
            bits += str(int(c in peers))
            if len(bits) == 20:
                break
        j += len(block)
    assert len(bits) == 20
    return word, flags, clipped, bits[8:12], bits[12:16], bits[16:20]


def cycles():
    # All rotations of the cycles from ten exterior comparisons.
    words = run_path(str(HERE / "clock_bills.py"))["dictionary"]().values()
    seen = Counter()
    for cycle in words:
        local = [(3 - v[1]) // 2 for v in cycle]
        detector = [(3 - v[0]) // 2 for v in cycle]
        assert sum(local) == 6 and set(detector) == {1, 2}
        triples = local.count(3)
        assert (triples == 1) == (detector[2:] != detector[:2])
        assert local.count(2) == local.count(1) == 2 - triples
        assert local.count(0) == triples
        seen[triples] += 1
    assert seen == {0: 8, 1: 4, 2: 2}


def summary():
    cycles()
    raw = P["load"]()
    prepared = T["summary"]()
    totals = Counter()
    results = {}
    for level, rev in T["PANELS"]:
        for flip in (False, True):
            chart, at = P["layout"](level, flip)
            arm = level, rev, flip
            trials = P["trials"](raw[f"{level}/{int(rev)}/{int(flip)}"])
            original = dict(enumerate(trials))
            extra = {k: r["books"] for k, r in prepared[arm].items()}
            hist, misses = Counter(), Counter()
            for i, books in (original | extra).items():
                val = compare(chart, at, books)
                word, flags, clipped, early, middle, late = val
                results[arm, i] = val
                if flip:
                    assert val == results[(level, rev, False), i]
                count = word.count("3")
                slow = flags[0] != flags[1]
                predicted = (
                    ("0011" if flags[0] else "1100",) if slow else ("1010", "0101")
                )
                assert early in predicted
                if level == 202:
                    assert early == middle == late
                if isinstance(i, int):
                    hist[word, early] += 1
                    misses["price"] += count != early[::2].count("0")
                    misses["clip"] += (clipped == 1) != slow
                    misses["later"] += late != early
                    misses["forecast"] += late not in predicted
                else:
                    shots = prepared[arm][i]["launches"]
                    assert count == len(shots) == early[::2].count("0")
                    assert clipped == count
                    totals[count] += 1
            assert hist == {
                ("2121", "1010"): 27,
                ("2121", "0101"): 27,
                ("1212", "1010"): 10,
                ("33", "0101"): 27,
                ("321", "0011"): 3,
                ("213", "1100"): 2,
            }
            assert misses["clip"] == 3 and misses["price"] == 27
            assert misses["later"] == (0 if level == 202 else 27), misses
            assert misses["forecast"] == (0 if level == 202 else 10), misses
    assert totals == {0: 18, 1: 36, 2: 18}
    print("Six panels of 96 passive openings and 12 pulse instructions.")
    print("Early 96/96. Later 96/96 on each patch, 86/96 on Level 5.")
    return results


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    summary()
