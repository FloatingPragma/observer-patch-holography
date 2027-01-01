"""What a clock reads when one outside payer misses a delivery."""

from collections import Counter
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
STRIP = run_path(str(HERE / "strip.py"))


DIGESTS = {
    "whole": "b92cef4f51ab70ae24cc918227bbec83274002c559f087b0fa0989973fcc4c49",
    "patch": "4727ec8d9a5ec6a90d8e5f7e5a06ebaea357f8ff37a144c457a8253652879f39",
}


def load(key):
    raw = gzip.decompress((HERE / ("pulse-"+key+".json.gz")).read_bytes())
    assert sha256(raw).hexdigest() == DIGESTS[key]
    return json.loads(raw)


def intakes(words):
    groups = []
    issuing = True
    for byte in bytes.fromhex(words):
        side = byte % 8
        assert side < 6
        if side >= 3:
            if issuing:
                groups.append([])
            groups[-1].append(side-3)
        issuing = side < 3
    return groups


def clock(marks, payers, event):
    """Two cuts of the tip's receipt list, each read in two ways."""
    u, j = event
    a, b = marks[u]
    last = a[3*j-1]
    first = next(i for i, seen in enumerate(b, 1) if seen >= 3*j)
    assert 0 < last < first <= len(payers)
    return (last, first), (last//3, (first+2)//3), (
        payers[:last].count(0), payers[:first].count(0)
    )


def compare(base, row):
    line = row["line"]
    tip = row["path"][0]
    assert tip in (line[0], line[-1])
    direction = 1 if tip == line[-1] else -1
    priority = base["books"][str(tip)][1]
    assert priority[0] == line[7+6*direction]
    strip = {u: [*base["books"][str(u)][:2], row["books"][str(u)]]
             for u in line[1:-1]}
    size = STRIP["counter"](strip)
    groups = intakes(row["books"][str(tip)])
    payers = [v for group in groups for v in group]
    marks = {u: (a, b) for u, a, b in row["marks"]}
    stats = Counter()
    details = {}
    for i, n, x in product((5, 6), range(1, 6), range(-2, 3)):
        if abs(x) > n:
            continue
        start = line[7], i
        stop = line[7+2*x], i+n
        first = clock(marks, payers, start)
        second = clock(marks, payers, stop)
        spans = [tuple(q-p for p, q in zip(lo, hi, strict=True))
                 for lo, hi in zip(first, second, strict=True)]
        count = size(start, stop)
        target = (n+direction*x, n-direction*x)
        stats["count"] += count == n*n-x*x
        for word, pair in zip(("grouped", "direct"), spans[1:], strict=True):
            stats[word] += pair == target
            guess = R["predict"](count, pair[0])
            if guess is not None:
                stats[word+"_answers"] += 1
                stats[word+"_correct"] += guess == pair[1]
        details[i, n, x] = first, second, spans, count
    return stats, details, groups


def series(key):
    base = R["load"](key)
    data = load(key)
    total = Counter()
    for gap, row in zip((0, *range(1, 20, 2)), data, strict=True):
        assert gap == row["gap"]
        stats, details, groups = compare(base, row)
        total.update(stats)
        assert all(row["books"][str(u)] == data[0]["books"][str(u)]
                   for u in row["line"][1:-1])
        payers = [v for group in groups for v in group]
        tip, inlet = row["path"][:2]
        feed = base["books"][str(tip)][1].index(inlet)
        assert feed in (1, 2)
        for k, group in enumerate(groups[:16], 1):
            assert group == [v for v in range(3) if v != feed or 2*k-1 != gap]
        for first, second, spans, _ in details.values():
            for side, expected in ((feed, spans[1]), (3-feed, spans[2])):
                elapsed = tuple(payers[a:b].count(side)
                                for a, b in zip(first[0], second[0], strict=True))
                assert elapsed == expected
        if gap in (0, 19):
            assert details[5, 5, 0][2] == [(15, 15-int(bool(gap))),
                                            (5, 5-int(bool(gap))), (5, 5)]
    return total


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    for key in ("whole", "patch"):
        print(key, series(key))
