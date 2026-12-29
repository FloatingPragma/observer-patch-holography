"""First joint receipts, matched independently to their payer's issues."""

from collections import Counter, defaultdict
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
T = runpy.run_path(str(HERE / "timing.py"))
M = T["M"]
R = M["R"]
# Each pair of numbers specifies receipt ordinals, not book offsets.
PREDICTIONS = (
    ("3", [2282, 2302], [2302, 2284, 2282, 2280],
     {2276: (5, 8), 2290: (5, 7), 2190: (7, 10), 2198: (9, 10), 2202: (7, 10)}),
    ("202", [1120, 1334], [1116, 914, 1334, 1332], {1120: (3, 5), 1122: (7, 10)}),
    ("3", [2274], [2272, 2198, 2274, 2230], {2276: (3, 4)}),
    ("202", [1116], [1334, 1332, 1338, 920], {1116: (3, 4)}),
)


def receipts(u, books, roster):
    """Match the nth receipt on each contact to the nth payment on that contact."""
    paid = defaultdict(list)
    priority = roster[str(u)][1]
    for v in priority:
        slot = roster[str(v)][0].index(u)
        paid[v] = [w >> 3 for w in bytes.fromhex(books[v]) if w % 8 == slot]
    first = {}
    counts = Counter()
    credit = 0
    for byte in bytes.fromhex(books[u]):
        slot = byte % 8
        if slot < 3:
            continue
        assert slot < 6
        credit += 1
        payer = priority[slot-3]
        mask = paid[payer][counts[payer]]
        counts[payer] += 1
        assert mask == byte >> 3
        for bit in (1, 2, 4, 8):
            if bit & mask:
                first.setdefault(bit, credit)
        if len(first) == 4:
            return tuple(first[k] for k in (1, 2, 4, 8))
    raise AssertionError("Incomplete comparison")


def pins(d, ticks):
    """Intersect the two ranges at each common receipt. No steady rate."""
    result = []
    for i in (0, 2):
        assert ticks[i] == ticks[i+1]
        lower, upper = max(d[i:i+2]), min(d[i:i+2])+1
        assert lower == upper
        result.append(lower)
    return tuple(result)


def check():
    with gzip.open(HERE / "coincidence.json.gz") as f:
        cases = json.load(f)
    counts = Counter()
    for data, (key, withdrawals, marks, receivers) in zip(cases, PREDICTIONS, strict=True):
        motion, base, _ = M["read"](key)
        assert data["key"] == key and data["marks"] == marks and data["law"] == base["law"]
        points = R["calibrate"](base)
        for (missing, _, words), target in zip(data["rows"], (withdrawals, []), strict=True):
            assert missing == target
            original, = [raw for reserve, sites, _, raw in motion["rows"]
                         if not reserve and sites == missing]
            for old, new in zip(original, words, strict=True):
                assert [v % 8 for v in bytes.fromhex(old)] == [v % 8 for v in bytes.fromhex(new)]
            books = dict(zip(motion["near"], words, strict=True))
            for u, pair in receivers.items():
                d = tuple(R["local"](points[u], points[v]) for v in marks)
                ticks = receipts(u, books, base["books"])
                groups = T["five"](books[u], True)[:4]
                if not missing:
                    assert groups == d and ticks[0] < ticks[1] and ticks[2] < ticks[3]
                    counts["separated"] += 1
                    continue
                assert ticks == (pair[0], pair[0], pair[1], pair[1])
                a, b = pins(d, ticks)
                assert groups == (a, a, b, b)
                assert b-a == len(missing)-1
                counts[b-a, ticks[2]-ticks[0]] += 1
    return counts


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
