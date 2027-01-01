"""Receipt dates on the P -> A link. The interval calculation reads no books."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

FOUR = Path(__file__).resolve().parents[2] / "experiments/tidal_shape/reply_area/four"


def bands(sites, doors, first, inlets, sink):
    """Solve by checked integer witnesses, in units of 1/55. Key by P's x mod 3."""
    p, a, _, _, d = sites[-5:]
    near = d in doors[-4]
    values = (24, 17, 27, 9, 24) if near else (21, 8, 24, 9, 3)
    h = dict.fromkeys(sites + [sink], 0)
    h.update(zip(sites[-5:], values))
    k = h[p]
    priority = inlets[-4]
    bounds = {}
    for u, slots, start in zip(sites, doors, first):
        # i earlier issues mod 3, t now. Five slots cover two plus three.
        rotor = [slots[(start + n) % 3] for n in range(5)]
        delta = [55 * (v == a) - k * (v == p) + h[v] - h[u] for v in rotor]
        assert sum(delta[:3]) == 0
        limit = 3 if u in sites[:-5] else sum(v != sink for v in slots)
        if u % 2 != p % 2:
            limit = 0
        choices = []
        for i, t in product(range(3), range(limit + 1)):
            paid = rotor[i : i + t]
            if u == p and a not in paid:
                continue
            late = a in paid and priority.index(u) > priority.index(p)
            value = sum(delta[: i + t]) - sum(h[v] for v in paid) - 55 * late
            choices.append(((i + t) % 3, value))
        if u == p:
            for phase, value in choices:
                assert bounds.setdefault(phase, (value, value)) == (value, value)
            assert len(bounds) == 2
        else:
            low, high = min(v for _, v in choices), max(v for _, v in choices)
            if u in sites[:-5]:
                assert low == high == 0
                continue
            bounds = {
                phase: (lo + low, hi + high) for phase, (lo, hi) in bounds.items()
            }
    return k, bounds


def stamps(row):
    """Only the two signed books. Match the same directed original by ordinal."""
    p, a = row["sites"][-5:-3]
    issue = row["doors"][-5].index(a)
    receipt = 3 + row["inlets"][-4].index(p)
    xs, ys = [], []
    x = y = 0
    for mark in bytes.fromhex(row["books"][-5]):
        x += mark >= 3
        if mark == issue:
            xs.append(x)
    for mark in bytes.fromhex(row["books"][-4]):
        y += mark >= 3
        if mark == receipt:
            ys.append(y)
    assert len(xs) == len(ys)
    return tuple(zip(xs, ys))


def dates(x, k, bounds):
    lo, hi = bounds[x % 3]
    return range((k * x + lo + 54) // 55, (k * x + hi) // 55 + 1)


def common(far, near):
    """Check all x for overlap of integer bands. The slopes bound the search."""
    assert far.keys() == near.keys()
    for phase in far:
        last = (far[phase][1] - near[phase][0]) // 3
        for x in range(phase, last + 1, 3):
            for y in dates(x, 21, far):
                if y in dates(x, 24, near):
                    yield x, y


def check():
    raw = decompress((FOUR / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == (
        "264a80bc1e7e97ea3a82ae38d42497f719d4813bf87177f1c2fc5c1645bc4028"
    )
    replay = run_path(str(FOUR / "read.py"))["replay"]
    forecasts, records = {}, {}
    overlap = 0
    for row in json.loads(raw):
        k, bounds = bands(
            *(row[name] for name in ("sites", "doors", "first", "inlets", "sink"))
        )
        c, reverse = row["sites"][-2], row["reverse"]
        key = c, reverse, k
        assert forecasts.setdefault(key, bounds) == bounds
        w, _, _, n, overlaps = replay(row)
        assert (w, k) in ((0, 24), (2, 21))
        pairs = stamps(row)
        assert n == len(pairs)
        overlap += n if overlaps else 0
        release = key + (row["funds"],)
        assert release not in records
        records[release] = pairs
    assert len(forecasts) == 12 and len(records) == 36 and overlap == 1614

    assert forecasts[33, False, 21][59 % 3] == (-24, 64)
    assert forecasts[33, False, 24][59 % 3] == (-52, 109)
    for c in (33, 5, 138):
        last = max(
            pair
            for left, right in product((False, True), repeat=2)
            for pair in common(forecasts[c, left, 21], forecasts[c, right, 24])
        )
        assert last == {33: (36, 14), 5: (58, 22), 138: (37, 14)}[c]
        print("C, last intersection of integer bands:", c, last)

    totals, sizes = Counter(), Counter()
    for (c, reverse, k, funds), pairs in records.items():
        other = 45 - k
        for x, y in pairs:
            forecast = dates(x, k, forecasts[c, reverse, k])
            assert y in forecast
            rejected = y not in dates(x, other, forecasts[c, reverse, other])
            assert x < 59 or rejected
            totals[funds, "all"] += 1
            totals[funds, "late"] += x >= 59
            totals[funds, "rejected"] += rejected
            sizes[len(forecast)] += 1
        if c == 33 and funds == 5400:
            assert pairs[19] == (59, 23 if k == 21 else 26)
    assert len(set(records.values())) == 18
    assert sizes == {1: 655, 2: 2291, 3: 3366, 4: 568}
    print("Numbers of integer dates per forecast:", dict(sorted(sizes.items())))
    for funds, expected in [
        (5400, (3652, 3424, 3566)),
        (1800, (3188, 2960, 3102)),
        (60, (40, 0, 8)),
    ]:
        counts = tuple(totals[funds, t] for t in ("all", "late", "rejected"))
        assert counts == expected
        print("Funds, contacts, x >= 59, wrong attachment rejected:", funds, *counts)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
