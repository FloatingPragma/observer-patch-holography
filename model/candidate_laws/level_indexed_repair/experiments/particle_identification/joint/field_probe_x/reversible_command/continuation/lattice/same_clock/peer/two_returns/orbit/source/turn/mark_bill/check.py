"""Forecast D's purchase cost from H's reports, then audit the same records."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import groupby, product
import json
from pathlib import Path
from runpy import run_path

SOURCE = Path(__file__).resolve().parents[2]
DIGEST = "529d8abe5a77caa5ba10ad0486cdf199ab01bbcff1d1576206fb73bbe6632586"
CUTS = range(44, 49)


def reports(run, p_door, h):
    """Read only H's incoming payments and the registered Y marks there."""
    ops = (c for c in bytes.fromhex(run["words"][str(h)]) if c >= 3)
    marks, dates = {}, []
    q = latest = 0
    for op, m in zip(ops, run["marks"][1], strict=True):
        if op == p_door:
            q += 1
            if 41 <= q <= 56:
                marks[q] = m
        if 41 <= q <= 56 and m > latest:
            assert op == p_door
            dates.append(q)
        latest = m
    assert len(marks) == 16 and len(dates) == 4
    assert all(b - a == 4 for a, b in zip(dates, dates[1:]))
    return marks, dates


def deposits(run, d, f_door):
    """D counts exterior and branch arrivals following each ordinary triple."""
    book = bytes.fromhex(run["words"][str(d)])
    groups = book.split(bytes(range(3)))[1:49]
    assert len(groups) == 48 and all(c >= 3 for row in groups for c in row)
    return {
        q: (len(prefix) - prefix.count(f_door), prefix.count(f_door))
        for q in CUTS
        for prefix in [b"".join(groups[:q])]
    }


def prices(run):
    return {q: run["bills"][str(q)]["requests"][0].count("1") for q in CUTS}


def audit(lab, replay, stats):
    p, h, d, _, _, f, y = lab["sites"]
    chart = {int(k): v for k, v in lab["chart"].items()}
    fd, fy = (chart[f][0].index(u) for u in (d, y))
    assert {fd, fy} == {0, 1}
    correction = 1 + int(fd < fy)
    p_door = 3 + chart[h][1].index(p)
    f_door = 3 + chart[d][1].index(f)
    runs = lab["runs"]
    baseline = deposits(runs["00free"], d, f_door)
    records = {}
    for key, run in runs.items():
        marks, dates = reports(run, p_door, h)
        forecast = {
            q: 40 + 3 * q - baseline[q][0] - marks[q] - correction for q in CUTS
        }
        records[key] = marks, dates
        bills = prices(run)
        actual = deposits(run, d, f_door)
        turns = [
            tuple(group)
            for send, group in groupby(
                bytes.fromhex(run["words"][str(f)]), lambda c: c < 3
            )
            if send
        ]
        for q in CUTS:
            assert actual[q][0] == baseline[q][0]
            if q not in dates:
                stats["stale"] += 1
                stats["stale failures"] += forecast[q] != bills[q]
                continue
            assert forecast[q] == bills[q]
            assert actual[q][1] == marks[q] + correction
            assert list(map(len, turns[q - 3 : q])) == [2, 3, 2]
            assert fy in turns[q - 3]
            assert sum(fy in row for row in turns[: q - 2]) == marks[q]
            stats["new reports"] += 1
        # Rebuild the complete histories and purchases independently of the forecast.
        replay(lab, chart, key)
        stats["histories"] += 1

    for z, r in product(range(2), range(8)):
        for left, right, expected in (("three", "leaf", 2), ("four", "free", 3)):
            a, b = (f"{z}{r}{name}" for name in (left, right))
            ma, da = records[a]
            mb, db = records[b]
            assert da == db
            gap = ma[41] - mb[41]
            assert gap == expected and all(ma[q] - mb[q] == gap for q in ma)
            ca, cb = prices(runs[a]), prices(runs[b])
            for q in CUTS:
                assert ca[q] + gap == cb[q]
                stats["paired prices"] += 1
            stats["pairs"] += 1


def check():
    raw = decompress((SOURCE / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    replay = run_path(str(SOURCE / "verify.py"))["replay"]
    stats = Counter()
    for lab in json.loads(raw):
        audit(lab, replay, stats)
    expected = {
        "histories": 256,
        "new reports": 320,
        "stale": 960,
        "stale failures": 880,
        "pairs": 64,
        "paired prices": 320,
    }
    assert dict(stats) == expected
    return expected


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
