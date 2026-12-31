"""Prediction and scoring for the three groups adjacent to 408. Python alone."""

from collections import Counter
import gzip
from hashlib import sha256
from itertools import groupby, islice
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "panels.py"))
PIN = "2775159a7f379cfb6f6d78e9c2572f0db281c4b7acbd0e88ab0dc561a176b2d9"


def load():
    data = (HERE / "panels.json.gz").read_bytes()
    assert sha256(data).hexdigest() == PIN
    return json.loads(gzip.decompress(data))


def intakes(priority, raw):
    for got, group in groupby(bytes.fromhex(raw), lambda v: v % 8 >= 3):
        if got:
            yield tuple(priority[v % 8-3] for v in group)


def forecast(roster, views, first, width=5, forward=True):
    dates = {}
    for branch in P["PANELS"]:
        panel = branch[:width]
        signals = {u: P["tickets"](*roster[u], views[u]) for u in panel}
        dates[panel[0]] = P["date"](panel, signals, forward)
    return P["combine"](dates, first), dates


def score(roster, arm):
    views = {int(k): P["redact"](w) for k, w in arm["words"].items()}
    first = list(islice(intakes(roster[408][1], arm["receiver"]), 2))
    predictions = {
        tag: forecast(roster, views, first, width, forward)
        for tag, width, forward in (("primary", 5, True), ("short", 3, True),
                                    ("joined", 5, False))
    }
    # Unseal the books. Test every dated ticket, including beyond a gap.
    observed = list(intakes(roster[408][1], arm["receiver"]))
    counts = Counter(available=len(observed)-2)
    for h, data in views.items():
        paid, _, doors = P["tickets"](*roster[h], data)
        if h in first[0] and predictions["primary"][0] is not None:
            counts["immediate"] += sum(v == 408 and i is not None
                                       for (v, _), i in paid.items())-2
        assert doors == [v % 8 for v in bytes.fromhex(arm["words"][str(h)]) if v % 8 < 3]
    for tag, (guess, dates) in predictions.items():
        if guess is None:
            counts[tag, "abstain"] += 1
            continue
        assert guess == observed[:len(guess)]
        counts[tag, "held"] += len(guess)-2
        counts[tag, "irregular"] += sum(len(g) < 3 for g in guess[2:])
        counts[tag, "receipts"] += sum(map(len, guess[2:]))
        ranks = Counter()
        previous = -1
        for intake in observed:
            values = set()
            for u in intake:
                ranks[u] += 1
                table, _ = dates[u]
                if ranks[u] in table:
                    values.add(table[ranks[u]])
            if values:
                value, = values
                assert value > previous
                previous = value
        for u, (table, length) in dates.items():
            assert max(table) <= ranks[u]
            counts[tag, "dates"] += len(table)-2
            counts[tag, "longest"] = max(counts[tag, "longest"], length)
    return counts


def check():
    totals = {"ordinary": Counter(), "reserve": Counter(), "low": Counter()}
    for row in load():
        roster = {int(u): data for u, data in row["roster"].items()}
        for name, arm in row["arms"].items():
            counts = score(roster, arm)
            if name == "ordinary":
                assert counts["primary", "held"] >= 150 and counts["primary", "irregular"] > 0
            if name == "low":
                assert counts["primary", "abstain"]
            summary = totals[name if name in totals else "reserve"]
            for tag in ("primary", "short", "joined"):
                key = tag, "longest"
                summary[key] = max(summary[key], counts.pop(key, 0))
            summary.update(counts)
    return totals


if __name__ == "__main__":
    if not __debug__:
        sys.exit("Enable assertions.")
    print(check())
