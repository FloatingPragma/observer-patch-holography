"""Compare clock readings with forecasts, keeping the path out of the local reader."""

from collections import Counter
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "read.py"))
load = LAB["load"]


def measure(tape, rank, launch):
    """Only the observer's book, its clock inlet and local release setting."""
    count = 0
    events = [(2, 2)] if launch else []
    for op in bytes.fromhex(tape):
        assert op < 6
        if op == rank+3:
            count += 1
        elif op >= 3:
            events.append((count, count + int(op-3 < rank)))
    assert count == 100 and len(events) == 2
    return tuple(b-a for a, b in zip(*events, strict=True))


def split(pages, roster, sink, drivers):
    flow, _ = LAB["P"]["tickets"](pages, roster, sink)
    for k in drivers:
        assert all(flow[k, v] == 100 for v in roster[k][0])
    science, instrument = {}, {}
    for key, w in pages.items():
        u = int(key)
        doors, payers = roster[u]
        buckets = [bytearray(), bytearray()]
        for op in bytes.fromhex(w):
            sender = u if op < 3 else payers[op-3]
            buckets[int(sender in drivers)].append(op)
        for group, values in zip((science, instrument), buckets, strict=True):
            if values:
                group[key] = values.hex()
    return science, instrument


def check():
    data = load(HERE / "books.json.gz")
    forecasts = load(HERE / "forecasts.json.gz")
    baseline = load(HERE.parent / "held.json.gz")
    original = load(HERE.parent.parent / "books.json.gz")
    training = load(HERE.parent / "training.json.gz")
    assert data.keys() == forecasts.keys() == baseline.keys()
    stats = Counter()
    for key, cases in data.items():
        level = int(key.split("/")[0])
        roster = {int(u): w for u, w in training[key]["roster"].items()}
        sink = original[key]["sink"]
        assert cases.keys() == forecasts[key].keys() == baseline[key].keys()
        for case, (quiet, live) in cases.items():
            first = case.split("/")[-1]
            sites = forecasts[key][case]
            drivers = {k for k, _ in sites.values()}
            assert split(quiet, roster, sink, drivers) == ({}, quiet)
            assert split(live, roster, sink, drivers) == (baseline[key][case], quiet)
            for h, (k, expected) in sites.items():
                rank = roster[int(h)][1].index(k)
                raw, ticks = measure(live[h], rank, h == first)
                stats[level, raw-ticks] += 1
                assert ticks == expected, (key, case, h, raw, ticks, expected)
    print("Raw minus corrected by level", stats)
    assert stats == {(2, -1): 16, (2, 0): 73, (2, 1): 24,
                     (3, -1): 13, (3, 0): 96, (3, 1): 17,
                     (202, -1): 7, (202, 0): 83, (202, 1): 36}
    return stats


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        raise SystemExit("Enable assertions and run without arguments.")
    check()
