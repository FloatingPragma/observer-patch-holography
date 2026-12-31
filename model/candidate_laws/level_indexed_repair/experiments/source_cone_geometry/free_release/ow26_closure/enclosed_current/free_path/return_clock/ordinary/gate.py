"""Audit matched purchases and the pure repair with no clocks or collectors."""

from collections import Counter
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
DELAY = run_path(str(HERE / "delay.py"))
LAB = DELAY["LAB"]
PRE = LAB["PRE"]
load = PRE["load"]


def tape(words, h):
    return bytes.fromhex(words.get(str(h), ""))


def wait_at_nine(book):
    """Stop at the issue to 2. Count the receipts from 20 preceding it."""
    slots = [b % 8 for b in book]
    return max(0, slots[:slots.index(2)].count(5)-1)


def prior(stages):
    versions, credits = Counter(), Counter()
    for stage in stages:
        for h, data in stage.items():
            w = bytes.fromhex(data)
            versions[int(h)] += len(w)
            credits[int(h)] += sum(x % 8 >= 3 for x in w)
    return versions, credits


def ordinary(row, old, roster, version):
    """The first arrival survives the extra ordinary purchase."""
    books = row["words"]
    assert LAB["remove"](books, roster, 0, direct=0) == books
    for h, door in ((2, 4), (9, 2)):
        original = tape(old, h)
        stop = next(i+1 for i, t in enumerate(original) if t % 8 == door)
        assert tape(books, h)[:stop] == original[:stop]
    assert wait_at_nine(tape(books, 9)) == 0
    if "20" in old:
        assert row["trigger"] == version[20]+1
        assert tape(books, 20)[:2] == tape(old, 20)
        assert books != old
    else:
        assert row["trigger"] is None and books == old


def purchase(run, reference, site, keep, roster, version, credits):
    """Reconstruct the work from the paying door, cuts and bilateral receipts."""
    assert run["answer"] == reference["answer"]
    assert run["turns"] == reference["turns"] and run["refund"] == reference["refund"]
    active = LAB["remove"](run["words"], roster, run["turns"])
    baseline = LAB["remove"](reference["words"], roster, reference["turns"])
    if str(site) not in baseline:
        assert site == 20 and not run["cuts"] and run["trigger"] is None
        assert active == baseline and run["words"] == reference["words"]
        return
    assert run["trigger"] == version[site]+1
    assert tape(baseline, site) == bytes.fromhex("fbfa")
    assert tape(active, site) == bytes.fromhex("fb"+"faf8f9"*7+"fa")
    # Keep one side-2 payment. All other deposits from this site are collected.
    targets = roster[site][0]
    cost = Counter()
    restored = dict(active)
    restored[str(site)] = baseline[str(site)]
    for door, v in enumerate(targets):
        tag = 8*31 + 3 + roster[v][1].index(site)
        book = tape(active, v)
        paid = 0
        count = credits[v]
        clean = bytearray()
        for x in book:
            count += int(x % 8 >= 3)
            if x == tag:
                paid += 1
                if door != 2 or paid != keep:
                    cost[v, count] += 1
                    continue
            clean.append(x)
        assert paid == 7 + int(door == 2)
        if clean:
            restored[str(v)] = clean.hex()
        else:
            del restored[str(v)]
    assert restored == baseline
    assert len(run["cuts"]) == 21 and Counter(map(tuple, run["cuts"])) == cost


def contrast(group):
    first = group["first"]
    changed = "20" in first["words"]
    for key in ("fourth", "eighth"):
        left, right = first["words"], group[key]["words"]
        diff = {h for h in left.keys() | right.keys() if left.get(h) != right.get(h)}
        assert diff == ({"2", "9"} if changed else set())
        assert first["readers"] == group[key]["readers"]
        for h in ("2", "9"):
            assert Counter(bytes.fromhex(left[h])) == Counter(bytes.fromhex(right[h]))
    return changed


def check():
    raw = load(HERE / "gate.json.gz")
    delay = load(HERE / "delay.json.gz")
    free = load(HERE / "paired.json.gz")
    stops = load(HERE / "passage.json.gz")
    books, roster, _, _, _ = PRE["setup"](PRE["KEY"], 3, 96)
    assert roster[9] == [[18, 20, 2], [2, 18, 20]]
    assert roster[20][0] == [37, 39, 9] and roster[24][0] == [13, 11, 43]
    assert raw.keys() == delay.keys() == free.keys() == stops.keys()
    missed = set()
    changed = total = 0
    for key, row in raw.items():
        assert row["prep"] == free[key]["prep"]
        version, credits = prior([books, *row["prep"]])
        ordinary(row["ordinary"], free[key]["free"], roster, version)
        if "20" not in free[key]["free"]:
            missed.add(key)
        assert set(row) == set(delay[key]) | {"ordinary"}
        for label in delay[key].keys() - {"prep"}:
            group = row[label]
            assert set(group) == {"first", "fourth", "eighth", "after"}
            changed += contrast(group)
            total += 1
            base = delay[key][label]
            for arm, run in group.items():
                answer = wait_at_nine(tape(run["words"], 9))
                forecasts = DELAY["estimates"](run)
                count = DELAY["return_count"](run)
                extra = count - DELAY["return_count"](stops[key]["7"])
                assert all(n+answer == extra for n in forecasts)
                assert forecasts == DELAY["estimates"](base)
                assert answer == count - DELAY["return_count"](base)
                keep = {"first": 1, "fourth": 4, "eighth": 8, "after": 8}[arm]
                site = 24 if arm == "after" else 20
                assert answer == (keep-1 if site == 20 and key not in missed else 0)
                purchase(run, base, site, keep, roster, version, credits)
    assert missed == {"37", "60", "89"}
    assert (changed, total) == (318, 321)
    print("Station 9 resolves", changed, "equal-cost comparisons out of", total)
    return changed, total


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        raise SystemExit("Enable assertions and run without arguments.")
    check()
