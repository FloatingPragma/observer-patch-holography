"""Measure task prices and immediately spendable units before, during and after reporting."""

from argparse import ArgumentParser
from array import array
from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
mounted = run_path(str(HERE / "acquire.py"))
rig, prefix = mounted["rig"], mounted["prefix"]
PATHS, TARGET = mounted["PATHS"], mounted["TARGET"]
grant, version = mounted["grant"], mounted["version"]


def attempt(bank, sites, h):
    neighbours = sites[h]["near"]
    starts = [version(bank, v) for v in neighbours]
    before = version(bank, h)
    try:
        rig["pay"](bank, array("i", [h]))
    except RuntimeError as exc:
        if str(exc) != "native payment failed (8)":
            raise
        assert version(bank, h) == before
        assert [version(bank, v) for v in neighbours] == starts
        return None
    assert version(bank, h) == before + 1
    word = int(bank.words(h)[-1])
    side = word & 7
    assert side < 3
    v = neighbours[side]
    assert [version(bank, u) - n for u, n in zip(neighbours, starts, strict=True)] == [
        int(u == v) for u in neighbours
    ]
    ticket = int(bank.words(v)[-1])
    assert (
        3 <= ticket & 7 < 6
        and sites[v]["priority"][(ticket & 7) - 3] == h
        and ticket >> 3 == word >> 3
    )
    return word, ticket


def assay(parent, sites):
    """A disposable continuation; only the two non-adjacent respondents spend."""
    bank = rig["radial"]["reserve"](parent, {h: 6 for h in TARGET})
    out = {}
    for h in TARGET:
        begin = version(bank, h)
        credit = int(bank.credit[h])
        grant(bank, h, 1)
        spent = []
        for _ in range(64):
            entry = attempt(bank, sites, h)
            if entry is None:
                break
            spent.append(entry)
        else:
            raise AssertionError("No refusal within enrolled work allowance")
        restored = []
        for _ in range(3):
            grant(bank, h, 1)
            restored.append(attempt(bank, sites, h))
        assert all(restored)
        end = version(bank, h)
        grant(bank, h, 2)
        # Include exactly this assay's admissions at each endpoint. Earlier marks
        # may occupy the same local version as the assay's initial one-unit mark.
        additions = {begin: 1, **{v: 1 for v in range(begin + len(spent), end)}, end: 2}
        assert all(
            bank.funding_log[h, v][-1] == amount for v, amount in additions.items()
        )
        assert end - begin == len(spent) + 3 and int(bank.credit[h]) == credit
        out[h] = dict(
            begin=begin,
            end=end,
            credit=credit,
            paid=spent,
            recharged=restored,
            grants=additions,
        )
    return out


def held(parent, sites, d):
    """Buy the seventh and fourteenth target payments under a fixed grant cap."""
    rows = {}
    for shortage in (0, 1):
        bank = rig["radial"]["reserve"](parent, {3: 8, 6: 8})
        case = {}
        for h, kth, stock in ((3, 7, 16), (6, 14, 36)):
            want = TARGET[h]
            cost = d[h] + 3 * (kth - 1) - stock
            budget = cost - shortage
            start = version(bank, h)
            grant(bank, h, budget)
            paid, hits = [], 0
            while hits < kth:
                entry = attempt(bank, sites, h)
                if entry is None:
                    break
                paid.append(entry)
                hits += sites[h]["near"][entry[0] & 7] == want
            assert hits == kth - shortage
            end = version(bank, h)
            rescue = None
            if shortage:
                grant(bank, h, 1)
                rescue = attempt(bank, sites, h)
                assert rescue is not None and sites[h]["near"][rescue[0] & 7] == want
            close = version(bank, h)
            grant(bank, h, 2)
            assert (
                bank.funding_log[h, start][-1] == budget
                and bank.funding_log[h, close][-1] == 2
            )
            if shortage:
                assert bank.funding_log[h, end][-1] == 1
            case[h] = dict(
                start=start,
                budget=budget,
                paid=paid,
                end=end,
                rescue=rescue,
                close=close,
            )
        rows[shortage] = case
    return rows


def acquire():
    original = json.loads(gzip.decompress((HERE / "receipts.json.gz").read_bytes()))
    rows = {}
    for _, arm, m, base, _, _, _, _, sites in prefix["marked_frames"]():
        if arm != "annulus":
            continue
        original_case = original["cases"][str(m)]
        budget = Counter({3: 3, 6: 3, 103: 1})
        for path in PATHS:
            for h in path:
                budget[h] += 24
        rows[m] = {}
        for mode in ("paid", "constant"):
            bank = rig["radial"]["reserve"](base, budget)
            results, frames = {}, []
            measured = {}
            for h in TARGET:
                measured[h], contacts = mounted["price"](bank, sites, h)
                assert contacts == original_case["tasks"][str(h)]
            results["before"] = assay(bank, sites)
            for path in PATHS:
                n = measured[path[0]] if mode == "paid" else 1
                for symbol in (n, 4 - n):
                    words, _ = mounted["frame"](bank, sites, path, symbol, 12)
                    frames.append(words)
                    if len(frames) in (1, 3):
                        results[f"afterData{path[0]}"] = assay(bank, sites)
            grant(bank, 103, 1)
            assert frames == original_case["modes"][mode]["frames"]
            results["closed"] = assay(bank, sites)
            results["held"] = held(bank, sites, measured)
            rows[m][mode] = results
    assert len(rows) == 16
    return rows


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions.")
    payload = json.dumps(acquire(), separators=(",", ":"), sort_keys=True).encode()
    archive = HERE / "work.json.gz"
    if args.record:
        archive.write_bytes(gzip.compress(payload, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == payload
    print(
        "Replayed the original 128 reporting frames, the 256 local work assays and their funded restarts."
    )
