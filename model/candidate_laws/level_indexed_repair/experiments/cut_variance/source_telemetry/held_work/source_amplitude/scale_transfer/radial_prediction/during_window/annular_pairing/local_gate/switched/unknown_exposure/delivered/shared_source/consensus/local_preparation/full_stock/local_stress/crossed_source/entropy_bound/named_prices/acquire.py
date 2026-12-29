"""Price two named tasks and carry the measured prices to the early boundary observer."""

from argparse import ArgumentParser
from array import array
from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
prefix = run_path(str(HERE.parents[5] / "prefixes.py"))
rig = prefix["rig"]
PATHS = ((3, 8, 19, 6, 17, 28, 49, 72, 103), (6, 17, 28, 49, 72, 103))
TARGET = {3: 8, 6: 1}


def version(bank, h):
    return len(bank.words(h))


def grant(bank, h, count):
    cut = version(bank, h)
    rig["take"](bank, {h: count}, limit=0)
    assert bank.funding_log[h, cut][-1] == count


def price(bank, sites, h):
    # This native attempt on an unfunded worker must leave its journal unchanged.
    start = version(bank, h)
    try:
        rig["pay"](bank, array("i", [h]))
    except RuntimeError as error:
        if str(error) != "native payment failed (8)":
            raise
    else:
        raise AssertionError("Worker could already afford a payment")
    assert version(bank, h) == start
    contacts = []
    for _ in range(3):
        before = rig["point"](bank)
        grant(bank, h, 1)
        rig["pay"](bank, array("i", [h]))
        word = int(bank.words(h)[-1])
        peer = sites[h]["near"][word & 7]
        assert version(bank, peer) == before[peer] + 1
        ticket = int(bank.words(peer)[-1])
        assert sites[peer]["priority"][(ticket & 7) - 3] == h
        assert word >> 3 == ticket >> 3
        contacts.append([peer, word, ticket])
    order = [x[0] for x in contacts]
    assert sorted(order) == sorted(sites[h]["near"])
    return order.index(TARGET[h]) + 1, dict(start=start, contacts=contacts)


def frame(bank, sites, path, symbol, tag):
    for h in path:
        grant(bank, h, tag)
    start = rig["point"](bank)
    n = symbol
    for j, h in enumerate(path):
        if j:
            slot = 3 + sites[h]["priority"].index(path[j - 1])
            n = sum((int(w) & 7) == slot for w in bank.words(h)[start[h] :])
        if h != 103:
            rig["pay"](bank, array("i", [h]) * (3 * n))
    assert n == symbol
    return rig["since"](bank, start), [int(start[103]), version(bank, 103)]


def acquire():
    rows, roster = {}, {}
    for _, arm, m, bank, _, marks, gates, _, sites in prefix["marked_frames"]():
        if arm != "annulus":
            continue
        left, right = marks[103]
        words = bytes(bank.words(103)[left:right])
        assert len(words) <= 1 and all((w & 7) == 5 for w in words)
        pool = sum(b - a for a, b in marks.values())
        assert len(gates) == 40 and pool == 7
        row = dict(mark103=[left, right], early103=words.hex(), pooled=pool, modes={})
        budget = Counter({3: 3, 6: 3, 103: 1})
        for path in PATHS:
            for h in path:
                budget[h] += 2 * 12
            assert all(
                v in sites[u]["near"] for u, v in zip(path[:-1], path[1:], strict=True)
            )
        for mode in ("paid", "constant"):
            child = rig["radial"]["reserve"](bank, budget)
            measured, tasks = {}, {}
            for h in TARGET:
                measured[h], tasks[h] = price(child, sites, h)
            if mode == "paid":
                row["tasks"] = tasks
            else:
                assert row["tasks"] == tasks
            frames, cuts = [], []
            for path in PATHS:
                n = measured[path[0]] if mode == "paid" else 1
                for symbol in (n, 4 - n):
                    tape, cut = frame(child, sites, path, symbol, 12)
                    frames.append(tape)
                    cuts.append(cut)
                    for key in tape:
                        h = int(key)
                        roster[h] = {k: sites[h][k] for k in ("near", "priority")}
            close = version(child, 103)
            grant(child, 103, 1)
            assert cuts[-1][1] == close
            ledger = [
                [site_version, list(amounts)]
                for (h, site_version), amounts in sorted(child.funding_log.items())
                if h == 103 and site_version >= left
            ]
            row["modes"][mode] = dict(frames=frames, cuts103=cuts, funding103=ledger)
        rows[str(m)] = row
    assert len(rows) == 16
    return dict(roster=roster, cases=rows)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions.")
    result = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    archive = HERE / "receipts.json.gz"
    if args.record:
        archive.write_bytes(gzip.compress(result, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == result
    print(
        "Replayed 32 marked trials, two bilateral three-grant price tasks and four frames per trial."
    )
