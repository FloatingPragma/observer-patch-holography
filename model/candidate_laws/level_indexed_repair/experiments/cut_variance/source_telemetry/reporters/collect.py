"""Ask fixed local reporters on the bounded Level 202 patch. No change to service."""

import argparse
from dataclasses import replace
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from acquire import (  # noqa: E402
    Settlement,
    advance_reserved,
    grants,
    prepare,
    reserve,
    settle,
    switches,
)

WRITERS = {"quiet": (), "one": (4,), "copy": (4, 4), "same": (4, 13), "pair": (4, 6)}
HOMES = (0, 4, 6, 13)


def query(source, writers):
    run = reserve(source, [0] * 40)
    advance_reserved(run, [0] * 32, limit=0)
    run.mask[0] |= 1
    waiting = set(writers)
    while waiting and not run.settled:
        advance_reserved(run, limit=1)
        for home in tuple(waiting):
            word = run.words(home)
            hits = np.flatnonzero(((word & 7) >= 3) & ((word & 8) != 0))
            if not len(hits):
                continue
            first = int(hits[0])
            assert np.all((word[first:] & 7) >= 3)
            balance = 2 * int(np.count_nonzero((word[:first] & 7) < 3)) - first - 3
            assert balance in (0, 1)
            moved = balance if home == 13 else 1 - balance
            for slot, author in enumerate(writers):
                if author == home:
                    run.mask[home] |= (2 << (2 * slot)) << moved
            waiting.remove(home)
    advance_reserved(run)
    assert run.settled
    return run


def compare_tickets(bank, start, end):
    """Match field contents in order on every working door, including the probes."""
    sent, got, books = {}, {}, {}
    for h in map(int, np.flatnonzero(end != start)):
        word = bank.words(h)[start[h] : end[h]].tobytes()
        books[h] = word
        for value in word:
            op = value & 7
            if op < 3:
                v = int(bank.near[h, op])
                if v != bank.a.sink:
                    sent.setdefault((h, v), bytearray()).append(value >> 3)
            else:
                u = int(bank.priority[h, op - 3])
                got.setdefault((u, h), bytearray()).append(value >> 3)
    assert sent == got
    return books, sum(map(len, sent.values()))


def trial(source, writers):
    run = query(source, writers)
    start = source.debit + source.credit
    end = run.debit + run.credit
    marks = {str(h): run.words(h)[start[h] :].tobytes().hex() for h in HOMES}
    stops = [end]
    for _ in range(8):
        advance_reserved(run, [0])
        assert run.settled
        stops.append(run.debit + run.credit)
    books, matches = compare_tickets(run, start, stops[-1])
    # Local prefix lengths separate all eight releases, including zero returns.
    motion = {h: bytes(x & 7 for x in w) for h, w in books.items()}
    limits = np.array(stops) - start
    return marks, motion, limits, matches


def collect(seed):
    a = prepare(202, seed=seed, stock=4, reverse_priority=True)
    bank = Settlement(replace(a, mask=np.zeros_like(a.mask))).advance()
    pairs = switches(bank)
    assert pairs == [(0, 3), (2, 9), (4, 13), (6, 1)]
    result = {}
    for m in (0, 4, 8, 12):
        source = settle(bank, grants(m, pairs, "location"))
        row = {
            "before": {str(h): source.words(h).tobytes().hex() for h in HOMES},
            "query": {},
        }
        for mode, writers in WRITERS.items():
            words, motion, limits, matches = trial(source, writers)
            row["query"][mode] = words
            if mode == "quiet":
                reference, cuts = motion, limits
                row["workingTickets"] = matches
                digest = sha256(cuts.astype("<i8").tobytes())
                for h in sorted(motion):
                    digest.update(motion[h])
                row["directionsAndStops"] = digest.hexdigest()
                row["atZero"] = cuts[:, 0].tolist()
                row["doorsAtZero"] = motion[0].hex()
            else:
                assert motion == reference and np.array_equal(cuts, limits)
                assert matches == row["workingTickets"]
        result[str(m)] = row
    print(seed, [v["atZero"][0] for v in result.values()], flush=True)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    opt = parser.parse_args()
    if not __debug__:
        parser.error("Assertions are required")
    out = {s: collect(s) for s in range(1499, 1511)}
    path = HERE / "books.json.gz"
    raw = json.dumps(out, sort_keys=True, separators=(",", ":")).encode()
    if opt.record:
        path.write_bytes(gzip.compress(raw, mtime=0))
    else:
        assert gzip.decompress(path.read_bytes()) == raw
