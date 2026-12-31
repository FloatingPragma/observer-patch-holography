"""Settle complete Level 1 openings and compare two independent readings of order."""

import argparse
from dataclasses import replace
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
READER = run_path(str(HERE / "read.py"))
A, B = READER["PAIRS"]
HANDS = (
    "2022222012120001210210122111122012121121010020202201002"
    "1202102110220021112210020111001201212100221121120102012"
    "012002102201212020210111010010220220210212121022121"
)


def opening(prepare, *, mute=False, reverse=False, seed=None):
    if seed is None:
        a = prepare(1, stock=1, placement=537, mute_fifth=mute, reverse_priority=reverse)
        assert a.sources[-1] == B
        a.hand[:] = list(map(int, HANDS))
    else:
        a = prepare(1, stock=1, seed=seed, reverse_priority=reverse)
    a.stock[1] = 2
    return a


def change(a, i, j, h=None, turn=0):
    b = replace(a, hand=a.hand.copy(), stock=a.stock.copy())
    b.hand[2], b.hand[33] = i, j
    if h is not None:
        if turn:
            b.hand[h] = (b.hand[h] + turn) % 3
        else:
            b.stock[h] += 1
    return b


def monitor(a, run, settlement):
    # Register 0 must be even. Exchange whole homes, preserving physical names,
    # lane, local priority, the collector and every initial setting.
    idx = np.arange(a.sink + 1, dtype=np.int32)
    idx[[0, 1, B, B+1]] = [B, B+1, 0, 1]
    priority = a.priority[idx]
    valid = priority >= 0
    priority[valid] = idx[priority[valid]]
    b = replace(a, names=[a.names[k//2] for k in idx[:-1:2]], bea=A,
                sources=idx[a.sources].tolist(), hand=a.hand[idx], mask=a.mask[idx],
                stock=a.stock[idx], active=a.active[idx], near=idx[a.near[idx]],
                priority=priority)
    repeat = settlement(b).advance(reverse=True)
    assert repeat.settled
    for h in range(a.sink):
        k = idx[h]
        assert a.address(h) == b.address(k)
        if a.active[h]:
            assert run.words(h).tobytes() == repeat.words(k).tobytes()
    return [[row["latestForeignCredit"] for row in repeat.journal(idx[h])
             if row["kind"] == "credit"] for h in (A, B)]


def observe(a, settlement, case, *, keep=False, stream=None):
    run = settlement(a).advance()
    assert run.settled
    books = {str(h): list(run.journal(h)) for h in range(a.sink) if a.active[h]}
    marks = READER["order"](books)
    assert marks == monitor(a, run, settlement), case
    row = dict(case=case, first=READER["first"](books[str(A)]), marks=marks)
    if stream is None:
        other = settlement(a).advance(reverse=True)
        assert other.settled and other.fingerprint() == run.fingerprint()
        row["digest"] = run.fingerprint()
    else:
        stream.update(bytes.fromhex(run.fingerprint()))
    if keep:
        row["books"] = books
    return row


def acquire(prepare, settlement):
    main, control, grid = [], [], []
    for reverse in (False, True):
        for seed in (942, 3508):
            a = opening(prepare, seed=seed, reverse=reverse)
            row = observe(a, settlement, ["seed", seed], keep=not reverse)
            (control if reverse else main).append(row)
        for mute in (True, False):
            a = opening(prepare, mute=mute, reverse=reverse)
            for i in (0, 2):
                case = ["muted" if mute else "live", i, i]
                row = observe(change(a, i, i), settlement, case, keep=not reverse)
                (control if reverse else main).append(row)
    a = opening(prepare)
    for i, j in product(range(3), repeat=2):
        grid.append(observe(change(a, i, j), settlement, [i, j]))
    sites = [h for h in range(a.sink) if a.active[h] and h not in (1, 2, A, 33, B)]
    stream = sha256()
    # After scoring, retain full books for one hit and one miss with the same
    # two endpoint journals. Both cases remain in the original sample.
    changes = [observe(change(a, *case), settlement, case, stream=stream,
                       keep=case in ((0, 0, 0, 1), (0, 0, 40, 2)))
               for case in product(range(3), range(3), sites, (1, 2))]
    extra = [observe(change(a, i, i, h), settlement, [i, i, h], stream=stream)
             for i, h in product((0, 2), sites)]
    return dict(main=main, control=control, grid=grid, changes=changes, extra=extra,
                heldSHA256=stream.hexdigest())


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true", help="create the archive once")
    args = parser.parse_args()
    sys.path.insert(0, str(HERE.parents[1]))
    from engine import Settlement, prepare

    data = acquire(prepare, Settlement)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "records.json.gz"
    if args.record:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Uncompressed SHA-256", sha256(raw).hexdigest())
    print("Held settlements", data["heldSHA256"])
