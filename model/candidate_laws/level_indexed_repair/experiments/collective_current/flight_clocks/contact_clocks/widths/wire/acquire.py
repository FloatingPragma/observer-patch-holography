"""Reproduce the two-route calibration and the independent counting instrument."""

from hashlib import sha256
from itertools import islice
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[5]))
from engine import VERSION, Settlement, prepare
from reference import run


def opening(seed, reverse, mode, central):
    a = prepare(level=0, seed=seed, stock=1 if mode == "split" else 2,
                reverse_priority=reverse)

    def aim(h, v):
        a.hand[h] = a.near[h].tolist().index(v)

    if mode == "split":
        a.stock[20] = 4
        a.stock[33] = 2
        aim(20, 33)
        aim(33, 20)
        aim(24, 33 if central else 27)
        for h in (7, 23):
            aim(h, next(v for v in a.near[h] if v != 20))
    else:
        a.stock[16 if mode == "funded" else 26] += 30
        a.stock[0 if central else 26] += 3
    return a


def release(seed, reverse, turns, left, right):
    a = prepare(level=0, seed=seed, stock=1, reverse_priority=reverse)
    a.stock[[6, 16]] = 1 + 3 * turns
    a.stock[14] = 2
    a.stock[3 if left else 34] += 1
    a.stock[5 if right else 34] += 1
    aims = ((0, 5), (3, 0), (5, 0), (11, 0), (12, 3), (8, 5), (14, 11), (34, a.sink))
    for h, v in aims:
        a.hand[h] = a.near[h].tolist().index(v)
    return a


def settle(a):
    bank = Settlement(a).advance()
    assert VERSION == "level_indexed_repair/0.1" and bank.settled
    assert Settlement(a).advance(reverse=True).fingerprint() == bank.fingerprint()
    for name, value in run(a).items():
        assert np.array_equal(value, getattr(bank, name)), name
    books = {str(h): [a.near[h].tolist(), a.priority[h].tolist(), bank.words(h).tobytes().hex()]
             for h in range(a.sink) if a.active[h]}
    return bank, books


def capture(case, prepare_case):
    bank, books = settle(prepare_case(*case))
    return [case, bank.fingerprint(), books]


def stamps(case, prepare_case):
    readers = []
    for peer in (11, 3, 5):
        a = prepare_case(*case)
        a.bea = peer
        bank, books = settle(a)
        if peer == 11:
            original = books
        assert books == original
        prefix = list(islice(bank.journal(0), 11))
        readers.append([peer, bank.fingerprint(), a.address(peer), prefix])
    return [case, original, readers]


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--capture"]):
        raise SystemExit("Enable assertions. Use --capture only for a new archive.")
    for name, record, method, cases in (
        ("tickets", capture, opening, runpy.run_path(str(HERE / "tickets.py"))["cases"]()),
        ("release", capture, release, runpy.run_path(str(HERE / "release.py"))["CASES"]),
        ("stamps", stamps, release, runpy.run_path(str(HERE / "stamps.py"))["CASES"]),
    ):
        data = [record(c, method) for c in cases]
        raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
        path = HERE / (name + ".json.gz")
        if sys.argv[1:] and not path.exists():
            with path.open("xb") as file:
                file.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(path.read_bytes()) == raw
        print(name, len(cases), path.stat().st_size, sha256(raw).hexdigest())
