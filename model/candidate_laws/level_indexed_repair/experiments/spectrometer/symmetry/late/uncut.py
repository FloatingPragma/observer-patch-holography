"""Identify the preparation contacts without the laboratory's boundaries."""

from collections import Counter
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from random import Random
from runpy import run_path
import sys


HERE = Path(__file__).resolve().parent
ARCHIVE = HERE / "uncut.json.gz"
cap = run_path(str(HERE / "capture.py"))
TRIALS = list(product(range(3), (False, True), ("three", "two", "matched")))


def schedule(level, mode):
    rng = Random(109041 + level + 90)
    message = [rng.choice("AB") for _ in range(32)]
    remaining = Counter(message)
    counts = Counter()
    for x in message:
        remaining[x] -= 1
        counts[x] += 1
        size = 3
        if mode == "two":
            size = 2
        if mode == "matched":
            if counts[x] % 2 == 0:
                size = 4
            elif remaining[x]:
                size = 2
        yield x, size


def chart(a):
    # A and B here name doors. No order of grants is encoded.
    return [[list(a.near[v]).index(0), 3 + list(a.priority[0]).index(v)]
            for v in a.near[0, :2]]


def generate(trial, reverse):
    level, priority, mode = trial
    prepare, settlement, reserve, advance = cap["library"]()
    a = prepare(level, seed=109041+level, reverse_priority=priority)
    start = settlement(a).advance(reverse=reverse)
    assert start.settled and a.sink not in a.near[0]
    grants = [(int(a.near[0, "AB".index(x)]), n) for x, n in schedule(level, mode)]
    bank = reserve(start, [u for u, n in grants for _ in range(n)])
    truth = []
    for u, n in grants:
        before = int(bank.credit[0])
        cut = int(bank.debit[0]) + before
        advance(bank, {u: n}, reverse=reverse)
        assert bank.settled
        code = next((int(b) & 7 for b in bank.words(0)[cut:] if (b & 7) >= 3), None)
        truth.append(None if code is None else [before+1, code])
    books = [bank.words(u).tobytes().hex() for u in (0, *a.near[0, :2])]
    return [trial, chart(a), books, truth, bank.fingerprint()]


def read(links, books):
    """Only local orders and slots. Four units at opening, one parked."""
    receiver, *donors = map(bytes.fromhex, books)
    inbox = {slot: [] for _, slot in links}
    credit = 0
    for b in receiver:
        slot = b & 7
        assert slot < 6
        if slot >= 3:
            credit += 1
            if slot in inbox:
                inbox[slot].append((credit, b >> 3))

    result, errors = [], []
    for x, (door, slot), journal in zip("AB", links, donors, strict=True):
        highs, sent = [], []
        excess, top = 0, 3
        for j, b in enumerate(journal):
            side = b & 7
            assert side < 6
            excess += 1 if side < 3 else -1
            if side == door:
                sent.append(b >> 3)
            if excess > top:
                highs.append((j, side, len(sent)))
                top = excess
        assert sent == [payload for _, payload in inbox[slot]]
        assert excess == top
        if len(highs) % 3:
            errors.append("partial")
        for start in range(0, len(highs)-2, 3):
            triple = highs[start:start+3]
            if triple[-1][0] != triple[0][0]+2 or {s for _, s, _ in triple} != {0, 1, 2}:
                errors.append("broken")
                continue
            ordinal = next(k for _, s, k in triple if s == door)
            result.append((inbox[slot][ordinal-1][0], x, slot))
    return sorted(result), errors


def verify(raw):
    for trial, stored in zip(TRIALS, json.loads(raw), strict=True):
        saved, links, books, truth, digest = stored
        assert tuple(saved) == trial and len(bytes.fromhex(digest)) == 32
        readings, errors = read(links, books)
        level, priority, mode = trial
        expected = [x for x, _ in schedule(level, mode)]
        exact = ([x for _, x, _ in readings] == expected
                 and [[n, slot] for n, _, slot in readings] == truth)
        if mode == "three":
            assert exact and not errors
        else:
            assert ("partial" in errors) == (mode == "two")
        yield trial, len(readings), dict(Counter(errors)), exact


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"], ["--read"]):
        raise SystemExit("Use assertions. Omit --record to verify.")
    if "--read" not in sys.argv:
        rows = []
        for trial in TRIALS:
            entry = generate(trial, False)
            assert entry == generate(trial, True)
            rows.append(entry)
        raw = json.dumps(rows, separators=(",", ":")).encode()
        if "--record" in sys.argv:
            with ARCHIVE.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(ARCHIVE.read_bytes()) == raw
    raw = gzip.decompress(ARCHIVE.read_bytes())
    print(sha256(raw).hexdigest(), len(raw), ARCHIVE.stat().st_size)
    for result in verify(raw):
        print(result)
